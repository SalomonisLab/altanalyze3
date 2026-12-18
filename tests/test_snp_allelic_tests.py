"""altanalyze3.components.snp.allelic_tests: the array statistics must equal statsmodels StratifiedTable,
BH must equal statsmodels multipletests, and run_family must equal a per-test StratifiedTable over the same
strata (the PILRA rs1859788 `stratified` function)."""
import json

import numpy as np
import pandas as pd
import pytest
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests

from altanalyze3.components.snp import allelic_tests as at


def _pilra_stratified(tables, label):
    """Copy of rs1859788_association.stratified (PILRA_rs1859788_20261119/code), the reference."""
    inf = [t for t in tables if t[0].sum() > 0 and t[1].sum() > 0 and t[:, 0].sum() > 0 and t[:, 1].sum() > 0]
    out = dict(strata_total=len(tables), strata_informative=len(inf), reads=int(sum(t.sum() for t in tables)))
    if not inf:
        return dict(out, MH_OR=np.nan, CI_low=np.nan, CI_high=np.nan, CMH_p=np.nan, BreslowDay_p=np.nan)
    st = StratifiedTable([t.astype(float) for t in inf])
    lo, hi = st.oddsratio_pooled_confint()
    bd = st.test_equal_odds().pvalue if (len(inf) > 1 and not label.startswith("cell")) else np.nan
    return dict(out, MH_OR=st.oddsratio_pooled, CI_low=lo, CI_high=hi,
                CMH_p=st.test_null_odds(correction=True).pvalue, BreslowDay_p=bd)


def test_stratified_arrays_equal_statsmodels():
    rng = np.random.default_rng(7)
    rows, ref = [], []
    for t in range(300):
        k = rng.integers(1, 9)
        tabs = []
        for _ in range(k):
            tab = rng.integers(0, 30, size=(2, 2))
            if rng.random() < 0.15:
                tab[rng.integers(0, 2), :] = 0          # uninformative stratum
            tabs.append(tab)
            rows.append((t, *tab.ravel()))
        ref.append(_pilra_stratified(tabs, "donor"))
    df = pd.DataFrame(rows, columns=["test", "a", "b", "c", "d"])
    got = at.stratified_arrays(df.a, df.b, df.c, df.d, df.test, 300)
    for i, r in enumerate(ref):
        assert got["strata_informative"][i] == r["strata_informative"]
        for k in ("MH_OR", "CI_low", "CI_high"):
            if np.isnan(r[k]) or np.isinf(r[k]):
                assert np.isnan(got[k][i]) or np.isinf(got[k][i]) or np.isnan(r[k])
            else:
                assert got[k][i] == pytest.approx(r[k], rel=1e-10)
        for k in ("CMH_p", "BreslowDay_p"):
            if np.isnan(r[k]):
                assert np.isnan(got[k][i])
            elif r[k] > 1e-12:
                assert got[k][i] == pytest.approx(r[k], rel=1e-8, abs=1e-14)


def test_bh_equals_multipletests():
    rng = np.random.default_rng(3)
    p = rng.random(500) ** 3
    p[::37] = np.nan
    q = at.bh(p)
    ok = ~np.isnan(p)
    assert np.allclose(q[ok], multipletests(p[ok], method="fdr_bh")[1], rtol=1e-12)
    assert np.isnan(q[~ok]).all()


def test_run_family_equals_per_test_stratified_table():
    rng = np.random.default_rng(11)
    recs = []
    for site in ("chr7:10:A:G", "chr7:20:C:T"):
        for donor in ("D1", "D2", "D3"):
            for cell in range(25):
                state = "S{}".format(cell % 3)
                for _ in range(rng.integers(1, 6)):
                    iso = rng.choice(["I1", "I2", "I3"], p=[0.5, 0.3, 0.2])
                    A = int(rng.random() < (0.65 if (site.endswith("G") and iso == "I1") else 0.5))
                    recs.append((site, donor, "{}:{}".format(donor, cell), state, "G1", iso, A))
    df = pd.DataFrame(recs, columns=["site_id", "donor", "cell", "cell_state", "gene", "final", "A"])
    for c in ("site_id", "donor", "cell", "cell_state", "gene", "final"):
        df[c] = df[c].astype("category")
    for strata, label in ((["donor"], "donor"), (["donor", "cell_state"], "donor_x_cell_state"),
                          (["cell"], "cell__biallelic_cells_only")):
        got = at.run_family(df, "final", strata, label)
        for r in got.itertuples():
            sub = df[(df.site_id == r.site_id) & (df.gene == r.gene)]
            tabs = []
            for _, g in sub.groupby(strata, observed=True):
                x = (g.final == r.final).values
                A = g.A.values == 1
                tabs.append(np.array([[np.sum(A & x), np.sum(A & ~x)], [np.sum(~A & x), np.sum(~A & ~x)]]))
            ref = _pilra_stratified(tabs, label)
            assert (r.strata_total, r.strata_informative, r.reads) == (ref["strata_total"], ref["strata_informative"],
                                                                       ref["reads"])
            assert r.MH_OR == pytest.approx(ref["MH_OR"], rel=1e-10)
            assert r.CMH_p == pytest.approx(ref["CMH_p"], rel=1e-8)
            if not np.isnan(ref["BreslowDay_p"]):
                assert r.BreslowDay_p == pytest.approx(ref["BreslowDay_p"], rel=1e-8)


def test_covariate_map():
    assert at.covariate_of("young") == "young" and at.covariate_of("aged") == "aged"
    assert at.covariate_of("MDS-pre-SRSF2") == "MDS" and at.covariate_of("MDS-post-SRSF2-MISTRG") == "xenograft"
    assert at.covariate_of("AML-NPM1") == "AML" and at.covariate_of("pediatric-AML-TET2-pre") == "AML"
    assert at.covariate_of("MDS-pre-SRSF2-iPSC") == "iPSC" and at.covariate_of("Anemia") == "anemia"


def test_unassigned_rows_dropped_but_counted():
    import os, tempfile
    rng = np.random.default_rng(2)
    recs = []
    for donor in ("D1", "D2"):
        for cell in range(30):
            for _ in range(3):
                fin = rng.choice(["I1", "I2", "unassigned"], p=[0.5, 0.4, 0.1])
                recs.append(("chr1:5:A:G", donor, donor + ":" + str(cell), "S1", "G", fin, int(rng.random() < 0.5),
                             donor, donor + "|young", "young", "{}{}m{}".format(donor, cell, _)))
    df = pd.DataFrame(recs, columns=["site_id", "donor", "cell", "cell_state", "gene", "final", "A", "uid", "unit",
                                     "covariate", "molecule_id"])
    for c in ("site_id", "donor", "cell", "cell_state", "gene", "final", "uid", "unit", "covariate"):
        df[c] = df[c].astype("category")
    log = {}
    with tempfile.TemporaryDirectory() as d:
        at.isoform_suite(df, at.biallelic_subset(df), d, "", log)
        iso = pd.read_csv(os.path.join(d, "isoform_tests.tsv.gz"), sep="\t")
    assert "unassigned" not in set(iso.final) and set(iso.final) == {"I1", "I2"}
    assert log["unassigned_feature_rows_dropped"][":donor"] == 1
    # the unassigned reads remain in the I1 test's 'other' counts
    r = iso[(iso.final == "I1") & (iso.strata == "donor")].iloc[0]
    assert r.A_other + r.G_other == int((df.final != "I1").sum())


def _chunk(tmp_path, chunk, start, rng, finished=True):
    d = tmp_path / "stats" / chunk
    (d / "logs").mkdir(parents=True)
    n = 40
    pd.DataFrame(dict(site_id=["chr7:{}:A:G".format(start + i) for i in range(n)], gene="G", final="I1",
                      strata=["donor"] * (n // 2) + ["cell__biallelic_cells_only"] * (n // 2),
                      CMH_p=rng.random(n) ** 2)).to_csv(d / "isoform_tests.tsv.gz", sep="\t", index=False)
    if finished:
        (d / "logs" / "allelic_tests.parameters.json").write_text("{}")
    return d


def test_combine_tests_recomputes_bh_and_refuses_duplicates(tmp_path):
    from altanalyze3.components.snp import combine_tests
    rng = np.random.default_rng(1)
    for chunk, start in (("chr7_1_100", 1), ("chr7_101_200", 101)):
        _chunk(tmp_path, chunk, start, rng)
    log = combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "combined"))
    out = pd.read_csv(tmp_path / "combined" / "isoform_tests.tsv.gz", sep="\t")
    assert len(out) == 80 and log["tables"]["isoform_tests"]["chunks"] == 2
    for lab, g in out.groupby("strata"):
        assert np.allclose(g.BH_q_combined.values, multipletests(g.CMH_p.values, method="fdr_bh")[1])
    # an overlapping chunk duplicates tests and must stop the run
    dup = _chunk(tmp_path, "chr7_50_150", 1, rng)
    pd.read_csv(tmp_path / "stats" / "chr7_1_100" / "isoform_tests.tsv.gz", sep="\t").to_csv(
        dup / "isoform_tests.tsv.gz", sep="\t", index=False)
    with pytest.raises(SystemExit):
        combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "combined2"))


def _combined(tmp_path, chrom, rng, n_chunks=2, nan_rows=3):
    """combine_tests output for one chromosome built from synthetic chunks (some CMH_p NaN)."""
    base = tmp_path / chrom
    for i in range(n_chunks):
        d = _chunk(base, "{}_{}_{}".format(chrom, 100 * i + 1, 100 * (i + 1)), 100 * i + 1, rng)
        df = pd.read_csv(d / "isoform_tests.tsv.gz", sep="\t")
        df["site_id"] = df.site_id.str.replace("chr7:", chrom + ":", regex=False)
        df.loc[df.index[:nan_rows], "CMH_p"] = np.nan
        df.to_csv(d / "isoform_tests.tsv.gz", sep="\t", index=False)
    from altanalyze3.components.snp import combine_tests
    combine_tests.combine(str(base / "stats"), str(base / "combined"))
    return base / "combined"


def test_genome_bh_equals_in_memory_bh(tmp_path):
    """Genome-wide BH streams the combined tables in two passes (2026-12-02: the in-memory combine needed
    30.6 GB for chr7 donor low alone). One input reproduces BH_q_combined exactly; several inputs equal
    statsmodels BH over the concatenated family, per strata; chunk boundaries do not matter."""
    from altanalyze3.components.snp import combine_tests
    rng = np.random.default_rng(7)
    c7, c8, c9 = (_combined(tmp_path, c, rng, n_chunks=k) for c, k in (("chr7", 2), ("chr8", 3), ("chr9", 1)))
    log = combine_tests.genome_bh([str(c7)], str(tmp_path / "g7"), chunksize=7)
    one = pd.read_csv(tmp_path / "g7" / "isoform_tests.tsv.gz", sep="\t")
    assert len(one) == 80 and log["tables"]["isoform_tests"]["rows"] == 80
    assert np.array_equal(one.BH_q_genome.values, one.BH_q_combined.values, equal_nan=True)
    for cs in (7, 1_000_000):
        combine_tests.genome_bh([str(c7), str(c8), str(c9)], str(tmp_path / "g{}".format(cs)), chunksize=cs)
        out = pd.read_csv(tmp_path / "g{}".format(cs) / "isoform_tests.tsv.gz", sep="\t")
        full = pd.concat([pd.read_csv(c / "isoform_tests.tsv.gz", sep="\t") for c in (c7, c8, c9)], ignore_index=True)
        assert len(out) == len(full) == 240
        assert (out[["chunk", "site_id", "strata"]].values == full[["chunk", "site_id", "strata"]].values).all()
        assert np.array_equal(out.CMH_p.values, full.CMH_p.values, equal_nan=True)
        for lab, g in full.groupby("strata"):
            ok = g.CMH_p.notna().values
            ref = np.full(len(g), np.nan)
            ref[ok] = multipletests(g.CMH_p.values[ok], method="fdr_bh")[1]
            assert np.allclose(out.BH_q_genome.values[g.index], ref, equal_nan=True, rtol=0, atol=1e-15), lab
        assert out.BH_q_genome.isna().sum() == 6 * 3
        # the genome family is larger than one chromosome's: q values differ from BH_q_combined
        assert not np.allclose(out.BH_q_genome, out.BH_q_combined, equal_nan=True)


def test_combine_with_expected_windows_reads_only_their_chromosomes(tmp_path):
    """One stats folder holds every chromosome's windows in a genome run (2026-12-02). A combine for chr7 must
    read only chr7 windows; a running chr8 or chr17 window must not stop it, and must not enter the table."""
    from altanalyze3.components.snp import combine_tests
    rng = np.random.default_rng(9)
    for chunk, start in (("chr7_1_100", 1), ("chr7_101_200", 101)):
        _chunk(tmp_path, chunk, start, rng)
    _chunk(tmp_path, "chr8_1_100", 1, rng, finished=False)
    _chunk(tmp_path, "chr17_1_100", 1, rng)
    (tmp_path / "chunks").mkdir()
    (tmp_path / "chunks" / "chr7.txt").write_text("1-100\n101-200\n")
    (tmp_path / "chunks" / "chr1.txt").write_text("1-100\n")
    expect = combine_tests.expected_chunks(str(tmp_path / "chunks"), ["chr7"])
    log = combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "c7"), expect)
    assert log["chunks"] == ["chr7_101_200", "chr7_1_100"]
    out = pd.read_csv(tmp_path / "c7" / "isoform_tests.tsv.gz", sep="\t")
    assert len(out) == 80 and set(out.chunk) == {"chr7_1_100", "chr7_101_200"}
    # chr1 has no window folder yet: refused as missing
    c1 = combine_tests.expected_chunks(str(tmp_path / "chunks"), ["chr1"])
    with pytest.raises(SystemExit):
        combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "c1"), c1)
    # with its window present, the chr1 combine holds chr1 only: chr1 must not match chr17
    _chunk(tmp_path, "chr1_1_100", 1, rng)
    log = combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "c1b"), c1)
    assert log["chunks"] == ["chr1_1_100"]
    # without an expected window set every chunk folder counts, so the unfinished chr8 window stops the run
    with pytest.raises(SystemExit):
        combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "all"))


def test_empty_window_is_a_finished_run(tmp_path, monkeypatch):
    """A window with no heterozygote records (chr1 130-140 Mb, the last 0.2 Mb of chr4: 2026-12-02) is a
    finished run with zero records and no test tables, so combine_tests can tell it from a failed window."""
    from collections import Counter
    from altanalyze3.components.snp import combine_tests
    g = tmp_path / "geno.tsv"
    pd.DataFrame(dict(site_id=["chr7:5:A:G"], donor=["D1"], genotype=["0/1"], tier=["high"])).to_csv(
        g, sep="\t", index=False)
    monkeypatch.setattr(at, "load_libraries", lambda dm, meta: pd.DataFrame(dict(uid=["u1"], donor=["D1"])))
    monkeypatch.setattr(at, "select_het", lambda dg, tiers, scope, region, keep: dg.assign(site_tier=dg.tier))
    monkeypatch.setattr(at, "load_records", lambda reads, chrom, lib, het, region: (pd.DataFrame(), Counter()))
    args = ["--chrom", "chr7", "--reads", str(tmp_path), "--donor_map", "m", "--isv_metadata", "i",
            "--genotypes", str(g), "--region", "201-300", "--out", str(tmp_path / "stats")]
    assert at.main(args) == 0
    d = tmp_path / "stats" / "chr7_201_300"
    log = json.loads((d / "logs" / "allelic_tests.parameters.json").read_text())
    assert log["records"] == 0 and log["empty"] and log["finished"]
    assert sorted(p.name for p in d.glob("*.tsv.gz")) == ["libraries_covariates.tsv.gz"]
    with pytest.raises(SystemExit):  # the finished folder still refuses a second run
        at.main(args)
    rng = np.random.default_rng(10)
    for chunk, start in (("chr7_1_100", 1), ("chr7_101_200", 101)):
        _chunk(tmp_path, chunk, start, rng)
    (tmp_path / "chunks").mkdir()
    (tmp_path / "chunks" / "chr7.txt").write_text("1-100\n101-200\n201-300\n")
    clog = combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "combined"),
                                 combine_tests.expected_chunks(str(tmp_path / "chunks"), ["chr7"]))
    assert len(clog["chunks"]) == 3 and clog["tables"]["isoform_tests"]["chunks"] == 2
    assert clog["tables"]["isoform_tests"]["rows"] == 80


def test_genome_bh_refuses_overlap_and_unfinished(tmp_path):
    from altanalyze3.components.snp import combine_tests
    rng = np.random.default_rng(8)
    c7 = _combined(tmp_path, "chr7", rng)
    with pytest.raises(SystemExit):
        combine_tests.genome_bh([str(c7), str(c7)], str(tmp_path / "dup"))
    (tmp_path / "bad" / "logs").mkdir(parents=True)
    with pytest.raises(SystemExit):
        combine_tests.genome_bh([str(c7), str(tmp_path / "bad")], str(tmp_path / "unfinished"))


def test_combine_tests_refuses_unfinished_and_missing_windows(tmp_path):
    """A window whose allelic_tests run failed (no finished-run log) or never ran stops the combine
    (2026-11-25: 33 of 64 chr7 windows ran out of memory and the old combine merged their partial tables)."""
    from altanalyze3.components.snp import combine_tests
    rng = np.random.default_rng(4)
    _chunk(tmp_path, "chr7_1_100", 1, rng)
    _chunk(tmp_path, "chr7_101_200", 101, rng, finished=False)
    with pytest.raises(SystemExit, match="without"):
        combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "c1"))
    (tmp_path / "stats" / "chr7_101_200" / "logs" / "allelic_tests.parameters.json").write_text("{}")
    chunks = tmp_path / "chunks"
    chunks.mkdir()
    (chunks / "chr7.txt").write_text("1-100\n101-200\n201-300\n")
    expect = combine_tests.expected_chunks(str(chunks), ["chr7"])
    assert expect == ["chr7_1_100", "chr7_101_200", "chr7_201_300"]
    with pytest.raises(SystemExit, match="missing"):
        combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "c2"), expect)
    assert combine_tests.combine(str(tmp_path / "stats"), str(tmp_path / "c3"), expect[:2])["tables"]


SITES = ["chr7:150:A:G", "chr7:150:A:GA", "chr7:151:C:T", "chr7:152:G:A", "chr7:153:T:C", "chr7:154:A:C"]


def _records(rng, n_sites=3, n_cells=40):
    """Synthetic site-level records with read spans and introns, categorical like load_records. Site ids
    include a prefix pair (chr7:150:A:G, chr7:150:A:GA); two covariates; some reads carry an intron whose
    flank they do not span (ignored by the junction tests)."""
    rows = []
    introns = ["100-200", "300-400", "300-450", "500-600"]
    for s in range(n_sites):
        site = SITES[s]
        for gene in ("G1", "G2")[: 1 + s % 2]:
            for donor in ("D1", "D2", "D3"):
                for cell in range(n_cells):
                    for k in range(rng.integers(1, 4)):
                        st = int(rng.choice([50, 250, 300, 450]))
                        en = int(st + rng.integers(100, 700))
                        carried = [x for x in introns if st < int(x.split("-")[0]) and en > int(x.split("-")[1])
                                   and rng.random() < 0.6]
                        if st == 300 and rng.random() < 0.5:
                            carried.append("300-400")                 # carried, left flank not spanned
                        A = int(rng.random() < (0.7 if "300-400" in carried else 0.45))
                        uid = donor + ("_a" if cell % 2 else "_b")
                        rows.append((site, donor, uid, donor + "|young", "young" if cell % 2 else "MDS",
                                     "{}:{}".format(uid, cell), "S{}".format(cell % 4), gene, rng.choice(["I1", "I2"]),
                                     A, "m{}".format(len(rows)), st, en, ";".join(sorted(set(carried)))))
                if s % 2 == 0:
                    # a one-read (monoallelic) cell carries an intron no other read carries; biallelic reads span it
                    rows.append((site, donor, donor + "_a", donor + "|young", "young", donor + "_a:solo", "S0", gene,
                                 "I1", 1, "m{}".format(len(rows)), 450, 900, "620-680"))
    df = pd.DataFrame(rows, columns=["site_id", "donor", "uid", "unit", "covariate", "cell", "cell_state", "gene",
                                     "final", "A", "molecule_id", "ref_start", "ref_end", "introns"])
    for c in ("site_id", "donor", "uid", "unit", "covariate", "cell", "cell_state", "gene", "final"):
        df[c] = df[c].astype("category")
    return df


def _junction_records_rowwise(df):
    """Reference: the row-per-(record, intron) junction_records of allelic_tests sha 0741b8aa."""
    out = []
    for (site, gene), g in df.groupby(["site_id", "gene"], observed=True):
        sets = [set(x.split(";")) if x else set() for x in g.introns.values]
        uniq = sorted(set().union(*sets))
        if not uniq:
            continue
        s = np.array([int(x.split("-")[0]) for x in uniq]); e = np.array([int(x.split("-")[1]) for x in uniq])
        span = (g.ref_start.values[:, None] <= s[None, :] - 1) & (g.ref_end.values[:, None] >= e[None, :] + 1)
        ri, ji = np.nonzero(span)
        sub = g.iloc[ri].copy()
        sub["junction"] = [uniq[j] for j in ji]
        sub["junction_included"] = [uniq[j] in sets[i] for i, j in zip(ri, ji)]
        out.append(sub)
    return pd.concat(out, ignore_index=True)


def _junction_family_rowwise(jr, stratum_cols, label, extra=()):
    """Reference: junction_family of allelic_tests sha 0741b8aa."""
    group = ["site_id", "gene", "junction"] + list(extra)
    keys = group + list(stratum_cols)
    jr = jr.assign(inA=(jr.A == 1) & jr.junction_included, inG=(jr.A == 0) & jr.junction_included,
                   outA=(jr.A == 1) & ~jr.junction_included, outG=(jr.A == 0) & ~jr.junction_included)
    t = jr.groupby(keys, observed=True)[["inA", "outA", "inG", "outG"]].sum().reset_index()
    tests = t[group].drop_duplicates().reset_index(drop=True)
    tests["test"] = np.arange(len(tests))
    t = t.merge(tests, on=group, how="left", validate="m:1")
    res = at.stratified_arrays(t.inA.values, t.outA.values, t.inG.values, t.outG.values, t.test.values, len(tests),
                               breslow_day=not label.startswith("cell"))
    agg = t.groupby("test").agg(strata_total=("inA", "size"), A_included=("inA", "sum"), A_excluded=("outA", "sum"),
                                G_included=("inG", "sum"), G_excluded=("outG", "sum"))
    tests = tests.join(agg, on="test")
    for k, v in res.items():
        tests[k] = v
    tests["strata"] = label
    tests["reads"] = tests[["A_included", "A_excluded", "G_included", "G_excluded"]].sum(axis=1)
    return tests.drop(columns=["test"])


def _assert_same_table(a, b):
    assert list(a.columns) == list(b.columns) and len(a) == len(b)
    for c in a.columns:
        x, y = a[c].values, b[c].values
        if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
            x, y = x.astype(float), y.astype(float)
            assert np.array_equal(x, y, equal_nan=True), c          # exact, no tolerance
        else:
            assert (pd.Series(x).astype(str).values == pd.Series(y).astype(str).values).all(), c


@pytest.mark.parametrize("chunk_bytes", [1, 1 << 26])
def test_junction_tables_equal_rowwise_reference(chunk_bytes):
    """Streamed junction tables equal the row-per-(record, intron) implementation cell by cell, in row order,
    for all six families, with one intron per chunk and with all introns in one chunk."""
    rng = np.random.default_rng(5)
    df = _records(rng, n_sites=4)
    log = {}
    new = at.junction_tables(df, at.biallelic_mask(df), log, chunk_bytes=chunk_bytes)
    jr = _junction_records_rowwise(df)
    jbr = _junction_records_rowwise(at.biallelic_subset(df))
    assert log["junction_records"] == len(jr) and log["junction_carried_introns_not_spanned"] > 0
    ref = {"donor": _junction_family_rowwise(jr, ["donor"], "donor"),
           "donor_x_cell_state": _junction_family_rowwise(jr, ["donor", "cell_state"], "donor_x_cell_state"),
           "donor__biallelic_cells_only": _junction_family_rowwise(jbr, ["donor"], "donor__biallelic_cells_only"),
           "cell__biallelic_cells_only": _junction_family_rowwise(jbr, ["cell"], "cell__biallelic_cells_only"),
           "state|donor": _junction_family_rowwise(jr, ["donor"], "state|donor", extra=("cell_state",)),
           "covariate|donor_x_cell_state": _junction_family_rowwise(jr, ["donor", "cell_state"],
                                                                    "covariate|donor_x_cell_state", extra=("covariate",))}
    for lab, r in ref.items():
        assert len(r) and r.CMH_p.notna().any(), lab
        _assert_same_table(new[lab], r)
    # an intron only monoallelic cells carry is tested in the all-cell families, not in the biallelic ones
    assert (new["donor"].junction == "620-680").any()
    for lab in ("donor__biallelic_cells_only", "cell__biallelic_cells_only"):
        assert not (new[lab].junction == "620-680").any(), lab


def test_biallelic_mask_equals_subset():
    df = _records(np.random.default_rng(8), n_sites=3)
    sub = at.biallelic_subset(df)
    assert set(df.molecule_id[at.biallelic_mask(df)]) == set(sub.molecule_id) and len(sub) == at.biallelic_mask(df).sum()


def test_site_batches_reproduce_one_batch(tmp_path):
    """Batches of whole sites write the same tables, byte for byte, as one batch over all sites."""
    import gzip, os
    df = _records(np.random.default_rng(9), n_sites=6)
    sites = sorted(df.site_id.astype(str).unique())
    weight = df.site_id.astype(str).value_counts().to_dict()
    for name, budget in (("one", 10 ** 9), ("each", 1)):
        d = tmp_path / name
        d.mkdir()
        log, ip, jp = {}, [], []
        batches = at._site_batches(sites, weight, budget)
        assert len(batches) == (1 if name == "one" else 6)
        for bs in batches:
            sub = df[df.site_id.astype(str).isin(bs)]
            ip.append(at.isoform_tables(sub, at.biallelic_subset(sub), log, ""))
            jp.append(at.junction_tables(sub, at.biallelic_mask(sub), log))
        at.finish_isoform(ip, str(d), "", log)
        at.finish_junctions(jp, str(d), log)
    files = sorted(os.listdir(tmp_path / "one"))
    assert len(files) == 10 and files == sorted(os.listdir(tmp_path / "each"))
    for f in files:
        a = gzip.open(tmp_path / "one" / f).read()
        assert a == gzip.open(tmp_path / "each" / f).read(), f
        assert a.count(b"\n") > 1, f


def test_select_het_tier_scope():
    dg = pd.DataFrame(dict(site_id=["s1", "s1", "s1", "s2", "s2"], donor=["D1", "D2", "D3", "D1", "D2"],
                           tier=["high", "low", "medium", "low", "none_pass"],
                           genotype=["0/1", "0/1", "0/0", "0/1", "0/1"], pos=[10, 10, 10, 20, 20]))
    d = at.select_het(dg, ["high"], "donor")
    assert list(zip(d.site_id, d.donor)) == [("s1", "D1")]
    s = at.select_het(dg, ["high"], "site")
    # the 0/0 donor stays out; both heterozygous donors of s1 enter the high run
    assert list(zip(s.site_id, s.donor)) == [("s1", "D1"), ("s1", "D2")] and set(s.site_tier) == {"high"}
    assert list(at.select_het(dg, ["low"], "site").site_id) == ["s2", "s2"]
    assert at.select_het(dg, ["medium"], "site").empty     # s1's medium donor is 0/0
    # every heterozygous row lands in exactly one site-scope run
    parts = [at.select_het(dg, [t], "site") for t in at.TIER_ORDER]
    assert sum(len(p) for p in parts) == int((dg.genotype == "0/1").sum())
    with pytest.raises(SystemExit):
        at.select_het(dg.assign(tier=["high", "odd", "x", "low", "low"]), ["high"], "site")


def test_haplotype_records_restricted_to_site_genes(tmp_path):
    """A read of another gene in the same phase block gets no record (the unrestricted loader crossed every
    read of a block with every site of the block)."""
    d = tmp_path / "chr7"
    d.mkdir()
    pd.DataFrame(dict(donor="D1", site_id=["chr7:10:A:G", "chr7:90:C:T"], block="chr7:10:A:G", phase_bit=[0, 1],
                      block_sites=2)).to_csv(d / "D1.sites.tsv.gz", sep="\t", index=False)
    pd.DataFrame(dict(molecule_id=["m1", "m2", "m3", "m4"], uid="L1", cb_rc=["AAA", "AAA", "CCC", "CCC"],
                      block="chr7:10:A:G", haplotype=["0", "1", "0", "-1"], votes_agree="1", votes_disagree="0",
                      index_rows=["G1|S1|I1", "G1|S1|I2", "G2|S2|J1", "G1|S1|I1"])).to_csv(
        d / "D1.reads.tsv.gz", sep="\t", index=False)
    lib = pd.DataFrame(dict(uid=["L1"], donor=["D1"], unit=["D1|young"], covariate=["young"]))
    het = {"D1": {"chr7:10:A:G", "chr7:90:C:T"}}
    h, counts = at.load_haplotype_records(str(tmp_path), "chr7", lib, het,
                                          {"chr7:10:A:G": {"G1"}, "chr7:90:C:T": {"G1"}})
    assert set(h.gene.astype(str)) == {"G1"} and len(h) == 4          # m1, m2 x 2 sites; m3 is G2; m4 ambiguous
    got = {(s, m): a for s, m, a in zip(h.site_id.astype(str), h.molecule_id, h.A)}
    # haplotype 0 carries phase bit 0: REF at site 10 (bit 0), ALT at site 90 (bit 1)
    assert got == {("chr7:10:A:G", "m1"): 1, ("chr7:90:C:T", "m1"): 0,
                   ("chr7:10:A:G", "m2"): 0, ("chr7:90:C:T", "m2"): 1}
    assert counts["reads_in_block_without_a_site_gene"] == 1


def test_donor_genotypes_keeps_tier_per_donor(tmp_path):
    """The same site carries the tier of each donor's own panel (bug fixed 2026-11-25: the tier was taken from
    the first donor listed)."""
    import os
    cols = ["site_id", "chrom", "pos", "ref", "alt", "vtype", "tier", "source"] + \
           ["all_" + c for c in ("REF", "ALT", "OTHER", "SPLICE", "DEL")] + \
           ["primary_" + c for c in ("REF", "ALT", "OTHER", "SPLICE", "DEL")]
    lib = pd.DataFrame(dict(uid=["L1", "L2"], donor=["D1", "D2"]))
    for uid, tier in (("L1", "high"), ("L2", "low")):
        d = tmp_path / uid
        d.mkdir()
        pd.DataFrame([["chr1:5:A:G", "chr1", 5, "A", "G", "SNV", tier, "panel", 10, 9, 0, 0, 0, 10, 9, 0, 0, 0]],
                     columns=cols).to_csv(d / "chr1.site_counts.tsv.gz", sep="\t", index=False)
    dg = at.donor_genotypes(str(tmp_path), "chr1", lib, 0.01)
    assert dict(zip(dg.donor, dg.tier)) == {"D1": "high", "D2": "low"}


def test_genome_bh_keeps_float_text_exact(tmp_path):
    """Gate 2289307 (2026-12-02): pandas' default float parser misreads about a third of 17-digit repr strings by
    one ulp, so a pass-through that re-parses and re-writes floats changes their text. genome_bh on one combine
    folder must write its p and BH_q_combined text unchanged, and BH_q_genome text equal to BH_q_combined."""
    from altanalyze3.components.snp import combine_tests
    rng = np.random.default_rng(11)
    base = tmp_path / "chr7"
    for i in range(3):
        d = _chunk(base, "chr7_{}_{}".format(100 * i + 1, 100 * (i + 1)), 100 * i + 1, rng)
        df = pd.read_csv(d / "isoform_tests.tsv.gz", sep="\t")
        df["CMH_p"] = rng.random(len(df)) * 10.0 ** -rng.integers(0, 12, len(df))
        df.to_csv(d / "isoform_tests.tsv.gz", sep="\t", index=False)
    combine_tests.combine(str(base / "stats"), str(base / "combined"))
    combine_tests.genome_bh([str(base / "combined")], str(tmp_path / "g"), chunksize=7)
    txt = lambda p: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)  # noqa: E731
    a, g = txt(base / "combined" / "isoform_tests.tsv.gz"), txt(tmp_path / "g" / "isoform_tests.tsv.gz")
    cols = [c for c in g.columns if c != "BH_q_genome"]
    assert len(g) == 120 and (a[cols].values == g[cols].values).all()
    assert (g.BH_q_genome.values == g.BH_q_combined.values).all()
