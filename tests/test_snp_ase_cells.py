"""altanalyze3.components.snp.ase_cells: cell-level allele-specific expression.

The exact sign-flip p must equal full enumeration; with one read per cell every test must equal scipy binomtest;
group counts must equal a pandas groupby; under a simulated null with within-cell allele bursts the cell tests
must hold their level while the read-level binomial test does not; read parsing must merge the parts of one
library, skip secondary alignments, and stop when reads disagree with the genotype table."""
import gzip
import itertools
import json
import os

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from altanalyze3.components.snp import ase_cells as ac


def _enumerate_flip(a, u):
    a = np.asarray(a)
    tot = 0
    for signs in itertools.product((-1, 1), repeat=len(a)):
        tot += abs(int(np.dot(signs, a))) >= u
    return tot / 2 ** len(a)


def test_flip_exact_equals_enumeration():
    rng = np.random.default_rng(1)
    checked = 0
    for _ in range(300):
        c = int(rng.integers(1, 13))
        a = rng.choice([1, 1, 1, 2, 3, 5], size=c)
        d = a * rng.choice([-1, 1], size=c)
        u = abs(int(d.sum()))
        assert np.isclose(ac.flip_p_exact(a, u), _enumerate_flip(a, u), rtol=1e-12, atol=1e-15)
        checked += 1
    # no cell with |d| = 1, and a single cell
    assert np.isclose(ac.flip_p_exact([2, 3, 4], 9), _enumerate_flip([2, 3, 4], 9))
    assert np.isclose(ac.flip_p_exact([4], 4), 1.0, rtol=1e-12)
    assert ac.flip_p_exact([1, 2], 0) == 1.0
    assert checked == 300


def test_one_read_per_cell_all_tests_equal_binomtest():
    rng = np.random.default_rng(2)
    g = np.repeat(np.arange(200), rng.integers(1, 60, 200))
    r = rng.binomial(1, rng.uniform(0.2, 0.8, 200)[g])
    t = ac.group_tests(g, r, np.ones_like(r))
    k = pd.Series(r).groupby(g).sum().values
    m = pd.Series(r).groupby(g).size().values
    ref = np.array([stats.binomtest(int(x), int(y), 0.5).pvalue for x, y in zip(k, m)])
    assert np.allclose(t.binom_p, ref, rtol=1e-9, atol=1e-14)
    assert np.allclose(t.sign_p, ref, rtol=1e-9, atol=1e-14)
    assert np.allclose(t.flip_p, ref, rtol=1e-9, atol=1e-14)
    assert (t.flip_method == "exact").all()


def test_flip_equals_sign_when_no_cell_has_two_informative_reads():
    # n = 2 with r = 1 gives d = 0; n = 3 with r = 1 or 2 gives d = -1 or +1
    g = np.repeat([0, 1], [8, 9])
    n = np.array([3, 3, 2, 1, 3, 1, 2, 3] + [1] * 9)
    r = np.array([2, 2, 1, 1, 1, 1, 1, 2] + [1, 1, 1, 1, 1, 1, 1, 0, 1])
    t = ac.group_tests(g, r, n)
    assert (t.S_multi == 0).all()
    assert np.allclose(t.flip_p, t.sign_p)


def test_group_counts_match_pandas():
    rng = np.random.default_rng(3)
    g = rng.integers(0, 300, 5000)
    n = rng.integers(1, 9, 5000)
    r = rng.binomial(n, 0.5)
    t = ac.group_tests(g, r, n)
    df = pd.DataFrame(dict(g=g, n=n, r=r, d=2 * r - n))
    ref = df.groupby("g").agg(n_reads=("n", "sum"), REF=("r", "sum"), n_cells=("n", "size"),
                              max_reads_cell=("n", "max"))
    ref["cells_multi_read"] = df.assign(x=df.n >= 2).groupby("g").x.sum()
    ref["cells_REF_major"] = df.assign(x=df.d > 0).groupby("g").x.sum()
    ref["cells_ALT_major"] = df.assign(x=df.d < 0).groupby("g").x.sum()
    ref["U"] = df.groupby("g").d.sum()
    ref["sum_d2"] = df.assign(x=df.d ** 2).groupby("g").x.sum()
    ref["S_multi"] = df.assign(x=np.where(df.d.abs() >= 2, df.d.abs(), 0)).groupby("g").x.sum()
    for c in ref.columns:
        assert (t[c].values == ref[c].values).all(), c
    assert (t.cells_tie == t.n_cells - t.cells_REF_major - t.cells_ALT_major).all()


def test_normal_approximation_tracks_exact_for_large_groups():
    rng = np.random.default_rng(4)
    a = rng.integers(1, 5, 4000)
    sd = np.sqrt((a ** 2).sum())
    for z in (0.5, 1.5, 2.5, 3.5):
        u = int(round(z * sd))
        u += (u - int(a.sum())) % 2  # T has the parity of sum(a)
        pe = ac.flip_p_exact(a, u)
        pn = 2 * stats.norm.sf(u / sd)
        assert abs(np.log10(pe) - np.log10(pn)) < 0.05, (z, pe, pn)


def _bursty(rng, n_groups, cells, p_ref, burst=0.9):
    """Each cell picks an allele (REF with probability p_ref) and draws each read from it with probability burst."""
    g = np.repeat(np.arange(n_groups), cells)
    n = 1 + rng.poisson(3, len(g))
    pick = rng.random(len(g)) < p_ref
    p = np.where(pick, burst, 1 - burst)
    return g, rng.binomial(n, p), n


def test_cell_tests_hold_level_under_burst_null_binomial_does_not():
    rng = np.random.default_rng(5)
    t = ac.group_tests(*_bursty(rng, 3000, 20, 0.5))
    assert (t.flip_p < 0.05).mean() <= 0.06
    assert (t.sign_p < 0.05).mean() <= 0.06
    assert (t.binom_p < 0.05).mean() > 0.15  # 3x the nominal level; observed 0.281 at seed 5
    power = ac.group_tests(*_bursty(rng, 500, 40, 0.8))
    assert (power.flip_p < 0.05).mean() > 0.8


def test_halves_and_null_flips_are_stable_and_balanced():
    cells = np.array(["L{}:{}".format(i % 3, i) for i in range(4000)], dtype=object)
    h = ac.half_of_cell(ac.hash_strings(cells, 7))
    perm = np.random.default_rng(6).permutation(4000)[:1000]
    assert (ac.half_of_cell(ac.hash_strings(cells[perm], 7)) == h[perm]).all()
    assert 0.46 < h.mean() < 0.54
    assert (ac.half_of_cell(ac.hash_strings(cells, 8)) != h).any()
    sites = ac.hash_strings(np.array(["chr7:{}:A:G".format(i % 50) for i in range(4000)], dtype=object), 7)
    f = ac.flip_of_site_cell(sites, ac.hash_strings(cells, 7))
    assert 0.46 < f.mean() < 0.54


# ---------------------------------------------------------------------------------------------------------
# read parsing and main() on a synthetic run folder
# ---------------------------------------------------------------------------------------------------------
READ_COLS = ["molecule_id", "read_name", "cb_rc", "flag", "secondary", "supplementary", "mapq", "strand",
             "ref_start", "ref_end", "introns", "n_ref_alt", "calls", "index_rows"]


def _read(i, cb, start, calls, ir="", secondary="0"):
    return ["m{}".format(i), "molecule/{}".format(i), cb, "0", secondary, "0", "60", "+", str(start),
            str(start + 900), "", "1", calls, ir]


def _write_reads(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write("\t".join(READ_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


def _folder(tmp_path):
    reads = tmp_path / "reads"
    s1, s2 = "100:A:G", "300:C:T"
    # library L1 in two parts; cell AAA has reads in both parts; cell CCC has two states; one secondary read
    _write_reads(str(reads / "L1__source000" / "chr7.reads.tsv.gz"), [
        _read(1, "AAA", 50, s1 + "=REF;" + s2 + "=ALT", "G1|HSC|iso1"),
        _read(2, "AAA", 60, s1 + "=REF"),
        _read(3, "BBB", 70, s1 + "=ALT", "G1|MEP|iso1"),
        _read(4, "CCC", 80, s1 + "=REF", "G1|HSC|iso1;G2|GMP|iso2"),
        _read(5, "BBB", 90, s1 + "=ALT", secondary="256"),
        _read(6, "DDD", 95, s1 + "=OTHER"),
    ])
    _write_reads(str(reads / "L1__source001" / "chr7.reads.tsv.gz"), [
        _read(7, "AAA", 55, s1 + "=ALT;" + s2 + "=ALT"),
        _read(8, "EEE", 65, s2 + "=REF", "G2|MEP|iso3"),
    ])
    _write_reads(str(reads / "L2" / "chr7.reads.tsv.gz"), [
        _read(9, "AAA", 50, s1 + "=REF", "G1|HSC|iso1"),
        _read(10, "FFF", 58, s1 + "=ALT", "G1|HSC|iso1"),
    ])
    dm = pd.DataFrame(dict(uid=["L1__source000", "L1__source001", "L2"], original_uid=["D1", "D1", "D2"],
                           library=["L1", "L1", "L2"], groups=["young", "young", "aged"], donor=["D1", "D1", "D2"]))
    dm.to_csv(tmp_path / "donor_map.tsv", sep="\t", index=False)
    dm[["uid", "groups"]].to_csv(tmp_path / "meta.tsv", sep="\t", index=False)
    # primary REF/ALT of read_sites: D1 site 100: REF reads 1, 2, 4; ALT 3, 7 -> 3/2; site 300: REF 8; ALT 1, 7 -> 1/2
    gt = pd.DataFrame(dict(
        site_id=["chr7:100:A:G", "chr7:300:C:T", "chr7:100:A:G", "chr7:300:C:T"],
        donor=["D1", "D1", "D2", "D2"], primary_REF=[3, 1, 1, 0], primary_ALT=[2, 2, 1, 0],
        genotype=["0/1", "0/1", "0/1", "0/0"], tier=["high", "low", "medium", "high"], pos=[100, 300, 100, 300]))
    gt.to_csv(tmp_path / "gt.tsv.gz", sep="\t", index=False, compression="gzip")
    return tmp_path


def _args(f, out, extra=()):
    return ["--chrom", "chr7", "--reads", str(f / "reads"), "--donor_map", str(f / "donor_map.tsv"),
            "--isv_metadata", str(f / "meta.tsv"), "--genotypes", str(f / "gt.tsv.gz"), "--out", str(out)] + list(extra)


def test_main_merges_library_parts_and_conserves_reads(tmp_path):
    f = _folder(tmp_path)
    assert ac.main(_args(f, tmp_path / "out")) == 0
    run = tmp_path / "out" / "chr7"
    site = pd.read_csv(run / "ase_cells_site_donor.tsv.gz", sep="\t").set_index(["site_id", "donor"])
    r = site.loc[("chr7:100:A:G", "D1")]
    # cells of D1 at site 100: L1:AAA (REF 1, REF 2, ALT 7 -> 2 of 3), L1:BBB (ALT 3), L1:CCC (REF 4)
    assert (r.n_reads, r.REF, r.n_cells, r.cells_REF_major, r.cells_ALT_major, r.U) == (5, 3, 3, 2, 1, 1)
    assert r.tier == "high" and r.site_tier == "high"
    r2 = site.loc[("chr7:100:A:G", "D2")]
    assert (r2.n_reads, r2.REF, r2.n_cells) == (2, 1, 2) and r2.tier == "medium"
    assert ("chr7:300:C:T", "D2") not in site.index  # 0/0 donor
    assert r.A_n_reads + r.B_n_reads == r.n_reads and r.A_n_cells + r.B_n_cells == r.n_cells
    st = pd.read_csv(run / "ase_cells_site_donor_state.tsv.gz", sep="\t", keep_default_na=False)
    d1 = st[(st.site_id == "chr7:100:A:G") & (st.donor == "D1")].set_index("cell_state")
    # CCC carries HSC and GMP rows: two states, left out of the state table
    assert d1.loc["HSC"].n_reads == 3 and d1.loc["MEP"].n_reads == 1 and "GMP" not in d1.index
    log = json.load(open(run / "logs" / "ase_cells.parameters.json"))
    assert log["conservation_mismatches"] == 0 and log["skipped_secondary_or_supplementary"] == 1
    assert log["cells_with_two_or_more_states"] == 1
    assert log["state_excluded_reads_two_states"] == 1
    with pytest.raises(SystemExit):
        ac.main(_args(f, tmp_path / "out"))  # a finished folder refuses a second run


def test_main_stops_when_reads_disagree_with_genotypes(tmp_path):
    f = _folder(tmp_path)
    gt = pd.read_csv(f / "gt.tsv.gz", sep="\t")
    gt.loc[0, "primary_REF"] = 4
    gt.to_csv(f / "gt.tsv.gz", sep="\t", index=False, compression="gzip")
    with pytest.raises(SystemExit, match="differ from primary_REF"):
        ac.main(_args(f, tmp_path / "out"))
    assert os.path.exists(tmp_path / "out" / "chr7" / "logs" / "conservation_mismatches.tsv.gz")


def test_seed_changes_halves_not_tests(tmp_path):
    f = _folder(tmp_path)
    ac.main(_args(f, tmp_path / "a", ["--seed", "1"]))
    ac.main(_args(f, tmp_path / "b", ["--seed", "2"]))
    x = pd.read_csv(tmp_path / "a" / "chr7" / "ase_cells_site_donor.tsv.gz", sep="\t")
    y = pd.read_csv(tmp_path / "b" / "chr7" / "ase_cells_site_donor.tsv.gz", sep="\t")
    cols = ["n_reads", "REF", "n_cells", "U", "binom_p", "sign_p", "flip_p"]
    pd.testing.assert_frame_equal(x[cols], y[cols])


def test_group_tests_flip_p_is_exact_for_small_groups():
    rng = np.random.default_rng(9)
    g = np.repeat(np.arange(60), rng.integers(1, 11, 60))
    n = rng.integers(1, 6, len(g))
    r = rng.binomial(n, 0.5)
    t = ac.group_tests(g, r, n)
    d = 2 * r - n
    assert (t.S_multi > 0).sum() > 30
    for gi in t.index[t.S_multi > 0]:
        a = np.abs(d[g == gi])
        a = a[a > 0]
        assert t.loc[gi, "flip_method"] == "exact"
        assert np.isclose(t.loc[gi, "flip_p"], _enumerate_flip(a, abs(int(d[g == gi].sum()))), rtol=1e-12)


def test_site_batches_never_change_a_result(tmp_path):
    f = _folder(tmp_path)
    ac.main(_args(f, tmp_path / "one"))
    ac.main(_args(f, tmp_path / "many", ["--batch_rows", "1"]))
    log = json.load(open(tmp_path / "many" / "chr7" / "logs" / "ase_cells.parameters.json"))
    assert log["site_batches"] == 2
    for t in ("ase_cells_site_donor", "ase_cells_site_donor_state"):
        x = open(tmp_path / "one" / "chr7" / (t + ".tsv.gz"), "rb").read()
        y = open(tmp_path / "many" / "chr7" / (t + ".tsv.gz"), "rb").read()
        assert gzip.decompress(x) == gzip.decompress(y), t


def test_batched_tables_equal_one_table_on_random_rows():
    rng = np.random.default_rng(12)
    m = 6000
    site = np.sort(rng.integers(0, 300, m))
    cells = np.array(["L{}:c{}".format(i % 4, i) for i in range(500)], dtype=object)
    cell = rng.integers(0, 500, m)
    lib_of = np.array([c.split(":")[0] for c in cells])
    donors = {"L0": "D1", "L1": "D1", "L2": "D2", "L3": "D3"}
    n = rng.integers(1, 7, m)
    df = pd.DataFrame(dict(
        site_id=pd.Categorical.from_codes(site, categories=pd.Index(["chr7:{}:A:G".format(i) for i in range(300)])),
        donor=pd.Categorical([donors[x] for x in lib_of[cell]]),
        cell=pd.Categorical.from_codes(cell, categories=pd.Index(cells)),
        cell_state=pd.Categorical(rng.choice(["HSC", "MEP", "GMP"], m)),
        REF=rng.binomial(n, 0.5).astype(np.int32), n=n.astype(np.int32)))
    df = df.drop_duplicates(["site_id", "cell"]).reset_index(drop=True)
    sh = ac.hash_strings(df.site_id.cat.categories, 3)
    ch = ac.hash_strings(df.cell.cat.categories, 3)
    for keys in (["site_id", "donor"], ["site_id", "donor", "cell_state"]):
        whole = ac.ase_cell_table(df, keys, sh, ch)
        parts = [ac.ase_cell_table(df.iloc[lo:hi], keys, sh, ch)
                 for lo, hi in ac.site_row_batches(df.site_id.cat.codes.values, 500)]
        assert len(parts) > 5
        pd.testing.assert_frame_equal(whole, pd.concat(parts, ignore_index=True))
    with pytest.raises(SystemExit):
        ac.site_row_batches(np.array([0, 2, 1]), 10)
