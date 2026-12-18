#!/usr/bin/env python3
"""Within-donor allelic tests on one chromosome: allele-specific expression (ASE), allele x isoform usage
(isoform QTL) and allele x junction usage (splicing QTL), pooled across donors, per cell state and per
covariate group.

Inputs are the read_sites outputs of every library (``<reads>/<uid>/<chrom>.reads.tsv.gz`` and
``.site_counts.tsv.gz``), the donor map and the ISV run metadata.

1. Donor genotype per site: all-alignment REF and ALT counts summed over the donor's libraries, binomial
   genotype likelihood with ``--error_rate`` (read_alleles.genotype_call). Only 0/1 donors enter steps 2-5.
2. Records: primary alignments (not secondary, not supplementary) of heterozygous donors with a REF or ALT
   call at the site and a row in the molecule index (gene, cell state, final isoform).
3. Tests per (site, gene, feature), feature = a final isoform or an intron observed in the records.
   The 2x2 table of a stratum is [[REF & feature, REF & not], [ALT & feature, ALT & not]]; for an intron the
   table holds only records whose read spans both intron flanks. Strata families follow the PILRA
   rs1859788 protocol (rs1859788_association.py, 2026-11-19): donor; donor x cell state; donor, cells
   carrying both alleles; cell, cells carrying both alleles. Mantel-Haenszel odds ratio, Robins-Breslow-
   Greenland 95% interval, CMH chi-square with continuity correction, Breslow-Day (not for cell strata),
   per-donor Fisher exact. A table with an empty row or column carries no information and is not used.
4. Cell-state-specific: per (site, gene, feature, cell state), strata = donor. Cochran's Q across states of
   the per-state MH log odds ratios (inverse RGB variance weights).
5. Covariate-specific: library groups map to covariates (young, aged, MDS, AML, xenograft, iPSC, anemia).
   Per (site, gene, feature, covariate), strata = donor x cell state; per (donor, covariate) unit the MH log
   odds ratio over cell-state strata; Cochran's Q across covariates.
6. ASE: per (site, donor) and per (site, donor, cell state), two-sided binomial test of the REF fraction
   against 0.5 on primary alignments.
7. Haplotype-extended isoform tests (--phase_dir): the phased reads of each site-level (site, gene) test's
   gene get the site's allele from their read-backed haplotype, also when they miss the site.

Tier selection (--tiers, --tier_scope) and the --region window select rows; they remove none. A finished
run writes logs/allelic_tests.parameters.json, and a folder that holds one refuses a second run.

Memory. Every test lives inside one (site, gene), so the run takes whole sites in batches of at most
--batch_records records (site-level, then haplotype) and adds BH over the joined tables; batch size never
changes a result. Junction counts come per (site, gene) group from per-segment sums over chunks of
introns, never from a (record x intron) table: one indel allele of chr7 ENSG00000075624 spans 6.8e9
(record, intron) pairs.

The array implementation of the stratified statistics reproduces statsmodels StratifiedTable (tested in
tests/test_snp_allelic_tests.py). P-values use chi2.sf; statsmodels uses 1 - chi2.cdf, which equals 0
below about 1e-16. BH correction runs within each test family over the tests that have a p-value.

Run: python -m altanalyze3.components.snp.allelic_tests --chrom chr7 --reads READS --donor_map donor_map.tsv \\
        --isv_metadata metadata.tsv --out STATS
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import json
import os
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy import stats

try:
    from altanalyze3.components.bam.read_alleles import genotype_call
except ImportError:
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bam"))
    from read_alleles import genotype_call

FAMILIES = ("donor", "donor_x_cell_state", "donor__biallelic_cells_only", "cell__biallelic_cells_only")
Z975 = stats.norm.ppf(0.975)


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def covariate_of(group):
    """Coarse covariate of an ISV library group label."""
    g = str(group)
    if "MISTRG" in g:
        return "xenograft"
    if "iPSC" in g:
        return "iPSC"
    if g == "young":
        return "young"
    if g == "aged":
        return "aged"
    if g.lower().startswith("anemia"):
        return "anemia"
    if g.startswith("MDS"):
        return "MDS"
    if "AML" in g:
        return "AML"
    return "other:" + g


# ---------------------------------------------------------------------------------------------------------
# stratified 2x2 statistics, vectorised over many tests
# ---------------------------------------------------------------------------------------------------------
def stratified_arrays(a, b, c, d, test, n_tests, breslow_day=True):
    """MH OR, RGB 95% CI, CMH p (continuity corrected), Breslow-Day p for every test over its strata.
    a, b, c, d: per-stratum counts; test: per-stratum test index. Uninformative strata (an empty row or
    column) are left out, as in the PILRA protocol."""
    a, b, c, d = (np.asarray(x, dtype=float) for x in (a, b, c, d))
    test = np.asarray(test, dtype=np.int64)
    out = dict(strata_informative=np.zeros(n_tests, dtype=np.int64))
    inf = ((a + b) > 0) & ((c + d) > 0) & ((a + c) > 0) & ((b + d) > 0)
    a, b, c, d, t = a[inf], b[inf], c[inf], d[inf], test[inf]
    n = a + b + c + d
    bc = lambda w: np.bincount(t, weights=w, minlength=n_tests)
    out["strata_informative"] = np.bincount(t, minlength=n_tests)
    has = out["strata_informative"] > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        s_ad, s_bc = bc(a * d / n), bc(b * c / n)
        orr = np.where(has, s_ad / s_bc, np.nan)
        apd = a + d
        va = bc(apd * a * d / n ** 2) / s_ad ** 2
        va += bc(apd * b * c / n ** 2 + (1 - apd / n) * a * d / n) / (s_ad * s_bc)
        va += bc((1 - apd / n) * b * c / n) / s_bc ** 2
        se = np.sqrt(va / 2)
        lor = np.log(orr)
        out["MH_OR"] = orr
        out["log_MH_OR"] = np.where(has, lor, np.nan)
        out["log_MH_OR_se"] = np.where(has, se, np.nan)
        out["CI_low"] = np.where(has, np.exp(lor - Z975 * se), np.nan)
        out["CI_high"] = np.where(has, np.exp(lor + Z975 * se), np.nan)
        num = np.abs(bc(a - (a + b) * (a + c) / n)) - 0.5
        den = bc((a + b) * (a + c) * (b + d) * (c + d) / (n ** 2 * (n - 1)))
        stat = num ** 2 / den
        out["CMH_stat"] = np.where(has, stat, np.nan)
        out["CMH_p"] = np.where(has, stats.chi2.sf(stat, 1), np.nan)
        if breslow_day:
            r = orr[t]
            qa = 1 - r
            qb = r * ((a + b) + (a + c)) + (d - a)
            qc = -r * (a + b) * (a + c)
            e11 = (-qb + np.sqrt(qb ** 2 - 4 * qa * qc)) / (2 * qa)
            v11 = 1 / (1 / e11 + 1 / ((a + c) - e11) + 1 / ((a + b) - e11) + 1 / ((d - a) + e11))
            bd = bc((a - e11) ** 2 / v11)
            df = out["strata_informative"] - 1
            out["BreslowDay_p"] = np.where(df >= 1, stats.chi2.sf(bd, np.maximum(df, 1)), np.nan)
        else:
            out["BreslowDay_p"] = np.full(n_tests, np.nan)
    return out


def bh(p):
    """Benjamini-Hochberg over the finite p-values; NaN stays NaN."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m:
        order = np.argsort(p[ok])
        ranked = p[ok][order] * m / np.arange(1, m + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        qq = np.empty(m)
        qq[order] = np.minimum(ranked, 1.0)
        q[ok] = qq
    return q


def cochran_q(lor, se, key):
    """Cochran's Q heterogeneity of log odds ratios within each key (finite lor and se > 0 only)."""
    df = pd.DataFrame(dict(key=key, lor=lor, se=se))
    df = df[np.isfinite(df.lor) & np.isfinite(df.se) & (df.se > 0)]
    if df.empty:
        return pd.DataFrame(columns=["key", "k", "Q", "Q_df", "Q_p", "I2", "pooled_log_OR_fixed"])
    df["w"] = 1 / df.se ** 2
    g = df.groupby("key")
    sw = g.w.sum()
    mu = (df.w * df.lor).groupby(df.key).sum() / sw
    df["mu"] = df.key.map(mu)
    q = (df.w * (df.lor - df.mu) ** 2).groupby(df.key).sum()
    k = g.size()
    res = pd.DataFrame(dict(k=k, Q=q, pooled_log_OR_fixed=mu)).reset_index().rename(columns={"index": "key"})
    res["Q_df"] = res.k - 1
    with np.errstate(divide="ignore", invalid="ignore"):
        res["Q_p"] = np.where(res.Q_df >= 1, stats.chi2.sf(res.Q, np.maximum(res.Q_df, 1)), np.nan)
        res["I2"] = np.where((res.Q_df >= 1) & (res.Q > 0), np.clip((res.Q - res.Q_df) / res.Q, 0, 1), np.nan)
    return res


# ---------------------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------------------
def load_libraries(donor_map, isv_metadata):
    dm = pd.read_csv(donor_map, sep="\t", dtype=str)
    md = pd.read_csv(isv_metadata, sep="\t", dtype=str)[["uid", "groups"]]
    lib = md.merge(dm[["uid", "donor"]], on="uid", how="left", validate="1:1")
    if lib.donor.isna().any():
        raise SystemExit("libraries without a donor: {}".format(lib.uid[lib.donor.isna()].tolist()))
    lib["covariate"] = lib.groups.map(covariate_of)
    lib["unit"] = lib.donor + "|" + lib.covariate
    return lib


def donor_genotypes(reads_dir, chrom, lib, error_rate):
    rows = []
    missing = []
    for r in lib.itertuples():
        p = os.path.join(reads_dir, r.uid, "{}.site_counts.tsv.gz".format(chrom))
        if not os.path.exists(p):
            missing.append(r.uid)
            continue
        sc = pd.read_csv(p, sep="\t", dtype={"site_id": str})
        sc["uid"], sc["donor"] = r.uid, r.donor
        rows.append(sc)
    if missing:
        raise SystemExit("site_counts missing for {} libraries: {}".format(len(missing), missing))
    sc = pd.concat(rows, ignore_index=True)
    cols = ["all_REF", "all_ALT", "all_OTHER", "all_SPLICE", "all_DEL",
            "primary_REF", "primary_ALT", "primary_OTHER"]
    g = sc.groupby(["site_id", "donor"], sort=False)
    dg = g[cols].sum().reset_index()
    dg["n_libraries"] = g.size().values
    lib_calls = sc.assign(call=sc.uid + "=" + sc.all_REF.astype(str) + "/" + sc.all_ALT.astype(str))
    dg["library_ref_alt"] = lib_calls.groupby(["site_id", "donor"], sort=False).call.agg(";".join).values
    calls = [genotype_call(int(x), int(y), error_rate) for x, y in zip(dg.all_REF, dg.all_ALT)]
    dg["genotype"] = [c[0] for c in calls]
    dg["GQ"] = [c[1] for c in calls]
    with np.errstate(invalid="ignore", divide="ignore"):
        dg["alt_fraction"] = dg.all_ALT / (dg.all_REF + dg.all_ALT)
    # tier and source belong to the donor panel, so they are taken per (site, donor), never per site
    meta = sc.drop_duplicates(["site_id", "donor"]).set_index(["site_id", "donor"])[
        ["pos", "ref", "alt", "vtype", "tier", "source"]]
    tiers_per_donor_site = sc.groupby(["site_id", "donor"], sort=False).tier.nunique()
    if (tiers_per_donor_site > 1).any():
        raise AssertionError("libraries of one donor disagree on the tier of {} sites".format(
            int((tiers_per_donor_site > 1).sum())))
    dg = dg.join(meta, on=["site_id", "donor"])
    return dg


def load_records(reads_dir, chrom, lib, het, region=None):
    """Primary-alignment REF/ALT records of heterozygous donors at their heterozygous sites, one per
    (read, site, molecule-index row). Records without an index row are counted, not returned.
    read_sites writes reads in BAM order (sorted by start), so with `region` a library stops at the first read
    that starts after the region and skips reads that end before it; an unsorted table stops the run."""
    recs = []
    counts = Counter()
    for r in lib.itertuples():
        p = os.path.join(reads_dir, r.uid, "{}.reads.tsv.gz".format(chrom))
        het_sites = het.get(r.donor)
        if not het_sites:
            continue
        with gzip.open(p, "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ix = {k: head.index(k) for k in ("secondary", "supplementary", "calls", "cb_rc", "read_name",
                                             "index_rows", "molecule_id", "ref_start", "ref_end", "introns")}
            last_start = -1
            for line in fh:
                row = line.rstrip("\n").split("\t")
                start, end = int(row[ix["ref_start"]]), int(row[ix["ref_end"]])
                if start < last_start:
                    raise SystemExit("{}: reads table is not sorted by start ({} after {})".format(p, start, last_start))
                last_start = start
                if region:
                    if start > region[1]:
                        counts["libraries_stopped_after_region"] += 1
                        break
                    if end < region[0]:
                        continue
                if row[ix["secondary"]] != "0" or row[ix["supplementary"]] != "0":
                    counts["skipped_secondary_or_supplementary"] += 1
                    continue
                calls = []
                for c in row[ix["calls"]].split(";"):
                    sid, cls = c.rsplit("=", 1)
                    if cls in ("REF", "ALT"):
                        full = chrom + ":" + sid
                        if full in het_sites:
                            calls.append((full, cls == "REF"))
                if not calls:
                    continue
                cb = row[ix["cb_rc"]]
                if not cb:
                    raise SystemExit("{}: heterozygote read {} without a cell barcode".format(r.uid, row[ix["read_name"]]))
                ir = row[ix["index_rows"]]
                idx = [x.split("|") for x in ir.split(";")] if ir else []
                counts["het_site_calls"] += len(calls)
                if not idx:
                    counts["het_site_calls_without_index_row"] += len(calls)
                    continue
                for full, is_ref in calls:
                    for gene, ct, fin in idx:
                        recs.append((full, r.donor, r.uid, r.unit, r.covariate, r.uid + ":" + cb, ct,
                                     gene, fin or "unassigned", int(is_ref), row[ix["molecule_id"]],
                                     start, end, row[ix["introns"]]))
    cols = ["site_id", "donor", "uid", "unit", "covariate", "cell", "cell_state", "gene", "final", "A",
            "molecule_id", "ref_start", "ref_end", "introns"]
    df = pd.DataFrame.from_records(recs, columns=cols)
    for c in ("site_id", "donor", "uid", "unit", "covariate", "cell", "cell_state", "gene", "final"):
        df[c] = df[c].astype("category")
    return df, counts


# ---------------------------------------------------------------------------------------------------------
# tests
# ---------------------------------------------------------------------------------------------------------
def feature_tables(df, feature_col, stratum_cols, test_extra=()):
    """Per-stratum 2x2 counts for every (site, gene, [extra], feature) test. df has one row per record with
    columns A (1 = REF) and `feature_col`; for junctions df carries one row per (record, spanned intron)."""
    group = ["site_id", "gene"] + list(test_extra)
    skeys = group + list(stratum_cols)
    st = df.groupby(skeys, observed=True).A.agg(["sum", "count"]).reset_index()
    st = st.rename(columns={"sum": "nA", "count": "n"})
    st["nG"] = st.n - st.nA
    ft = df.groupby(skeys + [feature_col], observed=True).A.agg(["sum", "count"]).reset_index()
    ft = ft.rename(columns={"sum": "nAX", "count": "nX"})
    ft = ft.merge(st, on=skeys, how="left", validate="m:1")
    ft["a"], ft["c"] = ft.nAX, ft.nX - ft.nAX
    ft["b"], ft["d"] = ft.nA - ft.a, ft.nG - ft.c
    tests = ft[group + [feature_col]].drop_duplicates().reset_index(drop=True)
    tests["test"] = np.arange(len(tests))
    ft = ft.merge(tests, on=group + [feature_col], how="left", validate="m:1")
    # group-level totals (all strata of the group, with or without the feature)
    gt = st.groupby(group, observed=True).agg(strata_total=("n", "size"), reads=("n", "sum"),
                                               A_total=("nA", "sum"), G_total=("nG", "sum")).reset_index()
    tests = tests.merge(gt, on=group, how="left", validate="m:1")
    fx = ft.groupby("test").agg(A_feature=("a", "sum"), G_feature=("c", "sum"))
    tests = tests.join(fx, on="test")
    tests["A_other"] = tests.A_total - tests.A_feature
    tests["G_other"] = tests.G_total - tests.G_feature
    return ft, tests


def run_family(df, feature_col, stratum_cols, label, extra=(), breslow_day=True):
    ft, tests = feature_tables(df, feature_col, stratum_cols, extra)
    res = stratified_arrays(ft.a.values, ft.b.values, ft.c.values, ft.d.values, ft.test.values, len(tests),
                            breslow_day=breslow_day and not label.startswith("cell"))
    for k, v in res.items():
        tests[k] = v
    tests["strata"] = label
    with np.errstate(invalid="ignore", divide="ignore"):
        tests["REF_fraction_in_feature"] = tests.A_feature / (tests.A_feature + tests.G_feature)
        tests["REF_fraction_in_other"] = tests.A_other / (tests.A_other + tests.G_other)
    return tests.drop(columns=["test"])


def biallelic_subset(df):
    """Records of cells that carry both alleles of the site among the (site, gene) records."""
    g = df.groupby(["site_id", "gene", "cell"], observed=True).A.agg(["sum", "count"])
    bi = g[(g["sum"] > 0) & (g["sum"] < g["count"])].reset_index()[["site_id", "gene", "cell"]]
    return df.merge(bi, on=["site_id", "gene", "cell"], how="inner")


# junction families: (label, test columns beyond (site, gene, junction), strata columns, biallelic cells only)
JUNCTION_FAMILIES = (
    ("donor", (), ("donor",), False),
    ("donor_x_cell_state", (), ("donor", "cell_state"), False),
    ("donor__biallelic_cells_only", (), ("donor",), True),
    ("cell__biallelic_cells_only", (), ("cell",), True),
    ("state|donor", ("cell_state",), ("donor",), False),
    ("covariate|donor_x_cell_state", ("covariate",), ("donor", "cell_state"), False),
)
JUNCTION_TEST_COLUMNS = ["strata_total", "A_included", "A_excluded", "G_included", "G_excluded"]


def biallelic_mask(df):
    """True for records of cells that carry both alleles among the (site, gene) records (biallelic_subset)."""
    g = df.groupby(["site_id", "gene", "cell"], observed=True).A
    s, n = g.transform("sum").values, g.transform("count").values
    return (s > 0) & (s < n)


def _segments(keys):
    """Stable order of `keys`, and the start of every run of equal keys in that order."""
    order = np.argsort(keys, kind="stable")
    k = keys[order]
    return order, np.flatnonzero(np.r_[True, k[1:] != k[:-1]])


def _sum_rows(M, rows, n):
    """Sum the rows of M that share an index in `rows` into an (n x columns) array."""
    order, bounds = _segments(rows)
    out = np.zeros((n, M.shape[1]), dtype=np.int64)
    out[rows[order][bounds]] = np.add.reduceat(M[order], bounds, axis=0)
    return out


def _span_counts(start, end, s, e, bounds, chunk_bytes):
    """Per segment of the (pre-sorted) reads, the reads spanning each intron: start <= s - 1 and end >= e + 1.
    Yields (first intron, counts[segments x chunk]) so that only one chunk of the reads x introns matrix
    exists at a time."""
    jc = max(1, int(chunk_bytes // max(len(start), 1)))
    for c0 in range(0, len(s), jc):
        span = (start[:, None] <= s[None, c0:c0 + jc] - 1) & (end[:, None] >= e[None, c0:c0 + jc] + 1)
        yield c0, np.add.reduceat(span.view(np.uint8), bounds, axis=0, dtype=np.int64)


class _JunctionAccumulator:
    """Test rows and stratum rows of one junction family, gathered over (site, gene) groups."""

    def __init__(self, label, extra):
        self.label, self.extra = label, extra
        self.t = defaultdict(list)      # per test
        self.r = defaultdict(list)      # per stratum: a, b, c, d, test
        self.n_tests = 0

    def add(self, site, gene, junctions, extra_values, sums, a, b, c, d, test_local):
        n = len(junctions)
        if not n:
            return
        self.t["site_id"].append(np.full(n, site, dtype=object))
        self.t["gene"].append(np.full(n, gene, dtype=object))
        self.t["junction"].append(np.asarray(junctions, dtype=object))
        if self.extra:
            self.t[self.extra[0]].append(np.asarray(extra_values, dtype=object))
        for k, v in zip(JUNCTION_TEST_COLUMNS, sums):
            self.t[k].append(np.asarray(v, dtype=np.int64))
        for k, v in zip("abcd", (a, b, c, d)):
            self.r[k].append(np.asarray(v, dtype=np.int64))
        self.r["test"].append(np.asarray(test_local, dtype=np.int64) + self.n_tests)
        self.n_tests += n

    def frame(self):
        cols = ["site_id", "gene", "junction"] + list(self.extra) + JUNCTION_TEST_COLUMNS
        if not self.n_tests:
            tests = pd.DataFrame({c: pd.Series(dtype=object if c in ("site_id", "gene", "junction") + self.extra
                                               else np.int64) for c in cols})
            r = {k: np.zeros(0, dtype=np.int64) for k in ("a", "b", "c", "d", "test")}
        else:
            tests = pd.DataFrame({c: np.concatenate(self.t[c]) for c in cols})
            r = {k: np.concatenate(v) for k, v in self.r.items()}
        res = stratified_arrays(r["a"], r["b"], r["c"], r["d"], r["test"], len(tests),
                                breslow_day=not self.label.startswith("cell"))
        for k, v in res.items():
            tests[k] = v
        tests["strata"] = self.label
        tests["reads"] = tests[["A_included", "A_excluded", "G_included", "G_excluded"]].sum(axis=1).astype(np.int64)
        return tests


def junction_tables(df, bi_mask, log=None, chunk_bytes=1 << 26):
    """Allele x inclusion tests of every intron seen in each (site, gene) group, for the six junction families.
    A stratum's table is [[REF & carries intron, REF & spans without it], [ALT & carries, ALT & spans without]]
    over the records whose read spans both intron flanks (start <= intron start - 1, end >= intron end + 1).
    The counts come straight from per-segment sums over chunks of introns, one (site, gene) group at a
    time: memory follows the group's reads x one chunk of introns, never the (record, intron) pairs. The
    cell family passes every stratum with a carried intron and counts the other spanned cells in
    strata_total: a stratum with an empty 'carries' column adds nothing to any statistic. The two biallelic
    families test only the introns that records of biallelic cells carry. Row order, test order and every
    value equal the row-per-(record, intron) implementation (tests/test_snp_allelic_tests.py)."""
    log = {} if log is None else log
    acc = {lab: _JunctionAccumulator(lab, extra) for lab, extra, _, _ in JUNCTION_FAMILIES}
    if df.empty:
        return {lab: a.frame() for lab, a in acc.items()}
    codes, cats, ncat = {}, {}, {}
    for c in ("donor", "cell_state", "covariate", "cell"):
        codes[c] = df[c].cat.codes.values.astype(np.int64)
        cats[c] = np.asarray(df[c].cat.categories, dtype=object)
        ncat[c] = max(len(cats[c]), 1)
        if (codes[c] < 0).any():
            raise AssertionError("records without a {}: {}".format(c, int((codes[c] < 0).sum())))
    A_all = df.A.values.astype(bool)
    bi_all = np.asarray(bi_mask, dtype=bool)
    start_all, end_all = df.ref_start.values.astype(np.int64), df.ref_end.values.astype(np.int64)
    intr_all = df.introns.values
    n_pairs = n_groups = n_not_spanning = 0
    for (site, gene), idx in df.groupby(["site_id", "gene"], observed=True).indices.items():
        sets = [set(x.split(";")) if x else set() for x in intr_all[idx]]
        uniq = sorted(set().union(*sets))
        if not uniq:
            continue
        L = len(uniq)
        jindex = {x: k for k, x in enumerate(uniq)}
        s = np.array([int(x.split("-")[0]) for x in uniq], dtype=np.int64)
        e = np.array([int(x.split("-")[1]) for x in uniq], dtype=np.int64)
        st, en = start_all[idx], end_all[idx]
        ci = np.fromiter((i for i, x in enumerate(sets) for _ in x), dtype=np.int64)
        cj = np.fromiter((jindex[y] for x in sets for y in x), dtype=np.int64)
        ok = (st[ci] <= s[cj] - 1) & (en[ci] >= e[cj] + 1)       # a carried intron counts only where spanned
        n_not_spanning += int((~ok).sum())
        ci, cj = ci[ok], cj[ok]
        d, c, v, b, a = (codes["donor"][idx], codes["cell_state"][idx], codes["covariate"][idx], bi_all[idx],
                         A_all[idx])
        # coarse segments: (donor, cell state, covariate, biallelic, allele)
        key = (((d * ncat["cell_state"] + c) * ncat["covariate"] + v) * 2 + b) * 2 + a
        order, bounds = _segments(key)
        seg = np.empty(len(key), dtype=np.int64)
        seg[order] = np.cumsum(np.r_[True, key[order][1:] != key[order][:-1]]) - 1
        ukey = key[order][bounds]
        S = np.zeros((len(bounds), L), dtype=np.int64)
        for c0, cnt in _span_counts(st[order], en[order], s, e, bounds, chunk_bytes):
            S[:, c0:c0 + cnt.shape[1]] = cnt
        I = np.bincount(seg[ci] * L + cj, minlength=len(bounds) * L).reshape(len(bounds), L)
        n_pairs += int(S.sum()); n_groups += 1
        ua = ukey % 2; r_ = ukey // 2; ub = r_ % 2; r_ //= 2
        comp = dict(covariate=r_ % ncat["covariate"], cell_state=(r_ // ncat["covariate"]) % ncat["cell_state"],
                    donor=r_ // ncat["covariate"] // ncat["cell_state"])
        # the biallelic families test the introns that biallelic records carry (spanned or not), as
        # junction_records(biallelic_subset(df)) did: an intron only monoallelic cells carry is not tested there
        lb = np.flatnonzero(b)
        in_bi = np.zeros(L, dtype=bool)
        in_bi[np.fromiter((jindex[y] for i in lb for y in sets[i]), dtype=np.int64)] = True
        bi_tot = None
        for lab, extra, strata, bi_only in JUNCTION_FAMILIES:
            if strata == ("cell",):
                continue
            sel = (ub == 1) if bi_only else np.ones(len(ukey), dtype=bool)
            if not sel.any():
                continue
            fk = np.zeros(int(sel.sum()), dtype=np.int64)
            for col in extra + strata:
                fk = fk * ncat[col] + comp[col][sel]
            uf, finv = np.unique(fk, return_inverse=True)
            rows = finv * 2 + ua[sel]                                     # odd rows: REF
            Sf, If = _sum_rows(S[sel], rows, 2 * len(uf)), _sum_rows(I[sel], rows, 2 * len(uf))
            spA, spG, inA, inG = Sf[1::2], Sf[0::2], If[1::2], If[0::2]
            if lab == "donor__biallelic_cells_only":
                bi_tot = (spA.sum(0), spG.sum(0), inA.sum(0), inG.sum(0))
            jj, ff = np.nonzero((spA + spG).T > 0)                         # junction-major, then stratum order
            if bi_only:
                keep = in_bi[jj]
                jj, ff = jj[keep], ff[keep]
            if not len(jj):
                continue
            ra, rc = inA[ff, jj], inG[ff, jj]
            rb, rd = spA[ff, jj] - ra, spG[ff, jj] - rc
            inner = 1
            for col in strata:
                inner *= ncat[col]
            ecode = uf[ff] // inner if extra else np.zeros(len(ff), dtype=np.int64)
            tk = jj * (ncat[extra[0]] if extra else 1) + ecode
            new = np.r_[True, tk[1:] != tk[:-1]]
            tstart = np.flatnonzero(new)
            sums = [np.diff(np.r_[tstart, len(tk)])] + [np.add.reduceat(x, tstart) for x in (ra, rb, rc, rd)]
            ev = cats[extra[0]][ecode[tstart]] if extra else None
            acc[lab].add(site, gene, np.asarray(uniq, dtype=object)[jj[tstart]], ev, sums, ra, rb, rc, rd,
                         np.cumsum(new) - 1)
        # cell family: biallelic records, strata = cells
        if len(lb):
            cell = codes["cell"][idx][lb]
            ckey = cell * 2 + a[lb]
            corder, cbounds = _segments(ckey)
            useg = ckey[corder][cbounds]
            ucell, ual = useg // 2, useg % 2
            cell_new = np.r_[True, ucell[1:] != ucell[:-1]]
            cell_bounds = np.flatnonzero(cell_new)
            cell_ord = np.cumsum(cell_new) - 1                            # cell ordinal of each (cell, allele) segment
            ncell = len(cell_bounds)
            rowref = np.full((ncell, 2), -1, dtype=np.int64)
            rowref[cell_ord, ual] = np.arange(len(useg))
            pos = np.full(len(idx), -1, dtype=np.int64); pos[lb] = np.arange(len(lb))
            seg_c = np.empty(len(lb), dtype=np.int64)
            seg_c[corder] = np.cumsum(np.r_[True, ckey[corder][1:] != ckey[corder][:-1]]) - 1
            m = b[ci]
            pseg = seg_c[pos[ci[m]]]
            pk = cj[m] * ncell + cell_ord[pseg]                           # junction-major, then cell order
            upk, pinv = np.unique(pk, return_inverse=True)
            pal = ual[pseg]
            pinA = np.bincount(pinv, weights=pal == 1, minlength=len(upk)).astype(np.int64)
            pinG = np.bincount(pinv, weights=pal == 0, minlength=len(upk)).astype(np.int64)
            pj, pc = upk // ncell, upk % ncell
            pspA = np.zeros(len(upk), dtype=np.int64); pspG = np.zeros(len(upk), dtype=np.int64)
            strata_total = np.zeros(L, dtype=np.int64)
            for c0, cnt in _span_counts(st[lb][corder], en[lb][corder], s, e, cbounds, chunk_bytes):
                w = cnt.shape[1]
                strata_total[c0:c0 + w] = (np.add.reduceat(cnt, cell_bounds, axis=0) > 0).sum(0)
                mm = (pj >= c0) & (pj < c0 + w)
                for al, tgt in ((1, pspA), (0, pspG)):
                    rr = rowref[pc[mm], al]
                    tgt[mm] = np.where(rr >= 0, cnt[np.maximum(rr, 0), pj[mm] - c0], 0)
            tj = np.flatnonzero((strata_total > 0) & in_bi)
            if bi_tot is None or not np.array_equal(tj, np.flatnonzero(((bi_tot[0] + bi_tot[1]) > 0) & in_bi)):
                raise AssertionError("cell family tests differ from the biallelic donor family at {} {}".format(site, gene))
            spA_t, spG_t, inA_t, inG_t = (x[tj] for x in bi_tot)
            sums = [strata_total[tj], inA_t, spA_t - inA_t, inG_t, spG_t - inG_t]
            tmap = np.full(L, -1, dtype=np.int64); tmap[tj] = np.arange(len(tj))
            acc["cell__biallelic_cells_only"].add(site, gene, np.asarray(uniq, dtype=object)[tj], None, sums,
                                                  pinA, pspA - pinA, pinG, pspG - pinG, tmap[pj])
    log["junction_records"] = log.get("junction_records", 0) + n_pairs
    log["junction_site_gene_groups"] = log.get("junction_site_gene_groups", 0) + n_groups
    log["junction_carried_introns_not_spanned"] = log.get("junction_carried_introns_not_spanned", 0) + n_not_spanning
    return {lab: a_.frame() for lab, a_ in acc.items()}


def per_donor_fisher(df, feature_col):
    """PILRA per-donor Fisher exact for every (site, gene, feature, donor)."""
    st = df.groupby(["site_id", "gene", "donor"], observed=True).A.agg(["sum", "count"]).reset_index()
    st.columns = ["site_id", "gene", "donor", "nA", "n"]
    ft = df.groupby(["site_id", "gene", "donor", feature_col], observed=True).A.agg(["sum", "count"]).reset_index()
    ft.columns = ["site_id", "gene", "donor", feature_col, "nAX", "nX"]
    feats = ft[["site_id", "gene", feature_col]].drop_duplicates()
    full = feats.merge(st, on=["site_id", "gene"], how="inner")
    full = full.merge(ft, on=["site_id", "gene", "donor", feature_col], how="left").fillna({"nAX": 0, "nX": 0})
    full["A_feature"] = full.nAX.astype(int)
    full["G_feature"] = (full.nX - full.nAX).astype(int)
    full["A_other"] = (full.nA - full.nAX).astype(int)
    full["G_other"] = (full.n - full.nA - (full.nX - full.nAX)).astype(int)
    ors, ps = [], []
    for a, b, c, d in zip(full.A_feature, full.A_other, full.G_feature, full.G_other):
        o, p = stats.fisher_exact([[a, b], [c, d]])
        ors.append(o); ps.append(p)
    full["fisher_OR"], full["fisher_p"] = ors, ps
    return full.drop(columns=["nAX", "nX", "nA", "n"])


def ase_tables(dg_het, records):
    """Binomial REF fraction vs 0.5 per (site, donor) over all primary reads at the site, and per
    (site, donor, cell state) over index-joined records."""
    a = dg_het[["site_id", "donor", "primary_REF", "primary_ALT"]].copy()
    a["n"] = a.primary_REF + a.primary_ALT
    a = a[a.n > 0]
    a["REF_fraction"] = a.primary_REF / a.n
    a["binom_p"] = [stats.binomtest(int(k), int(n), 0.5).pvalue for k, n in zip(a.primary_REF, a.n)]
    # one record per (read, site) for the state table: drop the extra rows of multi-gene molecules
    r = records.drop_duplicates(["site_id", "molecule_id"])
    s = r.groupby(["site_id", "donor", "cell_state"], observed=True).A.agg(["sum", "count"]).reset_index()
    s.columns = ["site_id", "donor", "cell_state", "REF", "n"]
    s["ALT"] = s.n - s.REF
    s["REF_fraction"] = s.REF / s.n
    s["binom_p"] = [stats.binomtest(int(k), int(n), 0.5).pvalue for k, n in zip(s.REF, s.n)]
    return a, s


def _drop_unassigned(df, log, key):
    """Molecules without a final isoform (NULL in the molecule index) stay in every table's 'other' counts,
    as in the PILRA protocol, but 'unassigned versus the rest' is not an isoform test: drop those rows."""
    m = df["final"].astype(str) == "unassigned"
    d = log.setdefault("unassigned_feature_rows_dropped", {})
    d[key] = d.get(key, 0) + int(m.sum())
    return df[~m].reset_index(drop=True)


def _concat(frames):
    """Concatenate batch tables; empty batches add no rows (all empty: the first, empty, table)."""
    frames = [f for f in frames if f is not None]
    full = [f for f in frames if len(f)]
    if len(full) == 1:
        return full[0].reset_index(drop=True)
    if full:
        return pd.concat(full, ignore_index=True)
    return frames[0].reset_index(drop=True) if frames else pd.DataFrame()


def isoform_tables(rec, bi, log, suffix):
    """Allele x isoform test tables of one batch of whole sites, before BH (finish_isoform adds BH): the four
    PILRA strata families, per-donor Fisher, cell-state-specific, covariate-specific, unit effects, and
    Cochran's Q across states and across covariates. Every test and every Q key lives inside one (site,
    gene), so batches of whole sites give the rows of one run over all sites."""
    rf = lambda *x, **k: _drop_unassigned(run_family(*x, **k), log, suffix + ":" + x[3])
    fam = [rf(rec, "final", ["donor"], "donor"),
           rf(rec, "final", ["donor", "cell_state"], "donor_x_cell_state"),
           rf(bi, "final", ["donor"], "donor__biallelic_cells_only") if len(bi) else None,
           rf(bi, "final", ["cell"], "cell__biallelic_cells_only") if len(bi) else None]
    fisher = _drop_unassigned(per_donor_fisher(rec, "final"), log, suffix + ":fisher")
    st = rf(rec, "final", ["donor"], "state|donor", extra=("cell_state",))
    cv = rf(rec, "final", ["donor", "cell_state"], "covariate|donor_x_cell_state", extra=("covariate",))
    un = rf(rec, "final", ["cell_state"], "unit|cell_state", extra=("unit", "covariate"))
    q = {}
    for name, x in (("state_q", st), ("covariate_q", cv)):
        key = x.site_id.astype(str) + "|" + x.gene.astype(str) + "|" + x.final.astype(str)
        q[name] = cochran_q(x.log_MH_OR.values, x.log_MH_OR_se.values, key.values)
    return dict(families=fam, fisher=fisher, state=st, covariate=cv, unit=un, **q)


def finish_isoform(parts, out, suffix, log):
    """Join the batch tables of isoform_tables, add BH within each family over the whole run, write."""
    iso = _concat([_concat([p["families"][k] for p in parts]) for k in range(4)])
    iso["BH_q_within_strata_family_chrom"] = np.nan
    for lab, g in iso.groupby("strata"):
        iso.loc[g.index, "BH_q_within_strata_family_chrom"] = bh(g.CMH_p.values)
    # undefined statistics are recorded, never filled: 0 or infinite MH OR (a zero margin across all strata)
    # and tests with no informative stratum
    log["isoform_tests_by_family" + suffix] = {lab: dict(
        tests=int(len(g)), with_p=int(g.CMH_p.notna().sum()), no_informative_stratum=int((g.strata_informative == 0).sum()),
        MH_OR_zero=int((g.MH_OR == 0).sum()), MH_OR_infinite=int(np.isinf(g.MH_OR).sum()),
        CI_undefined=int((g.strata_informative > 0).sum() - np.isfinite(g.CI_low).sum()))
        for lab, g in iso.groupby("strata")}
    log["isoform_tests" + suffix] = write(iso, os.path.join(out, "isoform_tests{}.tsv.gz".format(suffix)))
    log["isoform_per_donor_fisher" + suffix] = write(_concat([p["fisher"] for p in parts]),
                                                     os.path.join(out, "isoform_per_donor_fisher{}.tsv.gz".format(suffix)))
    for name, table in (("state", "isoform_state_tests"), ("covariate", "isoform_covariate_tests")):
        x = _concat([p[name] for p in parts])
        x["BH_q_within_family_chrom"] = bh(x.CMH_p.values)
        log[table + suffix] = write(x, os.path.join(out, "{}{}.tsv.gz".format(table, suffix)))
    log["isoform_unit_effects" + suffix] = write(_concat([p["unit"] for p in parts]),
                                                 os.path.join(out, "isoform_unit_effects{}.tsv.gz".format(suffix)))
    for name, table in (("state_q", "isoform_state_heterogeneity"), ("covariate_q", "isoform_covariate_heterogeneity")):
        x = _concat([p[name] for p in parts])
        if len(x):
            x = x.sort_values("key", kind="stable").reset_index(drop=True)      # cochran_q order: by key
        x["Q_BH_q_chrom"] = bh(x.Q_p.values)
        log[table + suffix] = write(x, os.path.join(out, "{}{}.tsv.gz".format(table, suffix)))


def isoform_suite(rec, bi, out, suffix, log):
    """Allele x isoform tests of all sites in one batch (isoform_tables, then finish_isoform)."""
    finish_isoform([isoform_tables(rec, bi, log, suffix)], out, suffix, log)


def finish_junctions(parts, out, log):
    """Join the batch tables of junction_tables, add BH within each family over the whole run, write."""
    fam = {lab: _concat([p[lab] for p in parts]) for lab, _, _, _ in JUNCTION_FAMILIES}
    jt = _concat([fam[lab] for lab in FAMILIES])
    jt["BH_q_within_strata_family_chrom"] = np.nan
    for lab, g in jt.groupby("strata"):
        jt.loc[g.index, "BH_q_within_strata_family_chrom"] = bh(g.CMH_p.values)
    log["junction_tests"] = write(jt, os.path.join(out, "junction_tests.tsv.gz"))
    for lab, table in (("state|donor", "junction_state_tests"), ("covariate|donor_x_cell_state", "junction_covariate_tests")):
        x = fam[lab]
        x["BH_q_within_family_chrom"] = bh(x.CMH_p.values)
        log[table] = write(x, os.path.join(out, table + ".tsv.gz"))


HAPLOTYPE_COLUMNS = ["site_id", "donor", "uid", "unit", "covariate", "cell", "cell_state", "gene", "final", "A",
                     "molecule_id"]


class HaplotypeIndex:
    """Phased reads of one chromosome, read once, keyed by (donor, block, gene) for the genes of the
    site-level tests. records(sites) builds the haplotype-extended records of a batch of sites: a primary
    read phased into the block of a heterozygous site gets that site's allele from its haplotype (A = 1 when
    the read's haplotype carries REF), whether or not the read covers the site, for the genes of the
    site-level tests only (`site_genes`: site -> genes of the records that cover the site). Each haplotype
    test thus extends one site-level (site, gene) test with the phased reads of that gene that miss the site
    (the CD33 rs12459419 exon 2 case). A read of another gene in the same block does not enter: a block can
    span many genes."""

    def __init__(self, phase_dir, chrom, lib, het, site_genes):
        self.unit = dict(zip(lib.uid, lib.unit)); self.cov = dict(zip(lib.uid, lib.covariate))
        self.site_genes = site_genes
        self.counts = Counter()
        self.site_blocks = defaultdict(list)          # site -> [(donor, block, phase bit)]
        self.entries = defaultdict(list)              # (donor, block, gene) -> [(uid, cell, state, final, h, molecule)]
        for d in lib.drop_duplicates("donor").donor:
            sp = os.path.join(phase_dir, chrom, "{}.sites.tsv.gz".format(d))
            rp = os.path.join(phase_dir, chrom, "{}.reads.tsv.gz".format(d))
            if not het.get(d):
                continue
            if not (os.path.exists(sp) and os.path.exists(rp)):
                raise SystemExit("phase outputs missing for donor {} on {}".format(d, chrom))
            sites = pd.read_csv(sp, sep="\t", dtype={"site_id": str, "block": str})
            sites = sites[sites.site_id.isin(het[d]) & (sites.block_sites > 1)]
            block_gene = set()
            for s, b, bit in zip(sites.site_id, sites.block, sites.phase_bit):
                gs = site_genes.get(s, ())
                if not gs:
                    self.counts["phased_sites_without_site_level_records"] += 1
                    continue
                self.site_blocks[s].append((d, b, int(bit)))
                block_gene.update((b, g) for g in gs)
            blocks = set(sites.block)
            reads = pd.read_csv(rp, sep="\t", dtype=str, keep_default_na=False,
                                usecols=["molecule_id", "uid", "cb_rc", "block", "haplotype", "index_rows"])
            for mol, uid, cb, b, hap, ir in zip(reads.molecule_id, reads.uid, reads.cb_rc, reads.block,
                                                reads.haplotype, reads.index_rows):
                if hap == "-1" or b not in blocks or not ir:
                    self.counts["reads_ambiguous_or_single_site_block_or_unindexed"] += 1
                    continue
                hit = False
                for gene, ct, fin in (x.split("|") for x in ir.split(";")):
                    if (b, gene) in block_gene:
                        self.entries[(d, b, gene)].append((uid, uid + ":" + cb, ct, fin or "unassigned", int(hap), mol))
                        hit = True
                if not hit:
                    self.counts["reads_in_block_without_a_site_gene"] += 1

    def sites(self):
        return sorted(self.site_blocks)

    def site_size(self, s):
        return sum(len(self.entries.get((d, b, g), ())) for d, b, _ in self.site_blocks.get(s, ())
                   for g in self.site_genes.get(s, ()))

    def records(self, sites):
        recs = []
        for s in sites:
            for d, b, bit in self.site_blocks.get(s, ()):
                for g in self.site_genes.get(s, ()):
                    for uid, cell, ct, fin, h, mol in self.entries.get((d, b, g), ()):
                        recs.append((s, d, uid, self.unit[uid], self.cov[uid], cell, ct, g, fin, int(h == bit), mol))
        df = pd.DataFrame.from_records(recs, columns=HAPLOTYPE_COLUMNS)
        for c in HAPLOTYPE_COLUMNS:
            if c not in ("A", "molecule_id"):
                df[c] = df[c].astype("category")
        return df


def load_haplotype_records(phase_dir, chrom, lib, het, site_genes):
    """Haplotype-extended records of every phased site at once (HaplotypeIndex.records over all sites)."""
    idx = HaplotypeIndex(phase_dir, chrom, lib, het, site_genes)
    df = idx.records(idx.sites())
    counts = Counter(idx.counts)
    counts["haplotype_records"] = len(df)
    return df, counts


def _site_batches(sites, weight, budget):
    """Consecutive whole sites with at most `budget` records per batch (a larger site is a batch alone)."""
    batches, cur, w = [], [], 0
    for s in sites:
        x = int(weight[s])
        if cur and w + x > budget:
            batches.append(cur); cur, w = [], 0
        cur.append(s); w += x
    if cur:
        batches.append(cur)
    return batches


def write(df, path):
    df.to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
    os.replace(path + ".tmp", path)
    return len(df)


def _write_ase(dg_het, rec, out, log, empty_window=False):
    """Write the two ASE tables and the per-donor REF-fraction check. The site-donor table needs only the
    genotype counts, so a window whose records are empty (empty_window) still writes it when it has rows. The
    state table of such a window has no rows by construction and is not written, so a window without any
    heterozygous read writes no table, as before."""
    ase_site, ase_state = ase_tables(dg_het, rec)
    ase_site["BH_q_chrom"] = bh(ase_site.binom_p.values)
    ase_state["BH_q_chrom"] = bh(ase_state.binom_p.values)
    if empty_window:
        if len(ase_state):
            raise AssertionError("ASE state rows from empty records: {}".format(len(ase_state)))
        log["ase_site_donor"] = write(ase_site, os.path.join(out, "ase_site_donor.tsv.gz")) if len(ase_site) else 0
        log["ase_site_donor_state"] = 0
    else:
        log["ase_site_donor"] = write(ase_site, os.path.join(out, "ase_site_donor.tsv.gz"))
        log["ase_site_donor_state"] = write(ase_state, os.path.join(out, "ase_site_donor_state.tsv.gz"))
    # reference bias check: median REF fraction over heterozygous sites per donor (expected 0.5)
    rb = ase_site.groupby("donor").REF_fraction.agg(["median", "mean", "size"]).reset_index()
    log["ref_fraction_by_donor"] = rb.round(4).to_dict(orient="records")


TIER_ORDER = ("high", "medium", "low", "none_pass", "named")


def select_het(dg, tiers=None, scope="donor", region=None, keep=None):
    """Heterozygous (site, donor) rows under test. Genotype 0/1 always; then the requested tiers, region and
    sites. Selection only: every tier is tested in its own run, none is removed.
    scope "donor": a row enters when its own donor-panel tier is requested (a site can enter several tier
    runs, each with a subset of its donors). scope "site": the site carries the highest-support tier among
    its heterozygous donors (high > medium > low > none_pass > named), and every heterozygous donor of the
    site enters the run of that tier."""
    het = dg.genotype == "0/1"
    unknown = set(dg.tier[het].dropna().unique()) - set(TIER_ORDER)
    if unknown or dg.tier[het].isna().any():
        raise SystemExit("heterozygous rows with a tier outside {}: {} (and {} missing)".format(
            TIER_ORDER, sorted(unknown), int(dg.tier[het].isna().sum())))
    rank = {t: i for i, t in enumerate(TIER_ORDER)}
    h = dg[het]
    best = h.tier.map(rank).groupby(h.site_id).min()
    site_tier = dg.site_id.map(best).map(dict(enumerate(TIER_ORDER)))
    sel = het.copy()
    if tiers:
        sel &= (dg.tier if scope == "donor" else site_tier).isin(tiers)
    if region:
        sel &= dg.pos.between(region[0], region[1])
    if keep:
        sel &= dg.site_id.isin(keep)
    out = dg[sel].copy()
    out["site_tier"] = site_tier[sel].values
    return out


def _rss_gb():
    import resource
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(r / (1 << 30 if sys.platform == "darwin" else 1 << 20), 2)


def _stage(name, t0):
    print("[allelic_tests] stage {} at {:.0f}s, max RSS {} GB".format(name, time.time() - t0, _rss_gb()), flush=True)


def build_arg_parser():
    ap = argparse.ArgumentParser(prog="python -m altanalyze3.components.snp.allelic_tests",
                                 description="Within-donor allelic expression, isoform and junction tests.")
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--reads", required=True, help="read_sites output folder (<uid>/<chrom>.*.tsv.gz)")
    ap.add_argument("--donor_map", required=True)
    ap.add_argument("--isv_metadata", required=True)
    ap.add_argument("--error_rate", type=float, default=0.01, help="genotype likelihood error (PILRA: 0.01)")
    ap.add_argument("--sites", default=None, help="restrict to these site ids (comma list), for checks")
    ap.add_argument("--tiers", default=None,
                    help="comma list of panel tiers to test (high, medium, low, none_pass, named); default all")
    ap.add_argument("--tier_scope", choices=("donor", "site"), default="donor",
                    help="donor: a (site, donor) row enters by its own donor-panel tier; site: a site enters by the "
                         "highest-support tier among its heterozygous donors, with all of them (see select_het)")
    ap.add_argument("--region", default=None, help="START-END (1-based) on --chrom; output folder <chrom>_START_END")
    ap.add_argument("--genotypes", default=None,
                    help="reuse a donor_site_genotypes.tsv.gz written by --genotypes_only instead of recomputing")
    ap.add_argument("--no_junctions", action="store_true")
    ap.add_argument("--genotypes_only", action="store_true",
                    help="write donor_site_genotypes.tsv.gz and stop (input of phase_haplotypes)")
    ap.add_argument("--phase_dir", default=None,
                    help="phase_haplotypes output: adds the haplotype-extended isoform tests (*_haplotype files)")
    ap.add_argument("--batch_records", type=int, default=1_000_000,
                    help="records per batch of whole sites (site-level and haplotype); batches bound memory and "
                         "never change a result")
    ap.add_argument("--out", required=True)
    return ap


def main(argv=None):
    a = build_arg_parser().parse_args(argv)
    t0 = time.time()
    region = tuple(int(x) for x in a.region.split("-")) if a.region else None
    out = os.path.join(a.out, a.chrom + ("_{}_{}".format(*region) if region else ""))
    done = os.path.join(out, "logs", "allelic_tests.genotypes_only.parameters.json" if a.genotypes_only
                        else "allelic_tests.parameters.json")
    if os.path.exists(done):
        # a finished run owns this folder; a second run in it could leave a mix of old and new tables
        raise SystemExit("{} exists: write a new run to a new --out folder".format(done))
    os.makedirs(os.path.join(out, "logs"), exist_ok=True)
    lib = load_libraries(a.donor_map, a.isv_metadata)
    write(lib, os.path.join(out, "libraries_covariates.tsv.gz"))
    keep = set(a.sites.split(",")) if a.sites else None
    if a.genotypes:
        dg = pd.read_csv(a.genotypes, sep="\t", dtype={"site_id": str, "tier": str, "genotype": str, "donor": str})
        n_dg = len(dg)
    else:
        dg = donor_genotypes(a.reads, a.chrom, lib, a.error_rate)
        if keep:
            dg = dg[dg.site_id.isin(keep)]
        n_dg = write(dg, os.path.join(out, "donor_site_genotypes.tsv.gz"))
    dg_het = select_het(dg, a.tiers.split(",") if a.tiers else None, a.tier_scope, region, keep)
    het = defaultdict(set)
    for s, d in zip(dg_het.site_id, dg_het.donor):
        het[d].add(s)
    log = dict(module="altanalyze3.components.snp.allelic_tests", argv=sys.argv if argv is None else list(argv),
               chrom=a.chrom, region=a.region, tiers=a.tiers, tier_scope=a.tier_scope, genotypes_input=a.genotypes,
               error_rate=a.error_rate, donor_site_rows=n_dg, genotypes=dict(Counter(dg.genotype)),
               het_donor_sites_all_tiers=int((dg.genotype == "0/1").sum()),
               het_donor_sites_selected=int(len(dg_het)), het_sites_selected=int(dg_het.site_id.nunique()),
               het_selected_by_tier=dict(Counter(dg_het.tier)),
               het_selected_by_site_tier=dict(Counter(dg_het.site_tier)))
    print("[allelic_tests] {}: {:,} donor-site rows, genotypes {}".format(a.chrom, n_dg, log["genotypes"]), flush=True)
    if a.genotypes_only:
        log.update(seconds=round(time.time() - t0, 1), stage="genotypes_only",
                   module_sha256=_sha256(os.path.abspath(__file__)))
        with open(os.path.join(out, "logs", "allelic_tests.genotypes_only.parameters.json"), "w") as fh:
            json.dump(log, fh, indent=2, default=str)
        return 0
    rec, counts = load_records(a.reads, a.chrom, lib, het, region)
    log.update(records=len(rec), **counts)
    print("[allelic_tests] records {:,}; {}".format(len(rec), dict(counts)), flush=True)
    if rec.empty:
        # a window without index-joined heterozygote records (a centromere, a chromosome end, reads that join no
        # molecule-index row) has no isoform, junction or state tests. The site-donor ASE table counts every
        # primary read (ase_tables), so it is still written: v3c returned before it and lost those rows.
        # The log lets combine_tests tell this window from a failed one.
        _write_ase(dg_het, rec, out, log, empty_window=True)
        log.update(empty="no index-joined heterozygote records; ASE site-donor table only",
                   seconds=round(time.time() - t0, 1),
                   finished=datetime.datetime.now().isoformat(timespec="seconds"), max_rss_gb=_rss_gb(),
                   module_sha256=_sha256(os.path.abspath(__file__)), numpy=np.__version__, pandas=pd.__version__,
                   python=sys.version.split()[0])
        with open(os.path.join(out, "logs", "allelic_tests.parameters.json"), "w") as fh:
            json.dump(log, fh, indent=2, default=str)
        print("[allelic_tests] {}: no index-joined heterozygote records; {:,} ASE site-donor rows, no other "
              "test tables".format(out, log["ase_site_donor"]), flush=True)
        return 0
    # batches of whole sites in site order: every test lives inside one (site, gene)
    rec = rec.iloc[np.argsort(rec.site_id.cat.codes.values, kind="stable")].reset_index(drop=True)
    codes = rec.site_id.cat.codes.values
    cats = list(rec.site_id.cat.categories)
    sizes = np.bincount(codes, minlength=len(cats))
    present = [cats[i] for i in np.flatnonzero(sizes)]
    weight = {cats[i]: int(sizes[i]) for i in np.flatnonzero(sizes)}
    code_of = {s: i for i, s in enumerate(cats)}
    batches = _site_batches(present, weight, a.batch_records)
    log.update(batch_records=a.batch_records, site_batches=len(batches), records_biallelic_cells=0)
    iso_parts, j_parts = [], []
    for k, bs in enumerate(batches):
        lo, hi = np.searchsorted(codes, [code_of[bs[0]], code_of[bs[-1]] + 1])
        sub = rec.iloc[lo:hi]
        bi = biallelic_subset(sub)
        log["records_biallelic_cells"] += len(bi)
        _stage("site batch {}/{} ({} sites, {:,} records)".format(k + 1, len(batches), len(bs), len(sub)), t0)
        iso_parts.append(isoform_tables(sub, bi, log, ""))
        if not a.no_junctions:
            j_parts.append(junction_tables(sub, biallelic_mask(sub), log))
    finish_isoform(iso_parts, out, "", log)
    if not a.no_junctions:
        finish_junctions(j_parts, out, log)
    del iso_parts, j_parts

    if a.phase_dir:
        _stage("haplotype index", t0)
        site_genes = {s: set(g.astype(str)) for s, g in rec.groupby("site_id", observed=True).gene.unique().items()}
        hidx = HaplotypeIndex(a.phase_dir, a.chrom, lib, het, site_genes)
        log.update({"haplotype_" + k: v for k, v in hidx.counts.items()})
        hsize = {s: hidx.site_size(s) for s in hidx.sites()}
        hb = _site_batches([s for s in hidx.sites() if hsize[s]], hsize, a.batch_records)
        log["haplotype_site_batches"] = len(hb)
        h_parts, n_h, n_cov = [], 0, 0
        for k, bs in enumerate(hb):
            hrec = hidx.records(bs)
            _stage("haplotype batch {}/{} ({} sites, {:,} records)".format(k + 1, len(hb), len(bs), len(hrec)), t0)
            n_h += len(hrec)
            # covering reads: the (site, molecule) pairs that also appear in the site-level records
            rs = rec[rec.site_id.isin(bs)]
            cover = set(zip(rs.site_id.astype(str), rs.molecule_id.astype(str)))
            n_cov += sum((s, m) in cover for s, m in zip(hrec.site_id.astype(str), hrec.molecule_id.astype(str)))
            h_parts.append(isoform_tables(hrec, biallelic_subset(hrec), log, "_haplotype"))
        log["haplotype_haplotype_records"] = n_h
        if n_h:
            log["haplotype_records_covering_site"] = int(n_cov)
            log["haplotype_records_not_covering_site"] = int(n_h - n_cov)
            finish_isoform(h_parts, out, "_haplotype", log)
        del h_parts, hidx
    _stage("ase", t0)
    _write_ase(dg_het, rec, out, log)
    log.update(seconds=round(time.time() - t0, 1), finished=datetime.datetime.now().isoformat(timespec="seconds"),
               max_rss_gb=_rss_gb(), module_sha256=_sha256(os.path.abspath(__file__)), numpy=np.__version__,
               pandas=pd.__version__, python=sys.version.split()[0])
    with open(os.path.join(out, "logs", "allelic_tests.parameters.json"), "w") as fh:
        json.dump(log, fh, indent=2, default=str)
    print("[allelic_tests] {} done in {:.0f}s: {}".format(a.chrom, time.time() - t0,
                                                          {k: v for k, v in log.items() if k.endswith("tests")}), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
