#!/usr/bin/env python3
"""Cell-level allele-specific expression (ASE) on one chromosome of KINNEX single-cell long reads.

allelic_tests tests ASE per (site, donor) with a binomial test over reads. The reads of one cell are not
independent draws: a cell transcribes a gene in bursts, often from one allele, so its molecules tend to share an
allele. A read-level test then counts one cell many times. This module keeps the cell as the unit of the test.

Reads: primary alignments (not secondary, not supplementary) with a REF or ALT call at a heterozygous site of
their donor, every such read, with or without a molecule-index row. The sum of reads per (site, donor) must equal
primary_REF + primary_ALT of the genotype table, because read_sites counts the same alignments; the run stops
otherwise. A cell is a library plus a cell barcode, so the __sourceNNN parts of one library merge into one cell.
The cell state of a cell is the cell type of its molecule-index rows. A cell without an index row, or with rows
of two states, enters the donor table and not the state table (counted in the log).

Tests per heterozygous (site, donor) and per (site, donor, cell state), over the cells c with REF reads r_c of
n_c reads and d_c = 2 r_c - n_c (REF minus ALT reads):
  binom_p  two-sided binomial test of sum(r_c) of sum(n_c) against 0.5 (the read-level test of allelic_tests)
  sign_p   cell-majority sign test: cells with d_c > 0 against cells with d_c < 0, binomial 0.5, ties left out
  flip_p   exact cell sign-flip randomization test of U = sum(d_c): P(|T| >= |U|), T = sum(e_c |d_c|), e_c = +1
           or -1 with probability 1/2 each. Under no ASE a cell is as likely to carry the REF-heavy as the
           ALT-heavy version of its reads, bursts included. When every cell has at most one informative read
           (|d_c| <= 1), flip_p equals sign_p, and with one read per cell both equal binom_p. When the reads of
           cells with |d_c| >= 2 sum above FLIP_EXACT_MAX, the exact sum costs too much and flip_p uses the
           normal approximation z = U / sqrt(sum(d_c^2)) (column flip_method).
A group without an informative cell (every d_c = 0) has no sign_p and no flip_p.

Checks written beside the tests, with seeded stable hashes so that a site gives the same values in any window:
  A_*, B_*  split halves: each cell goes to half A or B; the counts and the three tests per half. A true ASE
            replicates in direction across two disjoint sets of cells; noise from cell bursts does not.
  null_*    synthetic null: the REF and ALT counts of each (site, cell) swap with probability 1/2. Within-cell
            clustering stays and ASE goes, so the three tests on these data show each test's calibration under
            the clustering of this data set.

The module writes p-values and no multiple-testing correction: tiers are tested and corrected separately
downstream, as for the allelic_tests tables.

Run: python -m altanalyze3.components.snp.ase_cells --chrom chr7 --reads READS --donor_map donor_map.tsv \\
        --isv_metadata metadata.tsv --genotypes STATS/chr7/donor_site_genotypes.tsv.gz --out OUT [--region S-E]
Writes OUT/<chrom>[_S_E]/ase_cells_site_donor.tsv.gz, ase_cells_site_donor_state.tsv.gz and
logs/ase_cells.parameters.json. Every test lives inside one site, so the tables are built over batches of whole
sites (--batch_rows); the batch size bounds memory and never changes a result.
"""
import argparse
import datetime
import gzip
import json
import os
import sys
import time
from array import array
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy import stats

try:
    from altanalyze3.components.snp.allelic_tests import (_sha256, _rss_gb, load_libraries, select_het, write,
                                                         donor_genotypes)
    from altanalyze3.components.snp.ase_betabinom import betabinom_two_sided
except ImportError:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from allelic_tests import _sha256, _rss_gb, load_libraries, select_het, write, donor_genotypes
    from ase_betabinom import betabinom_two_sided

FLIP_EXACT_MAX = 20000  # reads of cells with |d| >= 2 in one group; above it flip_p uses the normal approximation
NO_STATE = -1
CONFLICT_STATE = -2


# ---------------------------------------------------------------------------------------------------------
# tests
# ---------------------------------------------------------------------------------------------------------
def binom_two_sided(k, n):
    """Two-sided binomial p of k of n against 0.5 (scipy binomtest rule); NaN where n = 0."""
    k = np.asarray(k, dtype=np.int64)
    n = np.asarray(n, dtype=np.int64)
    p = np.full(len(k), np.nan)
    ok = n > 0
    if ok.any():
        p[ok] = betabinom_two_sided(k[ok], n[ok], 0.5, 0.0)
    return p


def flip_p_exact(absd, u):
    """Exact P(|T| >= u) for T = sum(e_c a_c), a_c = absd (all >= 1), e_c = +-1 with probability 1/2.
    Cells with a_c = 1 enter through the binomial distribution of their count; the rest by convolution."""
    absd = np.asarray(absd, dtype=np.int64)
    u = int(abs(u))
    if u == 0:
        return 1.0
    m1 = int((absd == 1).sum())
    big = absd[absd >= 2]
    vals, cnt = np.unique(big, return_counts=True)
    pmf = np.array([1.0])
    for a, m in zip(vals.tolist(), cnt.tolist()):
        spread = np.zeros(a * m + 1)
        spread[::a] = stats.binom.pmf(np.arange(m + 1), m, 0.5)
        pmf = np.convolve(pmf, spread)
    s2 = len(pmf) - 1
    t = 2 * np.arange(s2 + 1, dtype=np.int64) - s2  # values of the multi-read part
    if m1 == 0:
        return float(min(1.0, pmf[np.abs(t) >= u].sum()))
    # X = 2B - m1 with B ~ Binomial(m1, 1/2): P(X + t >= u) + P(X + t <= -u), disjoint because u > 0
    hi = -((t - u - m1) // 2)  # ceil((u - t + m1) / 2)
    lo = (m1 - u - t) // 2  # floor((-u - t + m1) / 2)
    tail = stats.binom.sf(hi - 1, m1, 0.5) + stats.binom.cdf(lo, m1, 0.5)
    return float(min(1.0, np.dot(pmf, tail)))


def group_tests(g, r, n):
    """Per-group cell counts and tests. g: group id per cell row; r: REF reads; n: reads (n >= 1).
    Returns a DataFrame indexed by group id."""
    g = np.asarray(g, dtype=np.int64)
    order = np.argsort(g, kind="stable")
    g, r, n = g[order], np.asarray(r, np.int64)[order], np.asarray(n, np.int64)[order]
    if np.any(n < 1) or np.any(r < 0) or np.any(r > n):
        raise ValueError("need 0 <= r <= n and n >= 1 for every cell row")
    starts = np.flatnonzero(np.r_[True, g[1:] != g[:-1]])
    add = lambda x: np.add.reduceat(np.asarray(x, dtype=np.int64), starts)  # noqa: E731
    d = 2 * r - n
    absd = np.abs(d)
    out = pd.DataFrame(index=pd.Index(g[starts], name="group"))
    out["n_reads"] = add(n)
    out["REF"] = add(r)
    out["n_cells"] = np.diff(np.r_[starts, len(g)])
    out["cells_multi_read"] = add(n >= 2)
    out["max_reads_cell"] = np.maximum.reduceat(n, starts)
    pos, neg = add(d > 0), add(d < 0)
    out["cells_REF_major"] = pos
    out["cells_ALT_major"] = neg
    out["cells_tie"] = out.n_cells.values - pos - neg
    U = add(d)
    out["U"] = U
    out["sum_d2"] = add(d * d)
    smulti = add(np.where(absd >= 2, absd, 0))
    out["S_multi"] = smulti
    out["binom_p"] = binom_two_sided(out.REF.values, out.n_reads.values)
    out["sign_p"] = binom_two_sided(pos, pos + neg)
    flip = out.sign_p.values.copy()  # exact when no cell has |d| >= 2 (then U = pos - neg)
    method = np.where(pos + neg > 0, "exact", "none").astype(object)
    ends = np.r_[starts[1:], len(g)]
    for i in np.flatnonzero(smulti > 0):
        if smulti[i] <= FLIP_EXACT_MAX:
            a = absd[starts[i]:ends[i]]
            flip[i] = flip_p_exact(a[a > 0], U[i])
        else:
            flip[i] = float(2 * stats.norm.sf(abs(U[i]) / np.sqrt(out.sum_d2.values[i])))
            method[i] = "normal"
    out["flip_p"] = flip
    out["flip_method"] = method
    return out


# ---------------------------------------------------------------------------------------------------------
# stable seeded hashes: a (site, cell) gets the same half and the same null flip in any window or run
# ---------------------------------------------------------------------------------------------------------
_M1, _M2 = np.uint64(0xBF58476D1CE4E5B9), np.uint64(0x94D049BB133111EB)


def _mix(x):
    x = np.asarray(x, dtype=np.uint64)
    with np.errstate(over="ignore"):
        x = (x ^ (x >> np.uint64(30))) * _M1
        x = (x ^ (x >> np.uint64(27))) * _M2
    return x ^ (x >> np.uint64(31))


def hash_strings(strings, seed):
    key = "{:016d}".format(int(seed))[-16:]
    return pd.util.hash_array(np.asarray(list(strings), dtype=object), hash_key=key, categorize=False)


def half_of_cell(cell_hash):
    """0 = half A, 1 = half B."""
    return (_mix(cell_hash ^ np.uint64(0x5EED0001)) & np.uint64(1)).astype(np.int8)


def flip_of_site_cell(site_hash, cell_hash):
    with np.errstate(over="ignore"):
        x = site_hash * np.uint64(0x9E3779B97F4A7C15) + cell_hash
    return (_mix(x ^ np.uint64(0x5EED0002)) & np.uint64(1)).astype(bool)


# ---------------------------------------------------------------------------------------------------------
# reads -> (site, cell) counts
# ---------------------------------------------------------------------------------------------------------
def cell_counts(reads_dir, chrom, lib, het, region=None):
    """REF and read counts per (site, cell) over primary alignments at the heterozygous sites of each donor.
    lib needs uid, donor and library. Returns (counts DataFrame with site_id, donor, library, cell, cell_state,
    REF, n; Counter of read-level counts). Reads of the __source parts of one library merge by cell barcode."""
    if lib.groupby("library").donor.nunique().gt(1).any():
        raise SystemExit("a library maps to two donors")
    site_code, cell_code = {}, {}
    cell_states = defaultdict(set)
    parts = []
    counts = Counter()
    for r in lib.itertuples():
        het_sites = het.get(r.donor)
        if not het_sites:
            continue
        p = os.path.join(reads_dir, r.uid, "{}.reads.tsv.gz".format(chrom))
        sc, cc, ar = array("q"), array("q"), array("b")
        with gzip.open(p, "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ix = {k: head.index(k) for k in ("secondary", "supplementary", "calls", "cb_rc", "read_name",
                                             "index_rows", "ref_start", "ref_end")}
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
                cb = row[ix["cb_rc"]]
                cell = r.library + ":" + cb
                ir = row[ix["index_rows"]]
                if ir and cb:
                    for x in ir.split(";"):
                        ct = x.split("|")[1]
                        if ct:
                            cell_states[cell].add(ct)
                calls = []
                for c in row[ix["calls"]].split(";"):
                    sid, cls = c.rsplit("=", 1)
                    if cls in ("REF", "ALT"):
                        full = chrom + ":" + sid
                        if full in het_sites:
                            calls.append((full, cls == "REF"))
                if not calls:
                    continue
                if not cb:
                    raise SystemExit("{}: heterozygote read {} without a cell barcode".format(r.uid, row[ix["read_name"]]))
                counts["het_site_calls"] += len(calls)
                counts["het_site_calls_without_index_row"] += 0 if ir else len(calls)
                ci = cell_code.setdefault(cell, len(cell_code))
                for full, is_ref in calls:
                    sc.append(site_code.setdefault(full, len(site_code)))
                    cc.append(ci)
                    ar.append(1 if is_ref else 0)
        if len(sc):
            s = np.frombuffer(sc, dtype=np.int64)
            c = np.frombuffer(cc, dtype=np.int64)
            a = np.frombuffer(ar, dtype=np.int8).astype(np.int64)
            key = (s << 32) | c
            uk, inv = np.unique(key, return_inverse=True)
            parts.append((uk, np.bincount(inv, weights=a).astype(np.int64), np.bincount(inv).astype(np.int64)))
    sites = np.array(list(site_code), dtype=object)
    cells = np.array(list(cell_code), dtype=object)
    if not parts:
        return pd.DataFrame(columns=["site_id", "donor", "library", "cell", "cell_state", "REF", "n"]), counts
    # the parts of one library share cells: sum again over all parts
    uk = np.concatenate([p[0] for p in parts])
    k_ref = np.concatenate([p[1] for p in parts])
    k_n = np.concatenate([p[2] for p in parts])
    del parts
    key, inv = np.unique(uk, return_inverse=True)
    ref = np.bincount(inv, weights=k_ref).astype(np.int32)
    n = np.bincount(inv, weights=k_n).astype(np.int32)
    del uk, k_ref, k_n, inv
    s_idx = (key >> 32).astype(np.int64)
    c_idx = (key & 0xFFFFFFFF).astype(np.int64)
    # cell state of each cell
    state_names = sorted({ct for v in cell_states.values() for ct in v})
    scode = {s: i for i, s in enumerate(state_names)}
    cstate = np.full(len(cells), NO_STATE, dtype=np.int64)
    for i, cell in enumerate(cells):
        st = cell_states.get(cell)
        if st:
            cstate[i] = scode[next(iter(st))] if len(st) == 1 else CONFLICT_STATE
    counts["cells"] = int(len(cells))
    counts["cells_without_state"] = int((cstate == NO_STATE).sum())
    counts["cells_with_two_or_more_states"] = int((cstate == CONFLICT_STATE).sum())
    libs = sorted(lib.library.unique())
    lcode = {x: i for i, x in enumerate(libs)}
    lib_of_cell = np.array([lcode[c.rsplit(":", 1)[0]] for c in cells], dtype=np.int64)
    donor_of_lib = lib.drop_duplicates("library").set_index("library").donor.reindex(libs)
    donors = sorted(donor_of_lib.unique())
    dcode = np.array([donors.index(d) for d in donor_of_lib.values], dtype=np.int64)
    cs = cstate[c_idx]
    df = pd.DataFrame(dict(
        site_id=pd.Categorical.from_codes(s_idx, categories=pd.Index(sites)),
        donor=pd.Categorical.from_codes(dcode[lib_of_cell[c_idx]], categories=pd.Index(donors)),
        library=pd.Categorical.from_codes(lib_of_cell[c_idx], categories=pd.Index(libs)),
        cell=pd.Categorical.from_codes(c_idx, categories=pd.Index(cells)),
        cell_state=pd.Categorical.from_codes(np.where(cs >= 0, cs, len(state_names)),
                                             categories=pd.Index(state_names + [""])),
        state_code=cs.astype(np.int32), REF=ref, n=n))
    return df, counts


# ---------------------------------------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------------------------------------
HALF_COLS = ["n_reads", "REF", "n_cells", "cells_REF_major", "cells_ALT_major", "U", "binom_p", "sign_p", "flip_p"]


def ase_cell_table(cc, keys, site_hash, cell_hash):
    """Tests per group of `keys` over the (site, cell) rows of cc, plus split halves and the synthetic null.
    site_hash and cell_hash: hash_strings of the site_id and cell categories (indexed by category code)."""
    gid, uniq = _factorize(cc, keys)
    r, n = cc.REF.values.astype(np.int64), cc.n.values.astype(np.int64)
    full = group_tests(gid, r, n)
    hs = site_hash[cc.site_id.cat.codes.values]
    hc = cell_hash[cc.cell.cat.codes.values]
    half = half_of_cell(hc)
    parts = [full]
    for name, mask in (("A_", half == 0), ("B_", half == 1)):
        h = group_tests(gid[mask], r[mask], n[mask])[HALF_COLS].reindex(full.index)
        cnt = [c for c in HALF_COLS if not c.endswith("_p")]
        h[cnt] = h[cnt].fillna(0).astype(np.int64)
        parts.append(h.add_prefix(name))
    flip = flip_of_site_cell(hs, hc)
    r_null = np.where(flip, n - r, r)
    nul = group_tests(gid, r_null, n)[["REF", "cells_REF_major", "cells_ALT_major", "U", "binom_p", "sign_p",
                                       "flip_p"]]
    parts.append(nul.add_prefix("null_"))
    t = pd.concat(parts, axis=1)
    t.index = pd.MultiIndex.from_frame(uniq.iloc[t.index.values].reset_index(drop=True))
    t = t.reset_index()
    t.insert(len(keys) + 2, "REF_fraction", t.REF / t.n_reads)
    return t


def site_row_batches(codes, batch_rows):
    """(start, end) row ranges of whole sites, each at most batch_rows rows unless one site is larger.
    codes: site category code per row, non-decreasing."""
    codes = np.asarray(codes)
    if len(codes) and np.any(np.diff(codes) < 0):
        raise SystemExit("(site, cell) rows are not in site order")
    starts = np.flatnonzero(np.r_[True, codes[1:] != codes[:-1]]) if len(codes) else np.array([], int)
    out, lo = [], 0
    for st in starts[1:]:
        if st - lo >= batch_rows:
            out.append((lo, int(st)))
            lo = int(st)
    if len(codes):
        out.append((lo, len(codes)))
    return out


def _with_tiers(t, tiers, pos):
    t = t.join(tiers, on=["site_id", "donor"])
    t.insert(pos, "tier", t.pop("tier"))
    t.insert(pos + 1, "site_tier", t.pop("site_tier"))
    return t


def _factorize(cc, keys):
    codes = np.zeros(len(cc), dtype=np.int64)
    for k in keys:
        c = cc[k].cat.codes.values.astype(np.int64)
        codes = codes * (int(c.max()) + 2 if len(c) else 1) + c + 1
    gid, uk = pd.factorize(codes, sort=True)
    first = pd.Series(np.arange(len(cc))).groupby(gid).first().values
    uniq = cc[keys].iloc[first].reset_index(drop=True)
    for k in keys:
        uniq[k] = uniq[k].astype(str)
    return gid.astype(np.int64), uniq


def build_arg_parser():
    ap = argparse.ArgumentParser(prog="python -m altanalyze3.components.snp.ase_cells",
                                 description="Cell-level allele-specific expression tests.")
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--reads", required=True, help="read_sites output folder (<uid>/<chrom>.*.tsv.gz)")
    ap.add_argument("--donor_map", required=True, help="uid, donor and library columns")
    ap.add_argument("--isv_metadata", required=True)
    ap.add_argument("--genotypes", default=None, help="donor_site_genotypes.tsv.gz of allelic_tests --genotypes_only")
    ap.add_argument("--error_rate", type=float, default=0.01, help="genotype likelihood error without --genotypes")
    ap.add_argument("--region", default=None, help="START-END (1-based) on --chrom; output folder <chrom>_START_END")
    ap.add_argument("--seed", type=int, default=20261202, help="seed of the split halves and the synthetic null")
    ap.add_argument("--batch_rows", type=int, default=20_000_000,
                    help="(site, cell) rows per batch of whole sites; bounds memory and never changes a result")
    ap.add_argument("--out", required=True)
    return ap


def main(argv=None):
    a = build_arg_parser().parse_args(argv)
    t0 = time.time()
    region = tuple(int(x) for x in a.region.split("-")) if a.region else None
    out = os.path.join(a.out, a.chrom + ("_{}_{}".format(*region) if region else ""))
    done = os.path.join(out, "logs", "ase_cells.parameters.json")
    if os.path.exists(done):
        raise SystemExit("{} exists: write a new run to a new --out folder".format(done))
    os.makedirs(os.path.join(out, "logs"), exist_ok=True)
    lib = load_libraries(a.donor_map, a.isv_metadata)
    dm = pd.read_csv(a.donor_map, sep="\t", dtype=str)
    if "library" not in dm.columns:
        raise SystemExit("{} has no library column: cells of the parts of one library cannot be merged".format(
            a.donor_map))
    lib = lib.merge(dm[["uid", "library"]], on="uid", how="left", validate="1:1")
    if lib.library.isna().any():
        raise SystemExit("libraries without a library name: {}".format(lib.uid[lib.library.isna()].tolist()))
    if a.genotypes:
        dg = pd.read_csv(a.genotypes, sep="\t", dtype={"site_id": str, "tier": str, "genotype": str, "donor": str})
    else:
        dg = donor_genotypes(a.reads, a.chrom, lib, a.error_rate)
    dg_het = select_het(dg, None, "donor", region)
    het = defaultdict(set)
    for s, d in zip(dg_het.site_id, dg_het.donor):
        het[d].add(s)
    log = dict(module="altanalyze3.components.snp.ase_cells", argv=sys.argv if argv is None else list(argv),
               chrom=a.chrom, region=a.region, genotypes_input=a.genotypes, seed=a.seed,
               flip_exact_max=FLIP_EXACT_MAX, het_donor_sites=int(len(dg_het)),
               het_by_tier=dict(Counter(dg_het.tier)), het_by_site_tier=dict(Counter(dg_het.site_tier)))
    cc, counts = cell_counts(a.reads, a.chrom, lib, het, region)
    log.update(cell_site_rows=int(len(cc)), **counts)
    print("[ase_cells] {}: {:,} (site, cell) rows; {}".format(a.chrom, len(cc), dict(counts)), flush=True)

    # conservation: reads per (site, donor) equal the primary REF and ALT counts of read_sites
    got = cc.groupby(["site_id", "donor"], observed=True)[["REF", "n"]].sum().reset_index()
    got = got.astype({"site_id": str, "donor": str}).set_index(["site_id", "donor"])
    want = dg_het.set_index(["site_id", "donor"])[["primary_REF", "primary_ALT"]]
    want = want[(want.primary_REF + want.primary_ALT) > 0]
    j = want.join(got, how="outer")
    bad = j[(j.REF.fillna(-1) != j.primary_REF.fillna(-1)) |
            (j.n.fillna(-1) != (j.primary_REF + j.primary_ALT).fillna(-1))]
    log.update(conservation_rows=int(len(j)), conservation_mismatches=int(len(bad)))
    if len(bad):
        write(bad.reset_index(), os.path.join(out, "logs", "conservation_mismatches.tsv.gz"))
        raise SystemExit("{:,} of {:,} (site, donor) rows differ from primary_REF/primary_ALT of the genotype table; "
                         "see logs/conservation_mismatches.tsv.gz".format(len(bad), len(j)))
    if cc.empty:
        log.update(empty="no heterozygote reads", seconds=round(time.time() - t0, 1),
                   finished=datetime.datetime.now().isoformat(timespec="seconds"),
                   module_sha256=_sha256(os.path.abspath(__file__)))
        with open(done, "w") as fh:
            json.dump(log, fh, indent=2, default=str)
        return 0

    del got, want, j, bad
    tiers = dg_het.set_index(["site_id", "donor"])[["tier", "site_tier"]]
    site_hash = hash_strings(cc.site_id.cat.categories, a.seed)
    cell_hash = hash_strings(cc.cell.cat.categories, a.seed)
    sc = cc.state_code.values
    log["state_rows_reads"] = int(cc.n.values[sc >= 0].sum(dtype=np.int64))
    log["state_excluded_reads_no_state"] = int(cc.n.values[sc == NO_STATE].sum(dtype=np.int64))
    log["state_excluded_reads_two_states"] = int(cc.n.values[sc == CONFLICT_STATE].sum(dtype=np.int64))
    batches = site_row_batches(cc.site_id.cat.codes.values, a.batch_rows)
    log.update(batch_rows=a.batch_rows, site_batches=len(batches))
    names = ("ase_cells_site_donor", "ase_cells_site_donor_state")
    paths = {k: os.path.join(out, k + ".tsv.gz") for k in names}
    rows = {k: 0 for k in names}
    methods = {k: Counter() for k in names}
    with gzip.open(paths[names[0]] + ".tmp", "wt") as f_site, gzip.open(paths[names[1]] + ".tmp", "wt") as f_state:
        for b, (lo, hi) in enumerate(batches):
            sub = cc.iloc[lo:hi]
            for name, fh, keys, pos, part in (
                    (names[0], f_site, ["site_id", "donor"], 2, sub),
                    (names[1], f_state, ["site_id", "donor", "cell_state"], 3, sub[sub.state_code.values >= 0])):
                if not len(part):
                    continue
                t = _with_tiers(ase_cell_table(part, keys, site_hash, cell_hash), tiers, pos)
                t.to_csv(fh, sep="\t", index=False, header=rows[name] == 0)
                rows[name] += len(t)
                methods[name].update(t.flip_method)
            print("[ase_cells] batch {}/{} ({:,} rows) at {:.0f}s, max RSS {} GB".format(
                b + 1, len(batches), hi - lo, time.time() - t0, _rss_gb()), flush=True)
    for k in names:
        os.replace(paths[k] + ".tmp", paths[k])
        log[k] = rows[k]
        log["flip_method_" + k.replace("ase_cells_", "")] = dict(methods[k])
    log.update(seconds=round(time.time() - t0, 1), finished=datetime.datetime.now().isoformat(timespec="seconds"),
               max_rss_gb=_rss_gb(), module_sha256=_sha256(os.path.abspath(__file__)), numpy=np.__version__,
               pandas=pd.__version__, python=sys.version.split()[0])
    with open(done, "w") as fh:
        json.dump(log, fh, indent=2, default=str)
    print("[ase_cells] {} done in {:.0f}s".format(out, time.time() - t0), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
