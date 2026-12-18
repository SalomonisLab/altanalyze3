#!/usr/bin/env python3
"""Combine allelic_tests outputs written per chromosome or per region chunk, and recompute Benjamini-Hochberg
over the combined family.

allelic_tests computes BH inside one run (one chromosome or one region). A family spans every chunk, so
this step concatenates the chunk tables, refuses duplicated tests (overlapping regions), and adds
``BH_q_combined``: within ``strata`` for the four-family tables, over the whole table otherwise.
It refuses a chunk folder without the finished-run log of allelic_tests, and with --chunks_dir/--chroms
a chunk set that differs from the expected windows.

Run: python -m altanalyze3.components.snp.combine_tests --stats STATS_DIR --out STATS_DIR/combined \\
        [--chunks_dir CHUNKS --chroms chr7]
Outputs: <out>/<table>.tsv.gz for every table found, <out>/logs/combine_tests.parameters.json

Genome-wide family (--combined): BH over several combined folders, streamed in two passes (genome_bh).
Run: python -m altanalyze3.components.snp.combine_tests --combined DIR [DIR ...] --out OUT
Outputs: <out>/<table>.tsv.gz (chunk, key columns, p, BH_q_combined, BH_q_genome), <out>/logs/genome_bh.parameters.json
"""
import argparse
import datetime
import glob
import gzip
import hashlib
import json
import os
import sys
from collections import Counter

import numpy as np
import pandas as pd

try:
    from altanalyze3.components.snp.allelic_tests import bh
except ImportError:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from allelic_tests import bh

# table -> (p-value column, key columns that identify one test, grouping column for BH or None)
TABLES = {
    "isoform_tests": ("CMH_p", ["site_id", "gene", "final", "strata"], "strata"),
    "isoform_state_tests": ("CMH_p", ["site_id", "gene", "final", "cell_state"], None),
    "isoform_covariate_tests": ("CMH_p", ["site_id", "gene", "final", "covariate"], None),
    "isoform_state_heterogeneity": ("Q_p", ["key"], None),
    "isoform_covariate_heterogeneity": ("Q_p", ["key"], None),
    "junction_tests": ("CMH_p", ["site_id", "gene", "junction", "strata"], "strata"),
    "junction_state_tests": ("CMH_p", ["site_id", "gene", "junction", "cell_state"], None),
    "junction_covariate_tests": ("CMH_p", ["site_id", "gene", "junction", "covariate"], None),
    "ase_site_donor": ("binom_p", ["site_id", "donor"], None),
    "ase_site_donor_state": ("binom_p", ["site_id", "donor", "cell_state"], None),
}
for _t in list(TABLES):
    if not _t.startswith(("ase", "junction")):
        TABLES[_t + "_haplotype"] = TABLES[_t]


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


DONE = os.path.join("logs", "allelic_tests.parameters.json")


def expected_chunks(chunks_dir, chroms):
    """Chunk folder names allelic_tests writes for the windows in <chunks_dir>/<chrom>.txt (START-END lines)."""
    names = []
    for c in chroms:
        with open(os.path.join(chunks_dir, c + ".txt")) as fh:
            names += ["{}_{}_{}".format(c, *ln.strip().split("-")) for ln in fh if ln.strip()]
    return names


def combine(stats_dir, out_dir, expect=None):
    """Every chunk folder must hold the finished-run log of allelic_tests; with `expect` (chunk folder names)
    the folders must be exactly that set. A failed or missing window stops the run: a family combined
    without it would be incomplete. With `expect`, only the folders of the expected chromosomes count: one
    stats folder holds every chromosome's windows in a genome run, and the others may still be running."""
    chunks = sorted(d for d in glob.glob(os.path.join(stats_dir, "chr*")) if os.path.isdir(d))
    if expect is not None:
        want = {e.rsplit("_", 2)[0] for e in expect}
        chunks = [c for c in chunks if os.path.basename(c).rsplit("_", 2)[0] in want]
    names = [os.path.basename(c) for c in chunks]
    unfinished = [n for n, c in zip(names, chunks) if not os.path.exists(os.path.join(c, DONE))]
    if unfinished:
        raise SystemExit("{} chunk folders without {} (failed or running): {}".format(len(unfinished), DONE, unfinished))
    if expect is not None:
        missing, extra = sorted(set(expect) - set(names)), sorted(set(names) - set(expect))
        if missing or extra:
            raise SystemExit("chunk set differs from the expected windows: missing {}, unexpected {}".format(missing, extra))
    os.makedirs(os.path.join(out_dir, "logs"), exist_ok=True)
    shas = {}
    for n, c in zip(names, chunks):
        with open(os.path.join(c, DONE)) as fh:
            shas[n] = json.load(fh).get("module_sha256")
    log = dict(module="altanalyze3.components.snp.combine_tests", stats=stats_dir, chunks=names,
               expected_chunks=None if expect is None else len(expect),
               allelic_tests_sha256_by_chunk=shas,
               allelic_tests_sha256_counts={str(k): v for k, v in Counter(shas.values()).items()}, tables={})
    for table, (pcol, key, group) in TABLES.items():
        parts = []
        for c in chunks:
            p = os.path.join(c, table + ".tsv.gz")
            if os.path.exists(p):
                df = pd.read_csv(p, sep="\t", dtype={"site_id": str})
                df.insert(0, "chunk", os.path.basename(c))
                parts.append(df)
        if not parts:
            continue
        df = pd.concat(parts, ignore_index=True)
        dup = df.duplicated(key, keep=False)
        if dup.any():
            raise SystemExit("{}: {} rows test the same {} in more than one chunk (overlapping regions?)".format(
                table, int(dup.sum()), key))
        df["BH_q_combined"] = float("nan")
        if group:
            for _, g in df.groupby(group):
                df.loc[g.index, "BH_q_combined"] = bh(g[pcol].values)
        else:
            df["BH_q_combined"] = bh(df[pcol].values)
        path = os.path.join(out_dir, table + ".tsv.gz")
        df.to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
        os.replace(path + ".tmp", path)
        log["tables"][table] = dict(chunks=len(parts), rows=int(len(df)), with_p=int(df[pcol].notna().sum()),
                                    q_below_0_05=int((df.BH_q_combined < 0.05).sum()))
    log.update(finished=datetime.datetime.now().isoformat(timespec="seconds"),
               module_sha256=_sha256(os.path.abspath(__file__)))
    with open(os.path.join(out_dir, "logs", "combine_tests.parameters.json"), "w") as fh:
        json.dump(log, fh, indent=2)
    return log


def _stat(path):
    st = os.stat(path)
    return st.st_size, st.st_mtime_ns


def genome_bh(combined_dirs, out_dir, chunksize=2_000_000):
    """Benjamini-Hochberg over the tables of several combine() folders at once (the genome-wide family).

    The full tables never sit in memory. Pass 1 reads only the p-value and BH-group columns of every input;
    pass 2 reads each table again in the same row order and writes, per table, the chunk, the key columns,
    the p-value, BH_q_combined (the input folder's own family) and BH_q_genome. Families follow combine():
    within `strata` for the four-family tables, over the whole table otherwise; a NaN p or group stays NaN.
    Every input needs a finished combine log; the inputs' chunk sets must be disjoint; each table's row count
    must equal its combine log, and an input file that changes between the two passes stops the run.
    Floats are read with the round-trip parser: pandas' default parser misreads about a third of 17-digit strings
    by one unit in the last place, which changed the text of the passed-through p and BH_q_combined columns
    (gate 2289307, 2026-12-02)."""
    logs, owner = [], {}
    for d in combined_dirs:
        lp = os.path.join(d, "logs", "combine_tests.parameters.json")
        if not os.path.exists(lp):
            raise SystemExit("{}: no combine_tests log (unfinished or not a combine folder)".format(d))
        with open(lp) as fh:
            lg = json.load(fh)
        if not lg.get("finished"):
            raise SystemExit("{}: combine_tests did not finish".format(d))
        for c in lg["chunks"]:
            if c in owner:
                raise SystemExit("chunk {} is in {} and {}".format(c, owner[c], d))
            owner[c] = d
        logs.append(lg)
    os.makedirs(os.path.join(out_dir, "logs"), exist_ok=True)
    log = dict(module="altanalyze3.components.snp.combine_tests (genome_bh)", inputs=list(combined_dirs),
               input_chunks=len(owner), chunksize=chunksize,
               input_combine_sha256={d: lg.get("module_sha256") for d, lg in zip(combined_dirs, logs)}, tables={})
    for table, (pcol, key, group) in TABLES.items():
        present = [(d, lg) for d, lg in zip(combined_dirs, logs) if table in lg["tables"]]
        if not present:
            continue
        paths = [os.path.join(d, table + ".tsv.gz") for d, _ in present]
        before = [_stat(p) for p in paths]
        p_parts, c_parts, labels = [], [], {}
        for (d, lg), path in zip(present, paths):
            n = 0
            for ch in pd.read_csv(path, sep="\t", usecols=[pcol] + ([group] if group else []),
                                  dtype={group: str} if group else None, chunksize=chunksize,
                                  float_precision="round_trip"):
                p_parts.append(ch[pcol].to_numpy(dtype=float))
                if group:
                    g = ch[group]
                    for lab in g.dropna().unique():
                        labels.setdefault(lab, len(labels))
                    c_parts.append(g.map(labels).fillna(-1).to_numpy(dtype="int32"))
                n += len(ch)
            if n != lg["tables"][table]["rows"]:
                raise SystemExit("{}: {} rows, its combine log says {}".format(path, n, lg["tables"][table]["rows"]))
        p = np.concatenate(p_parts)
        del p_parts
        q = np.full(len(p), np.nan)
        if group:
            codes = np.concatenate(c_parts)
            del c_parts
            for lab, c in labels.items():
                idx = np.flatnonzero(codes == c)
                q[idx] = bh(p[idx])
        else:
            q = bh(p)
        cols = list(dict.fromkeys(["chunk"] + key + ([group] if group else []) + [pcol, "BH_q_combined"]))
        out = os.path.join(out_dir, table + ".tsv.gz")
        off = 0
        with gzip.open(out + ".tmp", "wt", compresslevel=6) as fh:
            for path in paths:
                for ch in pd.read_csv(path, sep="\t", usecols=cols, dtype={"site_id": str}, chunksize=chunksize,
                                      float_precision="round_trip"):
                    ch = ch[cols]
                    if not np.array_equal(ch[pcol].to_numpy(dtype=float), p[off:off + len(ch)], equal_nan=True):
                        raise SystemExit("{}: row order differs between the two passes".format(path))
                    ch["BH_q_genome"] = q[off:off + len(ch)]
                    ch.to_csv(fh, sep="\t", index=False, header=(off == 0))
                    off += len(ch)
        if off != len(q) or [_stat(x) for x in paths] != before:
            raise SystemExit("{}: inputs changed during the run ({} of {} rows written)".format(table, off, len(q)))
        os.replace(out + ".tmp", out)
        log["tables"][table] = dict(inputs=len(present),
                                    inputs_without_table=[d for d, lg in zip(combined_dirs, logs) if table not in lg["tables"]],
                                    rows=int(len(q)), with_p=int(np.isfinite(p).sum()),
                                    families=sorted(labels) if group else None,
                                    q_genome_below_0_05=int((q < 0.05).sum()))
    log.update(finished=datetime.datetime.now().isoformat(timespec="seconds"),
               module_sha256=_sha256(os.path.abspath(__file__)))
    with open(os.path.join(out_dir, "logs", "genome_bh.parameters.json"), "w") as fh:
        json.dump(log, fh, indent=2)
    return log


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m altanalyze3.components.snp.combine_tests",
                                 description="Concatenate allelic_tests chunks and recompute BH per family; or, "
                                             "with --combined, BH over several combined folders (genome-wide).")
    ap.add_argument("--stats", default=None, help="allelic_tests --out folder holding chr* chunk folders")
    ap.add_argument("--combined", nargs="+", default=None,
                    help="combine_tests output folders (e.g. one per chromosome): BH over all of them, streamed")
    ap.add_argument("--out", required=True)
    ap.add_argument("--chunks_dir", default=None,
                    help="folder of <chrom>.txt window lists (START-END); with --chroms, the chunk set must match")
    ap.add_argument("--chroms", default=None, help="comma list of chromosomes whose windows are expected")
    ap.add_argument("--chunksize", type=int, default=2_000_000, help="rows per read in --combined mode")
    a = ap.parse_args(argv)
    if bool(a.stats) == bool(a.combined):
        ap.error("give exactly one of --stats and --combined")
    if a.combined:
        log = genome_bh(a.combined, a.out, a.chunksize)
        print("[combine_tests genome_bh] {} inputs: {}".format(
            len(a.combined), {k: v["rows"] for k, v in log["tables"].items()}), flush=True)
        return 0
    if bool(a.chunks_dir) != bool(a.chroms):
        ap.error("--chunks_dir and --chroms go together")
    expect = expected_chunks(a.chunks_dir, a.chroms.split(",")) if a.chunks_dir else None
    log = combine(a.stats, a.out, expect)
    print("[combine_tests] {} chunks: {}".format(len(log["chunks"]),
                                                {k: v["rows"] for k, v in log["tables"].items()}), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
