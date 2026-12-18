#!/usr/bin/env python3
"""Beta-binomial allele-specific expression test over allelic_tests ASE tables.

allelic_tests tests the REF read fraction of each heterozygous (site, donor) against 0.5 with a binomial test.
Reads of one site are not independent draws: molecules of one cell share its transcriptional bursts, and
library preparation adds extra-binomial variance. On chr7 the binomial p-values of the high tier gave
lambda_GC 1.22. This module fits, per donor and per table, the beta-binomial dispersion rho by maximum
likelihood under the null REF fraction `mu` (default 0.5), and computes a two-sided beta-binomial p-value with
the rule of scipy.stats.binomtest: the sum of the probabilities of every outcome no more likely than the
observed one (relative tolerance 1e-7). At rho = 0 the test is the binomial test of allelic_tests.

The fit uses every row of the donor: true allelic imbalance at some sites inflates rho, so the test errs on
the conservative side.

Run: python -m altanalyze3.components.snp.ase_betabinom --combined DIR [DIR ...] --out OUT [--mu 0.5]
Reads <DIR>/ase_site_donor.tsv.gz and <DIR>/ase_site_donor_state.tsv.gz of each combine_tests folder.
Writes <OUT>/ase_site_donor_bb.tsv.gz and <OUT>/ase_site_donor_state_bb.tsv.gz (input columns plus rho_donor,
bb_p, BH_q_bb over all inputs), <OUT>/rho_by_donor.tsv and <OUT>/logs/ase_betabinom.parameters.json.
"""
import argparse
import datetime
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

try:
    from altanalyze3.components.snp.allelic_tests import bh
except ImportError:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from allelic_tests import bh

RERR = 1 + 1e-7  # scipy.stats.binomtest tolerance
RHO_MIN, RHO_MAX = 1e-9, 0.499
TABLES = {"ase_site_donor": ("primary_REF", "n"), "ase_site_donor_state": ("REF", "n")}


def _logpmf(n, mu, rho):
    x = np.arange(n + 1)
    if rho <= 0:
        return stats.binom.logpmf(x, n, mu)
    a, b = mu * (1 - rho) / rho, (1 - mu) * (1 - rho) / rho
    return stats.betabinom.logpmf(x, n, a, b)


def betabinom_two_sided(k, n, mu, rho):
    """Two-sided p of REF count k out of n under beta-binomial(mu, rho); rho = 0 is the binomial test.
    The probabilities of each n are computed once and sorted, so every k of that n costs one search."""
    k = np.asarray(k, dtype=np.int64)
    n = np.asarray(n, dtype=np.int64)
    if np.any((k < 0) | (k > n) | (n < 1)):
        raise ValueError("need 0 <= k <= n and n >= 1")
    p = np.empty(len(k))
    order = np.argsort(n, kind="stable")
    bounds = np.flatnonzero(np.diff(n[order])) + 1
    for idx in np.split(order, bounds):
        nn = int(n[idx[0]])
        pmf = np.exp(_logpmf(nn, mu, rho))
        srt = np.sort(pmf)
        csum = np.cumsum(srt)
        pos = np.searchsorted(srt, pmf[k[idx]] * RERR, side="right")
        p[idx] = np.minimum(1.0, csum[pos - 1])
    return p


def fit_rho(k, n, mu):
    """Maximum-likelihood beta-binomial dispersion rho in [1e-9, 0.499] for counts k of n under mean mu."""
    k = np.asarray(k, dtype=np.int64)
    n = np.asarray(n, dtype=np.int64)
    pairs, w = np.unique(np.stack([k, n], 1), axis=0, return_counts=True)
    kk, nn = pairs[:, 0].astype(float), pairs[:, 1].astype(float)

    def nll(rho):
        a, b = mu * (1 - rho) / rho, (1 - mu) * (1 - rho) / rho
        ll = (special.betaln(kk + a, nn - kk + b) - special.betaln(a, b))  # binomial coefficient is constant
        return -float(np.dot(w, ll))

    r = optimize.minimize_scalar(nll, bounds=(RHO_MIN, RHO_MAX), method="bounded",
                                 options=dict(xatol=1e-7, maxiter=500))
    return float(r.x)


def run_table(df, kcol, ncol, mu):
    """Fit rho per donor, add rho_donor, bb_p and BH_q_bb (over the whole table). Rows with n = 0 keep NaN."""
    out = df.copy()
    out["rho_donor"] = np.nan
    out["bb_p"] = np.nan
    rhos = {}
    for d, g in out.groupby("donor", sort=True):
        g = g[g[ncol] > 0]
        if g.empty:
            continue
        k, n = g[kcol].to_numpy(np.int64), g[ncol].to_numpy(np.int64)
        rho = fit_rho(k, n, mu)
        out.loc[g.index, "rho_donor"] = rho
        out.loc[g.index, "bb_p"] = betabinom_two_sided(k, n, mu, rho)
        rhos[str(d)] = dict(rho=rho, rows=int(len(g)), reads=int(n.sum()))
    out["BH_q_bb"] = bh(out.bb_p.values)
    return out, rhos


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(8 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _bins(p):
    p = p[np.isfinite(p)]
    return [float(x) for x in np.histogram(p, bins=np.linspace(0, 1, 11))[0] / max(len(p), 1)]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m altanalyze3.components.snp.ase_betabinom",
                                 description="Beta-binomial ASE over combine_tests ASE tables.")
    ap.add_argument("--combined", nargs="+", required=True, help="combine_tests output folders")
    ap.add_argument("--out", required=True)
    ap.add_argument("--mu", type=float, default=0.5, help="null REF fraction (default 0.5)")
    a = ap.parse_args(argv)
    done = os.path.join(a.out, "logs", "ase_betabinom.parameters.json")
    if os.path.exists(done):
        raise SystemExit("{} exists: write a new run to a new --out folder".format(done))
    os.makedirs(os.path.join(a.out, "logs"), exist_ok=True)
    log = dict(module="altanalyze3.components.snp.ase_betabinom", argv=sys.argv if argv is None else list(argv),
               inputs=a.combined, mu=a.mu, tables={})
    rho_rows = []
    for table, (kcol, ncol) in TABLES.items():
        paths = [os.path.join(d, table + ".tsv.gz") for d in a.combined]
        missing = [p for p in paths if not os.path.exists(p)]
        if len(missing) == len(paths):
            continue
        df = pd.concat([pd.read_csv(p, sep="\t", dtype={"site_id": str, "donor": str}) for p in paths
                        if os.path.exists(p)], ignore_index=True)
        out, rhos = run_table(df, kcol, ncol, a.mu)
        out.to_csv(os.path.join(a.out, table + "_bb.tsv.gz"), sep="\t", index=False, compression="gzip")
        rho_rows += [dict(table=table, donor=d, **v) for d, v in rhos.items()]
        log["tables"][table] = dict(rows=int(len(out)), with_p=int(out.bb_p.notna().sum()), missing_inputs=missing,
                                    bb_q_below_0_05=int((out.BH_q_bb < 0.05).sum()),
                                    binom_q_below_0_05=int((bh(out.binom_p.values) < 0.05).sum()),
                                    bb_p_bins=_bins(out.bb_p.values), binom_p_bins=_bins(out.binom_p.values))
        print("[ase_betabinom] {}: {:,} rows; q<0.05 beta-binomial {:,}, binomial {:,}".format(
            table, len(out), log["tables"][table]["bb_q_below_0_05"], log["tables"][table]["binom_q_below_0_05"]),
            flush=True)
    pd.DataFrame(rho_rows).to_csv(os.path.join(a.out, "rho_by_donor.tsv"), sep="\t", index=False)
    log.update(finished=datetime.datetime.now().isoformat(timespec="seconds"),
               module_sha256=_sha256(os.path.abspath(__file__)), numpy=np.__version__, pandas=pd.__version__)
    with open(done, "w") as fh:
        json.dump(log, fh, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
