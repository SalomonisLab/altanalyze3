"""altanalyze3.components.snp.ase_betabinom: beta-binomial allele-specific expression.

At no overdispersion the test must equal scipy binomtest (the binom_p of allelic_tests); the maximum-likelihood
dispersion must recover a simulated value; under a simulated overdispersed null the beta-binomial p-values must
be uniform where the binomial p-values are not."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from altanalyze3.components.snp import ase_betabinom as bb


def test_two_sided_p_equals_binomtest_without_overdispersion():
    rng = np.random.default_rng(1)
    n = rng.integers(1, 400, 300)
    k = rng.binomial(n, rng.uniform(0.2, 0.8, 300))
    p = bb.betabinom_two_sided(k, n, 0.5, 0.0)
    ref = np.array([stats.binomtest(int(a), int(b), 0.5).pvalue for a, b in zip(k, n)])
    assert np.allclose(p, ref, rtol=1e-9, atol=1e-14)


def test_two_sided_p_matches_direct_sum():
    """Direct definition: sum of pmf over outcomes no more likely than the observed one."""
    rng = np.random.default_rng(2)
    for _ in range(50):
        n = int(rng.integers(1, 200))
        k = int(rng.integers(0, n + 1))
        rho = float(rng.uniform(0.001, 0.3))
        a = b = 0.5 * (1 - rho) / rho
        pmf = stats.betabinom.pmf(np.arange(n + 1), n, a, b)
        ref = min(1.0, pmf[pmf <= pmf[k] * (1 + 1e-7)].sum())
        assert np.isclose(bb.betabinom_two_sided(np.array([k]), np.array([n]), 0.5, rho)[0], ref, rtol=1e-9)


def _simulate(rng, rho, n_sites, mu=0.5):
    n = rng.integers(5, 300, n_sites)
    a, b = mu * (1 - rho) / rho, (1 - mu) * (1 - rho) / rho
    return stats.betabinom.rvs(n, a, b, random_state=rng), n


def test_ml_rho_recovers_simulated_dispersion():
    rng = np.random.default_rng(3)
    for rho in (0.01, 0.05, 0.15):
        k, n = _simulate(rng, rho, 20000)
        est = bb.fit_rho(k, n, 0.5)
        assert abs(est - rho) / rho < 0.15, (rho, est)
    k = rng.binomial(rng.integers(5, 300, 20000), 0.5)
    assert bb.fit_rho(k, rng.integers(5, 300, 20000) * 0 + k.max(), 0.5) >= 0  # defined at the boundary


def test_null_calibration_betabinom_vs_binomial():
    """Overdispersed null (rho 0.05): beta-binomial p uniform; binomial p inflated (the chr7 lambda 1.22 case)."""
    rng = np.random.default_rng(4)
    k, n = _simulate(rng, 0.05, 20000)
    rho = bb.fit_rho(k, n, 0.5)
    p_bb = bb.betabinom_two_sided(k, n, 0.5, rho)
    p_bin = bb.betabinom_two_sided(k, n, 0.5, 0.0)
    assert 0.03 < (p_bb < 0.05).mean() < 0.06
    assert (p_bin < 0.05).mean() > 0.2


def test_run_table_adds_columns_per_donor(tmp_path):
    rng = np.random.default_rng(5)
    rows = []
    for d, rho in (("D1", 0.02), ("D2", 0.2)):
        k, n = _simulate(rng, rho, 3000)
        rows.append(pd.DataFrame(dict(site_id=["chr7:{}:A:G".format(i) for i in range(len(k))], donor=d,
                                      primary_REF=k, primary_ALT=n - k, n=n)))
    df = pd.concat(rows, ignore_index=True)
    out, rhos = bb.run_table(df, "primary_REF", "n", 0.5)
    assert len(out) == len(df) and list(out.columns[:len(df.columns)]) == list(df.columns)
    assert rhos["D1"]["rho"] < rhos["D2"]["rho"]
    assert out.groupby("donor").rho_donor.nunique().eq(1).all()
    assert out.bb_p.between(0, 1).all() and out.BH_q_bb.notna().all()
