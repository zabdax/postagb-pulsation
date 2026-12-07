"""v3.9 gate: M1_RN and M2_RN O(N) likelihoods vs dense-Cholesky MVN in observed magnitude space."""
import json
import sys
from pathlib import Path

import numpy as np
from celerite2 import terms
from scipy.stats import multivariate_normal

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import v39_rn_models as R  # noqa: E402

CFG = R.CFG
ERRS = {}


def _data(seed=3):
    rng = np.random.default_rng(seed)
    n, nb = 140, 3
    t = np.sort(rng.uniform(0, 2500, n))
    b_idx = rng.integers(0, nb, n)
    err = rng.uniform(0.005, 0.03, n)
    y = 0.08 * np.cos(2 * np.pi * t / 85.0) + rng.normal(0, 0.05, n) + 0.3 * b_idx
    return t, y, err, b_idx, nb, np.array([0.01, 0.02, 0.015]), np.array([1.0, 0.8, 0.65])


def _dense(t, y, err, b_idx, nb, jits, s_b, kernel, cols, col_std):
    s_vec = s_b[b_idx]
    K = kernel.get_value(t[:, None] - t[None, :])
    C = np.outer(s_vec, s_vec) * K + np.diag(err ** 2 + jits[b_idx] ** 2)
    off = np.column_stack([(b_idx == b).astype(float) for b in range(nb)])
    C += CFG["offset_prior_std"] ** 2 * off @ off.T
    if cols is not None:
        Xs = cols * s_vec[:, None]
        C += col_std ** 2 * Xs @ Xs.T
    return multivariate_normal(mean=np.zeros(len(y)), cov=C).logpdf(y)


def test_m1rn_dense():
    t, y, err, b_idx, nb, jits, s_b = _data()
    for p1, p2, sr, rr in [(85.0, 89.0, 0.04, 120.0), (60.0, 66.0, 0.2, 15.0), (140.0, 150.0, 0.005, 900.0)]:
        fast = R.m1rn_loglike(t, y, err, b_idx, nb, jits, s_b, p1, p2, sr, rr)
        dense = _dense(t, y, err, b_idx, nb, jits, s_b, terms.Matern32Term(sigma=sr, rho=rr),
                       R.doublet_cols(t, p1, p2), CFG["linear_prior_std"])
        ERRS.setdefault("m1rn", []).append(abs(fast - dense))
        assert abs(fast - dense) < 1e-8


def test_m2rn_dense():
    t, y, err, b_idx, nb, jits, s_b = _data(5)
    for sig, rho, q, sr, rr in [(0.08, 85.0, 2.0, 0.04, 200.0), (0.03, 50.0, 0.7, 0.1, 20.0), (0.2, 150.0, 8.0, 0.01, 1500.0)]:
        fast = R.m2rn_loglike(t, y, err, b_idx, nb, jits, s_b, sig, rho, q, sr, rr)
        k = terms.SHOTerm(sigma=sig, rho=rho, Q=q) + terms.Matern32Term(sigma=sr, rho=rr)
        dense = _dense(t, y, err, b_idx, nb, jits, s_b, k, None, None)
        ERRS.setdefault("m2rn", []).append(abs(fast - dense))
        assert abs(fast - dense) < 1e-8


def test_m1rn_reduces_to_m1():
    """With negligible red noise M1_RN must equal the locked M1 Woodbury likelihood (Eq. 1)."""
    t, y, err, b_idx, nb, jits, s_b = _data(7)
    p1, p2 = 85.0, 89.0
    fast = R.m1rn_loglike(t, y, err, b_idx, nb, jits, s_b, p1, p2, 1e-7, 50.0)
    s_vec = s_b[b_idx]
    X = np.hstack([np.column_stack([(b_idx == b).astype(float) for b in range(nb)]),
                   R.doublet_cols(t, p1, p2) * s_vec[:, None]])
    stds = np.concatenate([np.full(nb, CFG["offset_prior_std"]), np.full(4, CFG["linear_prior_std"])])
    ref = R.P37.woodbury_marginal_loglike(y, err ** 2 + jits[b_idx] ** 2, X, stds)
    ERRS["m1rn_vs_eq1"] = [abs(fast - ref)]
    assert abs(fast - ref) < 1e-6
    out = ROOT / "results" / "validation_v39_rn"
    out.mkdir(parents=True, exist_ok=True)
    (out / "pytest_v39_dense_errors.json").write_text(
        json.dumps({k: max(v) for k, v in ERRS.items()}, indent=2), encoding="utf-8")
