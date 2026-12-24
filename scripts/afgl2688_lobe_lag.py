"""AFGL 2688 (Egg Nebula): is the variability of the north and south scattered-light lobes one stellar signal seen with
a light-travel delay?

Data: Hrivnak et al. (2010), VizieR J/ApJ/709/1042/table5, lobe-resolved differential V and R photometry 1994-2007
(data/raw/hrivnak2010_vizier/afgl2688_table5.raw). The central star is invisible at optical wavelengths; both lobes
are scattered starlight, so a common stellar driver must appear in both, delayed by the different path lengths.

Model (joint Gaussian process, dense covariance; N ~ 260 points):
    N(t) = f(t) + c_N + trend_N(t) + e_N
    S(t) = a f(t - Delta) + c_S + trend_S(t) + e_S
f is a damped stochastic oscillator (SHO kernel, as M2 of the paper), a > 0 a scattering-efficiency ratio,
Delta the S-minus-N light-travel lag (positive: S lags N). Linear trends per lobe are marginalised analytically
(Gaussian priors, as the paper's offsets). Competing model H0: the two lobes are independent SHO realisations with
shared (P, Q) but no cross-covariance (Hrivnak et al. 2010: "the variations in the two lobes do not appear to be
correlated"). Evidence by dynesty, seeds fixed.

Also: interpolated cross-correlation function (ICCF) with flux-randomisation / random-subset-selection (FR/RSS)
as a model-independent lag estimate.
"""
import numpy as np, pandas as pd, sys, json, os
from scipy.linalg import cho_factor, cho_solve
import dynesty
from celerite2.terms import SHOTerm  # used only in the kernel self-test
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, 'data/raw/hrivnak2010_vizier/afgl2688_table5.raw')
OUT = os.path.join(ROOT, 'results/afgl2688_lobes')
os.makedirs(OUT, exist_ok=True)
BAND = sys.argv[1] if len(sys.argv) > 1 else 'V'
SEED = 20261217
SIG_PHOT = {'V': (0.010, 0.020), 'R': (0.005, 0.015)}  # nominal N, S errors (Hrivnak+2010 text: S lobe less precise)
# ---- sensitivity switches (env; inherited by pool workers) ----
#   AFGL_ERRSCALE  multiply the nominal per-lobe errors (the published table gives no errors); default 1
#   AFGL_TREND     linear (default) | quadratic | season  (per-lobe baseline marginalised analytically)
#   AFGL_SIGNED    1: the S-lobe scale a may be negative (anti-phase signal), |a| log-U[0.2, 5] either sign
#   AFGL_INJ_PARAMS  "P,Q,sigma,a,lag" for injections (default 62,2,0.035,2,6)
#   AFGL_INJ_SMEAR   "tN0,tN1,tS0,tS1" extended lobes: uniform delay ranges (d) per lobe for common injections
#   AFGL_VARIANT   label appended to output names
ERRSCALE = float(os.environ.get('AFGL_ERRSCALE', '1') or 1)
TREND = os.environ.get('AFGL_TREND', 'linear') or 'linear'
SIGNED = os.environ.get('AFGL_SIGNED', '') == '1'
VARIANT = os.environ.get('AFGL_VARIANT', '')


def load(band=BAND):
    rows = [l.rstrip('\n').split('\t') for l in open(RAW, encoding='utf-8') if not l.startswith('#')]
    rows = [r for r in rows if len(r) >= 7 and r[1].strip() == 'AFGL 2688']
    out = {}
    for lobe in ('N', 'S'):
        t, m = [], []
        for r in rows:
            if r[2].strip() != lobe: continue
            jt, jm = (3, 4) if band == 'V' else (5, 6)
            try: t.append(float(r[jt])); m.append(float(r[jm]))
            except ValueError: pass
        t = np.array(t) - 2450000.0; m = np.array(m); o = np.argsort(t)
        out[lobe] = (t[o], m[o])
    return out


def sho_k(tau, S0, w0, Q):
    """SHO autocovariance (celerite2 SHOTerm convention), underdamped branch. The prior keeps Q >= 0.5
    (kappa = 1/Q <= 2); Q is floored at 0.5 + 1e-9. Verified against celerite2 SHOTerm.get_value to 1e-15 (relative)."""
    Q = max(Q, 0.5 + 1e-9); tau = np.abs(tau)
    eta = np.sqrt(1 - 1 / (4 * Q * Q)); x = eta * w0 * tau
    return S0 * w0 * Q * np.exp(-w0 * tau / (2 * Q)) * (np.cos(x) + np.sin(x) / (2 * eta * Q))


D = load()
tN, yN = D['N']; tS, yS = D['S']
t0 = 0.5 * (min(tN.min(), tS.min()) + max(tN.max(), tS.max())); half = 0.5 * (max(tN.max(), tS.max()) - min(tN.min(), tS.min()))
nN, nS = len(tN), len(tS)
y = np.concatenate([yN, yS])
isS = np.r_[np.zeros(nN, bool), np.ones(nS, bool)]
tt = np.concatenate([tN, tS])
# design: per-lobe offset + per-lobe linear trend (marginalised, prior widths 0.5 mag, 0.2 mag)
# ---- optional injection mode (env AFGL_INJECT="common:i" or "indep:i"; inherited by pool workers, deterministic) ----
INJ = os.environ.get('AFGL_INJECT', '')
TAG = BAND
if INJ:
    _reg, _i = INJ.split(':'); _i = int(_i)
    _P, _Q, _SIG, _A, _LAG = [float(x) for x in (os.environ.get('AFGL_INJ_PARAMS', '') or '62,2,0.035,2,6').split(',')]
    _rng = np.random.default_rng(SEED + 1000 * _i + (0 if _reg == 'common' else 500))
    _w0 = 2 * np.pi / _P; _S0 = _SIG ** 2 / (_w0 * _Q)
    def _k(a, b): 
        d = a[:, None] - b[None, :]; d = np.abs(d); eta = np.sqrt(1 - 1 / (4 * _Q * _Q)); x = eta * _w0 * d
        return _S0 * _w0 * _Q * np.exp(-_w0 * d / (2 * _Q)) * (np.cos(x) + np.sin(x) / (2 * eta * _Q))
    _SM = os.environ.get('AFGL_INJ_SMEAR', '')   # "tN0,tN1,tS0,tS1": each lobe sees f averaged over uniform delays (extended lobe)
    if _reg == 'common' and _SM:
        _n0, _n1, _s0, _s1 = [float(x) for x in _SM.split(',')]
        _dN = np.linspace(_n0, _n1, 9); _dS = np.linspace(_s0, _s1, 9)
        _t = np.concatenate([tN, tS]); _isS = np.r_[np.zeros(nN, bool), np.ones(nS, bool)]
        _K = np.zeros((len(_t), len(_t)))
        for _a in range(9):
            for _b in range(9):
                _da = np.where(_isS, _dS[_a], _dN[_a]); _db = np.where(_isS, _dS[_b], _dN[_b])
                _K += _k(_t - _da, _t - _db)
        _K /= 81.0; _f = _rng.multivariate_normal(np.zeros(len(_t)), _K + 1e-10 * np.eye(len(_t)))
        yN, yS = _f[:nN], _A * _f[nN:]
    elif _reg == 'common':
        _t = np.concatenate([tN, tS - _LAG]); _f = _rng.multivariate_normal(np.zeros(len(_t)), _k(_t, _t) + 1e-10 * np.eye(len(_t)))
        yN, yS = _f[:nN], _A * _f[nN:]
    else:
        yN = _rng.multivariate_normal(np.zeros(nN), _k(tN, tN) + 1e-10 * np.eye(nN))
        yS = _A * _rng.multivariate_normal(np.zeros(nS), _k(tS, tS) + 1e-10 * np.eye(nS))
    yN = yN + _rng.normal(0, np.hypot(SIG_PHOT[BAND][0], 0.01), nN); yS = yS + _rng.normal(0, np.hypot(SIG_PHOT[BAND][1], 0.02), nS)
    y = np.concatenate([yN, yS]); TAG = f'{BAND}_inj_{_reg}_{_i}'
if VARIANT: TAG = f'{TAG}_{VARIANT}'
_tau = (tt - t0) / half
if TREND == 'season':
    # one offset per lobe per observing season (seasons split at gaps > 100 d); absorbs any slow variation
    _ord = np.argsort(tt); _brk = np.r_[0, np.cumsum(np.diff(tt[_ord]) > 100)]; _season = np.empty(len(tt), int); _season[_ord] = _brk
    _cols = []
    for lobe in (False, True):
        for k in np.unique(_season[isS == lobe]):
            c = ((isS == lobe) & (_season == k)).astype(float); _cols.append(c)
    X = np.array(_cols).T; LAM = np.full(X.shape[1], 0.5 ** 2)
else:
    _cols = [(~isS).astype(float), isS.astype(float), np.where(~isS, _tau, 0), np.where(isS, _tau, 0)]; _lam = [0.5, 0.5, 0.2, 0.2]
    if TREND == 'quadratic':
        _cols += [np.where(~isS, _tau ** 2, 0), np.where(isS, _tau ** 2, 0)]; _lam += [0.2, 0.2]
    X = np.array(_cols).T; LAM = np.array(_lam) ** 2
eN, eS = SIG_PHOT[BAND][0] * ERRSCALE, SIG_PHOT[BAND][1] * ERRSCALE


def lnlike_cov(C):
    """Gaussian marginal likelihood with linear weights marginalised: cov = C + X Lam X^T."""
    Ct = C + (X * LAM) @ X.T
    try: cf = cho_factor(Ct, lower=True, check_finite=False)
    except np.linalg.LinAlgError: return -1e25
    a = cho_solve(cf, y, check_finite=False)
    return -0.5 * (y @ a + 2 * np.sum(np.log(np.diag(cf[0]))) + len(y) * np.log(2 * np.pi))


def cov_lag(sig, P, Q, a, lag, jN, jS):
    w0 = 2 * np.pi / P; S0 = sig ** 2 / (w0 * Q)
    ts = tt - np.where(isS, lag, 0.0)          # S observed at t carries f(t - lag)
    amp = np.where(isS, a, 1.0)
    C = np.outer(amp, amp) * sho_k(ts[:, None] - ts[None, :], S0, w0, Q)
    C[np.diag_indices_from(C)] += np.where(isS, eS ** 2 + jS ** 2, eN ** 2 + jN ** 2)
    return C


def cov_indep(sig, P, Q, a, jN, jS):
    C = cov_lag(sig, P, Q, a, 0.0, jN, jS)
    C[np.ix_(~isS, isS)] = 0; C[np.ix_(isS, ~isS)] = 0
    return C


# priors: sigma log-U[1e-3,0.5] mag; P log-U[15,250] d (as the unguided audit); kappa=1/Q half-normal(0,0.5) on [0,2];
# a log-U[0.2,5]; lag U[-60,60] d; jitters log-U[1e-3,0.2]
from scipy.stats import halfnorm
KN = halfnorm(scale=0.5); KN_CDF2 = KN.cdf(2.0)


def common(u):
    sig = 10 ** (-3 + u[0] * np.log10(500)); P = 15 * (250 / 15) ** u[1]
    kappa = KN.ppf(u[2] * KN_CDF2); Q = 1 / max(kappa, 1e-6)
    if SIGNED:
        a = (-1 if u[3] < 0.5 else 1) * 0.2 * 25 ** (2 * u[3] if u[3] < 0.5 else 2 * u[3] - 1)
    else:
        a = 0.2 * 25 ** u[3]
    return sig, P, Q, a


def pt_lag(u):
    sig, P, Q, a = common(u)
    return np.array([sig, P, Q, a, -60 + 120 * u[4], 10 ** (-3 + 2.301 * u[5]), 10 ** (-3 + 2.301 * u[6])])


def pt_ind(u):
    sig, P, Q, a = common(u)
    return np.array([sig, P, Q, a, 10 ** (-3 + 2.301 * u[4]), 10 ** (-3 + 2.301 * u[5])])


def ll_lag(p): return lnlike_cov(cov_lag(*p))
def ll_ind(p): return lnlike_cov(cov_indep(*p))


NW = int(os.environ.get("AFGL_WORKERS", max(1, (os.cpu_count() or 2) - 1)))


def run(name, ll, pt, ndim, pool=None):
    s = dynesty.NestedSampler(ll, pt, ndim, nlive=250, sample='rslice', rstate=np.random.default_rng(SEED),
                              pool=pool, queue_size=(NW if pool else None))
    s.run_nested(dlogz=0.15, maxcall=2_500_000, print_progress=False)
    r = s.results; w = np.exp(r.logwt - r.logz[-1]); w /= w.sum()
    rs = dynesty.utils.resample_equal(r.samples, w, rstate=np.random.default_rng(SEED))
    return dict(lnz=float(r.logz[-1]), lnz_err=float(r.logzerr[-1]), ncall=int(np.sum(r.ncall)), samples=rs)


def iccf_frrss(n=2000, lags=np.arange(-60, 60.5, 0.5)):
    """ICCF (Gaskell & Peterson 1987) with FR/RSS (Peterson+1998) on detrended light curves; within-season pairs only."""
    rng = np.random.default_rng(SEED)
    def detr(t, m): return m - np.polyval(np.polyfit(t - t0, m, 1), t - t0)
    def ccf(t1, m1, t2, m2):
        r = []
        for L in lags:
            # interpolate S at t_N + L, only where the shifted time falls inside an S season (no gap interpolation)
            ti = t1 + L; ok = np.zeros_like(ti, bool)
            idx = np.searchsorted(t2, ti)
            good = (idx > 0) & (idx < len(t2))
            gap = np.full_like(ti, np.inf); gap[good] = t2[idx[good]] - t2[idx[good] - 1]
            ok = good & (gap < 30)
            if ok.sum() < 20: r.append(np.nan); continue
            m2i = np.interp(ti[ok], t2, m2)
            r.append(np.corrcoef(m1[ok], m2i)[0, 1])
        return np.array(r)
    base = ccf(tN, detr(tN, yN), tS, detr(tS, yS))
    peaks, cents = [], []
    for _ in range(n):
        iN = np.unique(rng.integers(0, nN, nN)); iS = np.unique(rng.integers(0, nS, nS))
        mN = yN[iN] + rng.normal(0, eN, len(iN)); mS = yS[iS] + rng.normal(0, eS, len(iS))
        c = ccf(tN[iN], detr(tN[iN], mN), tS[iS], detr(tS[iS], mS))
        if np.all(np.isnan(c)): continue
        k = np.nanargmax(c); peaks.append(lags[k])
        sel = c >= 0.8 * c[k]
        # centroid over the contiguous region around the peak above 0.8 r_max
        lo = k; hi = k
        while lo > 0 and sel[lo - 1]: lo -= 1
        while hi < len(c) - 1 and sel[hi + 1]: hi += 1
        cents.append(np.sum(lags[lo:hi + 1] * c[lo:hi + 1]) / np.sum(c[lo:hi + 1]))
    return lags, base, np.array(peaks), np.array(cents)


if __name__ == '__main__':
    print(f'run {TAG}: N lobe {nN} epochs, S lobe {nS} epochs, span {tt.min():.0f}-{tt.max():.0f} (HJD-2450000)')
    lags, base, pk, ce = iccf_frrss()
    k0 = np.nanargmax(base)
    print(f'ICCF: r(0) = {base[np.argmin(abs(lags))]:.3f}; peak r = {base[k0]:.3f} at lag {lags[k0]:+.1f} d')
    print(f'FR/RSS centroid lag: median {np.median(ce):+.1f} d, 68% [{np.percentile(ce,16):+.1f}, {np.percentile(ce,84):+.1f}]')
    pd.DataFrame({'lag_d': lags, 'r': base}).to_csv(f'{OUT}/iccf_{TAG}.csv', index=False)
    np.save(f'{OUT}/iccf_frrss_centroids_{TAG}.npy', ce)

    # kernel self-test against celerite2
    for Qt in (0.6, 1.9, 5.0):
        w0 = 2 * np.pi / 62; S0 = 0.03 ** 2 / (w0 * Qt); tau = np.linspace(0, 300, 61)
        ref = SHOTerm(S0=S0, w0=w0, Q=Qt).get_value(tau)
        assert np.max(np.abs(sho_k(tau, S0, w0, Qt) - ref)) < 1e-12 * ref[0], Qt
    NW = int(os.environ.get("AFGL_WORKERS", max(1, (os.cpu_count() or 2) - 1)))
    with Pool(NW) as pool:
        rl = run('lag', ll_lag, pt_lag, 7, pool)
        ri = run('indep', ll_ind, pt_ind, 6, pool)
    S = rl['samples']
    q = lambda x: [float(np.percentile(x, p)) for p in (2.5, 16, 50, 84, 97.5)]
    summ = dict(band=BAND, tag=TAG, inject=INJ, variant=VARIANT, errscale=ERRSCALE, trend=TREND, signed=SIGNED,
                inj_params=os.environ.get('AFGL_INJ_PARAMS', ''), n_trend_cols=int(X.shape[1]), nN=nN, nS=nS, lnz_lag=rl['lnz'], lnz_lag_err=rl['lnz_err'], lnz_indep=ri['lnz'], lnz_indep_err=ri['lnz_err'],
                dlnz_lag_minus_indep=rl['lnz'] - ri['lnz'], ncall_lag=rl['ncall'], ncall_indep=ri['ncall'],
                lag_q=q(S[:, 4]), P_q=q(S[:, 1]), Q_q=q(S[:, 2]), a_q=q(S[:, 3]), sigma_q=q(S[:, 0]),
                p_lag_positive=float(np.mean(S[:, 4] > 0)),
                iccf_r0=float(base[np.argmin(abs(lags))]), iccf_rmax=float(base[k0]), iccf_peak_lag=float(lags[k0]),
                iccf_centroid_q=q(ce))
    json.dump(summ, open(f'{OUT}/lobe_lag_{TAG}.json', 'w'), indent=1)
    np.save(f'{OUT}/lobe_lag_posterior_{TAG}.npy', S)
    print(json.dumps({k: (np.round(v, 3).tolist() if isinstance(v, (list, float)) else v) for k, v in summ.items()}, indent=1))
