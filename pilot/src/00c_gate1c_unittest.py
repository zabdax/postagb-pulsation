#!/usr/bin/env python3
"""Gate 1c mandatory unit test: high-SNR M1 and M2 evidence separation."""
import os, time, warnings
import numpy as np
warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import importlib.util
sp = importlib.util.spec_from_file_location("smoke", os.path.join(ROOT, "src", "00b_gate1b_smoke.py"))
m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)


def dynesty_fit2(loglike, prior, ndim, dlogz=0.5, nlive=200, sample="rslice", bound="multi", maxcall=200000):
    from dynesty import NestedSampler
    s = NestedSampler(loglike, prior, ndim, nlive=nlive, sample=sample, bound=bound)
    s.run_nested(dlogz=dlogz, maxcall=maxcall, print_progress=False)
    r = s.results
    lnz = float(np.asarray(r.logz).flatten()[-1])
    w = np.asarray(r.importance_weights())
    w = w/np.sum(w)
    ess = float(1.0/np.sum(w*w))
    ncall = int(np.sum(np.asarray(r.ncall)))
    return lnz, ess, ncall


def find_two_periods(t, y, e, lo, hi):
    """Coarse GLS + pre-whitening to seed a narrow dynesty prior."""
    from astropy.timeseries import LombScargle
    freq = np.linspace(1/hi, 1/lo, 8000)
    ls = LombScargle(t, y, e)
    p = ls.power(freq)
    f1 = freq[np.argmax(p)]
    y1 = y - ls.model(t, f1)
    ls2 = LombScargle(t, y1, e)
    p2 = ls2.power(freq)
    f2 = freq[np.argmax(p2)]
    return 1/f1, 1/f2


def make_data(model, t, e, rng, A=0.3, P1=90.0, P2=94.5, Q=5.0):
    if model == "M1":
        ph1 = rng.uniform(0, 2*np.pi); ph2 = rng.uniform(0, 2*np.pi)
        y = A*np.cos(2*np.pi*t/P1 + ph1) + 0.5*A*np.cos(2*np.pi*t/P2 + ph2)
    else:
        rho = P1
        tau = Q*P1/np.pi
        steps = rng.normal(0, np.sqrt(np.maximum(np.diff(t), 0.0)/tau))
        ph = np.concatenate([[rng.uniform(0, 2*np.pi)], np.cumsum(steps)])
        y = A*np.cos(2*np.pi*t/rho + ph)
    return y + rng.normal(0, e)


def main():
    streams = m.load_hrivnak("IRAS22223+4327")
    t = np.concatenate([s[0] for s in streams])
    y0 = np.concatenate([s[1] for s in streams])
    e0 = np.concatenate([s[2] for s in streams])
    band = np.concatenate([s[3] for s in streams])
    t, y0, e0, band = m.clean(t, y0, e0, band)
    # high-SNR: sigma 0.03 mag, A=0.3 -> A/sigma = 10
    e = np.full(len(t), 0.03)
    bands = sorted(set(band))
    lo, hi = 70.0, 115.0
    rng = np.random.default_rng(1234)
    for model, expect in [("M1", 1), ("M2", -1)]:
        yi = make_data(model, t, e, rng)
        p1h, p2h = find_two_periods(t, yi, e, lo, hi)
        a1, b1 = max(lo, 0.97*p1h), min(hi, 1.03*p1h)
        a2, b2 = max(lo, 0.97*p2h), min(hi, 1.03*p2h)
        if b2 <= a2:
            a2, b2 = max(lo, 0.95*p2h), min(hi, 1.05*p2h)
        # Exact Occam prior-volume correction: lnZ_full = lnZ_seeded + sum ln(w_seeded/W_full)
        W_full = hi - lo
        occam_M1 = np.log((b1-a1)/W_full) + np.log((b2-a2)/W_full)
        occam_M2 = np.log((b1-a1)/W_full)   # SHO has one seeded frequency
        def prior_narrow(u):
            q = np.empty(3)
            q[0] = a1 + (b1-a1)*u[0]
            q[1] = a2 + (b2-a2)*u[1]
            q[2] = np.log(1e-3) + (np.log(0.2)-np.log(1e-3))*u[2]
            return q
        t0 = time.time()
        z1, e1, n1 = dynesty_fit2(lambda p: m.loglike_M(p, t, yi, e, band, [p[0], p[1]], bands),
                                  prior_narrow, 3)
        z2, e2, n2 = dynesty_fit2(lambda p: m.loglike_sho(p, t, yi, e, band, bands),
                                  m.prior_sho, 3)
        z1_full = z1 + occam_M1
        z2_full = z2 + occam_M2
        d = z1_full-z2_full
        ok = (d > 10) if expect == 1 else (d < -10)
        print("MODEL %s dlnZ_corr=%.2f dlnZ_seeded=%.2f occam=(%.2f,%.2f) lnZfull=(%.2f,%.2f) ESS=(%.0f,%.0f) ncall=(%d,%d) runtime=%.1fs PASS=%s" %
              (model, d, z1-z2, occam_M1, occam_M2, z1_full, z2_full, e1, e2, n1, n2, time.time()-t0, ok), flush=True)


if __name__ == "__main__":
    main()
