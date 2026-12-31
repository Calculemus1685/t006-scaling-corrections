"""How good is the peaking approximation for cross-sections that do not scale? Internal radiation only, one photon, no soft factors.

The full integral over photon direction and final mass (one_photon) is compared with the two one-dimensional integrals of Stein and of Miller,
for hadronic masses at least `CUT` below W. F2 = D(Q2) f(x') (1 + Q2/0.71)^-p with f from the smooth fit to the corrected data. Writes results/check_peaking.json.
"""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
import radiation as rad
import spectra as sp

ROOT = Path(__file__).resolve().parent.parent
CUT, R = 0.1, 0.18
POINTS = [(6.0, 7.0), (6.0, 13.5), (6.0, 19.5), (15.0, 19.5), (18.0, 6.5), (18.0, 13.3), (18.0, 19.5), (20.6, 19.5)]
WS = (2.0, 3.0, 4.0, 5.0)


def job(a):
    th, e, w, p = a
    ep = float(rad.eprime(e, w, th))
    if ep < 1.0:
        return None
    sm = sp.Smooth(sp.slac214("final"))
    sm.p = p

    def w12(q2, m2):
        m = np.sqrt(m2)
        nu = (m2 - rad.MP ** 2 + q2) / (2 * rad.MP)
        w2 = sm.f2(q2, m) / nu
        return w2 * (1 + nu ** 2 / q2) / (1 + R), w2
    ex = rad.inelastic_exact(w12, e, ep, th, dm=CUT, n=48)
    sig = sp.Interpolated(sm, {}, th, use_ratio=False)
    s = rad.s2(th)
    x, wt = leggauss(96)
    out = {}
    tr = rad.B * rad.t_equiv(4 * e * ep * s)
    m = w - CUT
    lo_b = e - (ep + (m ** 2 - rad.MP ** 2) / (2 * rad.MP)) / (1 - 2 * ep * s / rad.MP)
    lo_a = (e - (m ** 2 - rad.MP ** 2) / (2 * rad.MP)) / (1 + 2 * e * s / rad.MP) - ep
    emin, emax = rad.limits(e, ep, th)
    for name, sh in (("stein", rad.phi), ("miller", lambda v: 1 - 1.2 * v + 0.7 * v * v)):
        tot = 0.0
        for lo, hi, f in ((lo_b, e - emin, lambda k: sig(e - k, ep) * sh(k / e)), (lo_a, emax - ep, lambda k: sig(e, ep + k) * sh(k / (ep + k)))):
            l0, l1 = np.log(lo), np.log(hi)
            k = np.exp((l0 + l1) / 2 + (l1 - l0) / 2 * x)
            tot += (f(k) * tr * wt).sum() * (l1 - l0) / 2
        out[name] = tot
    born = float(sig(e, ep))
    return dict(theta=th, E=e, W=w, Ep=round(ep, 2), p=p, exact_over_born=round(ex / born, 4), stein_over_exact=round(out["stein"] / ex, 4), miller_over_exact=round(out["miller"] / ex, 4))


if __name__ == "__main__":
    jobs = [(th, e, w, p) for p in (0.0, 1.0, 2.0, 4.0) for th, e in POINTS for w in WS]
    with ProcessPoolExecutor(10) as ex:
        res = [r for r in ex.map(job, jobs) if r]
    for p in (0.0, 1.0, 2.0, 4.0):
        q = [r for r in res if r["p"] == p]
        for k in ("stein_over_exact", "miller_over_exact"):
            v = np.array([r[k] for r in q])
            print("p=%g %s n=%d mean %.3f min %.3f max %.3f" % (p, k, len(v), v.mean(), v.min(), v.max()))
    for r in res:
        if r["p"] in (0.0, 4.0):
            print(*r.values())
    (ROOT / "results/check_peaking.json").write_text(json.dumps(dict(cut_GeV=CUT, R=R, points=res), indent=0))
