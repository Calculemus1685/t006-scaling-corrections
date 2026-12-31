"""Independent check of the full one-photon integral: adaptive quadrature in the photon direction (other variable, other nodes),
with the cross-section assembled from the elastic and the continuum case. Writes results/check_integral.json."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
import radiation as rad
import spectra as sp
ROOT = Path(__file__).resolve().parent.parent
D = np.longdouble


def direct(es, ep, theta, mf2, w12):
    """The formula exactly as printed in SLAC-PUB-1528, page 38, in extended precision, integrated piecewise in log distance from the peaks."""
    es, ep, m, mt = D(es), D(ep), D(rad.ME), D(rad.MP)
    s, p = np.sqrt(es * es - m * m), np.sqrt(ep * ep - m * m)
    ct = 1 - 2 * np.sin(D(theta) * D(np.pi) / 360) ** 2
    sp_ = es * ep - s * p * ct
    u0 = es + mt - ep
    u2 = 2 * m * m + mt * mt - 2 * sp_ + 2 * mt * (es - ep)
    u = np.sqrt(u0 * u0 - u2)
    cp, cs = (s * ct - p) / u, (s - p * ct) / u

    def f(c):
        om = (u2 - mf2) / 2 / (u0 - u * c)
        q2 = 2 * m * m - 2 * sp_ - 2 * om * (es - ep) + 2 * om * u * c
        a, a1 = om * (ep - p * cp * c), om * (es - s * cs * c)
        b2 = om ** 2 * p ** 2 * (1 - cp ** 2) * (1 - c * c)
        x, y = np.sqrt(a * a - b2), np.sqrt(a1 * a1 - b2)
        nu = 1 / (a1 - a)
        w1, w2 = w12(float(-q2), mf2)
        d = 1 / x - 1 / y
        t = (w2 * (-a * m * m / x ** 3 * (2 * es * (ep + om) + q2 / 2) - a1 * m * m / y ** 3 * (2 * ep * (es - om) + q2 / 2) - 2
                   + 2 * nu * d * (m * m * (sp_ - om ** 2) + sp_ * (2 * es * ep - sp_ + om * (es - ep)))
                   + (2 * (es * ep + es * om + ep ** 2) + q2 / 2 - sp_ - m * m) / x - (2 * (es * ep - ep * om + es ** 2) + q2 / 2 - sp_ - m * m) / y)
             + w1 * ((a / x ** 3 + a1 / y ** 3) * m * m * (2 * m * m + q2) + 4 + 4 * nu * d * sp_ * (sp_ - 2 * m * m) + d * (2 * sp_ + 2 * m * m - q2)))
        return 2 * mt * om / (q2 ** 2 * (u0 - u * c)) * t
    cuts = sorted([D(-1), min(cs, cp), max(cs, cp), D(1)])
    tot = 0.0
    for lo, hi in zip(cuts, cuts[1:]):
        mid = (lo + hi) / 2
        for edge, sgn in ((lo, 1), (hi, -1)):
            if hi - lo < 1e-14:
                continue
            g = lambda t, edge=edge, sgn=sgn: float(f(edge + sgn * np.exp(D(t))) * np.exp(D(t)))
            top = float(np.log(mid - lo))
            pts = np.linspace(top - 32, top, 9)
            tot += sum(quad(g, a, b, epsrel=1e-7, limit=200)[0] for a, b in zip(pts, pts[1:]))
    return float(rad.HC2 * rad.ALPHA ** 3 / (2 * np.pi) * ep / es) * tot


out = []
sm = sp.Smooth(sp.slac214("final"))
for p in (0.0, 4.0):
    sm.p = p

    def w12(q2, m2):
        nu = (m2 - rad.MP ** 2 + q2) / (2 * rad.MP)
        w2 = sm.f2(q2, np.sqrt(m2)) / nu
        return w2 * (1 + nu ** 2 / q2) / 1.18, w2
    for th, e, w in ((6.0, 13.5, 4.0), (18.0, 19.5, 4.0), (20.6, 19.5, 5.0)):
        ep = float(rad.eprime(e, w, th))
        for mf in (1.23, 2.0, w - 0.3):
            a, b = rad.one_photon(e, ep, th, mf ** 2, w12, corrected=False)[0], direct(e, ep, th, mf ** 2, w12)
            out.append(dict(p=p, theta=th, E=e, W=w, M=round(mf, 2), code=float("%.6g" % a), adaptive=float("%.6g" % b), ratio=round(a / b, 5)))
for th, e, w in ((4.0, 13.0, 3.5), (18.0, 17.0, 5.0)):
    ep = float(rad.eprime(e, w, th))
    el = lambda q2, m2: rad.w_elastic(q2)
    a, b = rad.one_photon(e, ep, th, rad.MP ** 2, el, corrected=False)[0], direct(e, ep, th, rad.MP ** 2, el)
    out.append(dict(p="elastic", theta=th, E=e, W=w, M=0.938, code=float("%.6g" % a), adaptive=float("%.6g" % b), ratio=round(a / b, 5)))
for o in out:
    print(*o.values())
# convergence of the mass integral
for th, e, w in ((18.0, 19.5, 4.0), (6.0, 19.5, 5.0)):
    ep = float(rad.eprime(e, w, th))
    v = [rad.inelastic_exact(w12, e, ep, th, dm=0.1, n=n) for n in (24, 48, 96)]
    print("mass nodes 24/48/96:", [round(q / v[-1], 5) for q in v])
(ROOT / "results/check_integral.json").write_text(json.dumps(out, indent=0))
