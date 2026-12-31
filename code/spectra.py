"""Measured spectra as a function of beam energy and scattered energy at one angle: smooth fit times interpolated ratio data/fit.

Used for the gates (corrected data in, uncorrected data out) and for the provisional map.
"""
import csv
from pathlib import Path
import numpy as np
import radiation as rad

ROOT = Path(__file__).resolve().parent.parent
THICK = {6.0: 0.0269, 10.0: 0.0231, 15.0: 0.0195, 18.0: 0.0180, 20.6: 0.0170}      # after the scattering; SLAC-214 page 25
TBEFORE = 0.0126


def slac214(table):
    out = {}
    for r in csv.DictReader(open(ROOT / "data/slac214_hydrogen.csv")):
        if r["table"] == table:
            out.setdefault((float(r["E_GeV"]), float(r["theta_deg"])), []).append([float(r[k]) for k in ("W_GeV", "sigma_pb_per_GeV_sr", "stat")])
    return {k: np.array(v) for k, v in out.items()}


def damping(q2):
    return 1 - rad.w_elastic(q2)[1]


def threshold(w):
    return 1 - np.exp(-np.maximum(w - 1.073, 0) / 0.13)


class Smooth:
    """F2 = D(Q2) (1 + Q2/0.71)^-p sum a_i (1 - x')^i, i = 3..7, times the threshold factor."""

    def __init__(self, spectra, wmin=2.0, var="xp"):
        x, y, s, q = [], [], [], []
        self.var = var
        for (e, th), d in spectra.items():
            d = d[(d[:, 0] >= wmin) & (d[:, 1] > 0)]
            ep = rad.eprime(e, d[:, 0], th)
            q2, nu, _ = rad.kinematics(e, ep, th)
            f = d[:, 1] / rad.sigma_over_f2(e, ep, th)
            x += list(self.z(q2, nu, d[:, 0])); y += list(f); q += list(q2)
            s += list(np.hypot(0.03, d[:, 2] / d[:, 1]) * f)
        x, y, s, q = map(np.array, (x, y, s, q))
        best = None
        for p in np.arange(-0.3, 0.6, 0.01):
            a = (damping(q) * (1 + q / 0.71) ** -p)[:, None] * (1 - x[:, None]) ** np.arange(3, 8)
            c, *_ = np.linalg.lstsq(a / s[:, None], y / s, rcond=None)
            chi = (((a @ c - y) / s) ** 2).sum()
            if best is None or chi < best[0]:
                best = (chi, p, c)
        self.chi2, self.p, self.a = best
        self.n = len(y)

    def z(self, q2, nu, w):
        return q2 / (q2 + w * w) if self.var == "xp" else q2 / (2 * rad.MP * nu)

    def f2(self, q2, w):
        nu = (w * w - rad.MP ** 2 + q2) / (2 * rad.MP)
        x = self.z(q2, nu, w)
        return damping(q2) * (1 + q2 / 0.71) ** -self.p * sum(a * (1 - x) ** i for a, i in zip(self.a, range(3, 8))) * threshold(w)


class Interpolated:
    """sigma(Es, Ep) at one angle."""

    def __init__(self, smooth, spectra, theta, use_ratio=True):
        self.sm, self.th = smooth, theta
        self.sp = []
        if use_ratio:
            for (e, th), d in sorted(spectra.items()):
                if th != theta:
                    continue
                d = d[d[:, 0] > 1.085]
                ep = rad.eprime(e, d[:, 0], th)
                q2, _, _ = rad.kinematics(e, ep, th)
                g = d[:, 1] / rad.sigma_over_f2(e, ep, th) / smooth.f2(q2, d[:, 0])
                self.sp.append((e, d[:, 0], g))

    def __call__(self, es, ep):
        es, ep = np.broadcast_arrays(np.asarray(es, float), np.asarray(ep, float))
        q2, nu, w2 = rad.kinematics(es, ep, self.th)
        w = np.sqrt(np.maximum(w2, rad.WTH ** 2))
        base = self.sm.f2(q2, w) * rad.sigma_over_f2(es, ep, self.th)
        if not self.sp:
            return base
        g, l = [], []
        for e, ww, gg in self.sp:
            v = np.interp(w, ww, gg)
            ok = (w <= ww[-1] + 0.3) & (w >= ww[0] - 0.03)
            g.append(np.where(ok, v, np.nan))
            l.append(np.log(np.maximum(rad.kinematics(e, rad.eprime(e, w, self.th), self.th)[0], 1e-6)))
        g, l = np.array(g).reshape(len(self.sp), -1), np.array(l).reshape(len(self.sp), -1)
        lq = np.log(q2).ravel()
        out = np.ones(lq.size)
        lo, hi = np.full(lq.size, np.nan), np.full(lq.size, np.nan)
        llo, lhi = np.full(lq.size, -np.inf), np.full(lq.size, np.inf)
        for gk, lk in zip(g, l):
            ok = ~np.isnan(gk)
            a = ok & (lk <= lq) & (lk > llo)
            lo[a], llo[a] = gk[a], lk[a]
            b = ok & (lk > lq) & (lk < lhi)
            hi[b], lhi[b] = gk[b], lk[b]
        both = ~np.isnan(lo) & ~np.isnan(hi)
        t = np.where(both, (lq - llo) / np.where(both, lhi - llo, 1), 0)
        out = np.where(both, lo + (hi - lo) * t, np.where(np.isnan(lo), np.where(np.isnan(hi), 1.0, hi), lo))
        return base * out.reshape(base.shape)
