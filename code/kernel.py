"""The radiated cross-section as a linear operator on F2: for each measured point a list of (Q2, W, weight, photon energy).

Sum of weight * F2(Q2, W) = `radiate_miller` + `full_minus_peaking` (or Stein's form, or peaking only) of radiation.py. Any assumption can
then be radiated by one sum. Nodes of the angular integral are merged in cells of 0.04 in ln Q2 at equal final mass, at their weighted mean.
"""
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import csv
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gamma
import radiation as rad
import spectra as sp

WSPLIT = 2.0
CELL = 0.04


def ratio(r, q2):
    """R = sigma_L/sigma_T: a number, or (value at Q2 <= 0.5, value at Q2 >= 15) linear in ln Q2 between."""
    return r if np.isscalar(r) else r[0] + (r[1] - r[0]) * np.clip(np.log(q2 / 0.5) / np.log(30), 0, 1)


def one(e, ep, theta, tb, ta, r=0.18, form="miller", full=True, n=24, dm=0.02, frac=1 / 3):
    q2, w, wt, om = [], [], [], []

    def add(a, b, weight, photon):
        q, _, m2 = rad.kinematics(a, b, theta)
        q2.append(q); w.append(np.sqrt(np.maximum(m2, rad.WTH ** 2))); wt.append(weight * rad.sigma_over_f2(a, b, theta, ratio(r, q))); om.append(photon)
    nodes = []
    ones = lambda a, b: np.ones(np.broadcast(a, b).shape)
    if form == "miller":
        rad.radiate_miller(ones, e, ep, theta, tb, ta, nodes=nodes, frac=frac)
    else:
        rad.radiate(ones, e, ep, theta, tb, ta, nodes=nodes)
    for a, b, weight, photon in nodes:
        add(a, b, weight, photon)
    q0, _, w2 = rad.kinematics(e, ep, theta)
    wmax = np.sqrt(w2)
    if full and wmax - dm > rad.WTH + 1e-3:
        s = rad.s2(theta)
        eta, etap = 1 + 2 * e * s / rad.MP, 1 / (1 - 2 * ep * s / rad.MP)
        x, g = leggauss(n)
        edges = [dm, wmax - rad.WTH] if wmax - dm <= WSPLIT + 1e-3 else [dm, wmax - WSPLIT, wmax - rad.WTH]
        k, dmass = [], []
        for lo, hi in zip(np.log(edges[:-1]), np.log(edges[1:])):
            kk = np.exp((lo + hi) / 2 + (hi - lo) / 2 * x)
            k.append(kk); dmass.append(g * (hi - lo) / 2 * kk)
        m, dmass = wmax - np.concatenate(k), np.concatenate(dmass)

        def w12(q, m2):
            nu = (m2 - rad.MP ** 2 + q) / (2 * rad.MP)
            return (1 + nu ** 2 / q) / (1 + ratio(r, q)) / nu, 1 / nu
        shape = lambda v: 1 - 1.2 * v + 0.7 * v * v
        half = rad.B * rad.t_equiv(q0)
        el = (m ** 2 - rad.MP ** 2) / (2 * rad.MP)
        ws, wp = e - (ep + el) * etap, (e - el) / eta - ep
        bt = rad.B * (ta + tb)
        soft = (np.minimum(frac * e, ws) / e) ** (half + rad.B * tb) * (np.minimum(frac * ep, wp) / ep) ** (half + rad.B * ta)
        vert = (1 + 2 * rad.ALPHA / np.pi * (13 / 12 * np.log(q0 / rad.ME ** 2) - 14 / 9)) / gamma(1 + bt)
        c = soft * vert * dmass
        q, o, each = rad.one_photon(e, ep, theta, m ** 2, w12, corrected=False, nodes=True)
        each = each * (c * m / rad.MP)[:, None]
        cell = np.floor(np.log(q) / CELL).astype(int)
        for i in range(len(m)):
            u, inv = np.unique(cell[i], return_inverse=True)
            tot = np.bincount(inv, each[i])
            ok = tot > 0
            q2.append(np.exp(np.bincount(inv, each[i] * np.log(q[i]))[ok] / tot[ok]))
            w.append(np.full(ok.sum(), m[i])); wt.append(tot[ok]); om.append(np.bincount(inv, each[i] * o[i])[ok] / tot[ok])
        add(e - ws, np.full(m.size, ep), -c * half * shape(ws / e) / ws * m / rad.MP * etap, ws)
        add(np.full(m.size, e), ep + wp, -c * half * shape(wp / (ep + wp)) / wp * m / rad.MP / eta, wp)
    return tuple(np.concatenate(v) for v in (q2, w, wt, om))


def _job(p, kw):
    return one(*p, **kw)


class Kernel:
    """All points together. apply(f2) -> radiated inelastic cross-section, and the part with a photon above each energy in `cuts`."""

    def __init__(self, points, pool=None, **kw):
        res = list((pool.map if pool else map)(partial(_job, kw=kw), points))
        self.n = len(res)
        self.idx = np.concatenate([np.full(len(r[0]), i) for i, r in enumerate(res)])
        self.q2, self.w, self.wt, self.om = (np.concatenate([r[j] for r in res]) for j in range(4))
        self.low = self.w < WSPLIT

    def sum(self, values, sel=None):
        v = self.wt * values
        if sel is not None:
            v = np.where(sel, v, 0.0)
        return np.bincount(self.idx, v, self.n)


def points(main_only=True, q2min=0.0, big_r=0.18):
    """Uncorrected points with W >= 2: dict of arrays. The 4-degree data (SLAC-PUB-1528) are added with main_only=False."""
    rows = []
    for (e, th), d in sorted(sp.slac214("raw").items(), key=lambda k: (k[0][1], k[0][0])):
        for w, s, st in d:
            if w >= 2:
                rows.append((e, th, w, s, st, sp.TBEFORE, sp.THICK[th]))
    if not main_only:
        for r in csv.DictReader(open(sp.ROOT / "data/stein_table14_hydrogen.csv")):
            if float(r["W_GeV"]) >= 2:
                rows.append((float(r["E_GeV"]), 4.0, float(r["W_GeV"]), 1e6 * float(r["raw"]), 1e6 * float(r["raw_err"]), 0.005459, 0.011129))
    a = np.array(rows).T
    d = dict(zip(("e", "th", "w", "raw", "stat", "tb", "ta"), a))
    d["ep"] = rad.eprime(d["e"], d["w"], d["th"])
    d["q2"], d["nu"], _ = rad.kinematics(d["e"], d["ep"], d["th"])
    d["x"] = d["q2"] / (2 * rad.MP * d["nu"]); d["xp"] = d["q2"] / (d["q2"] + d["w"] ** 2)
    d["tail"] = np.array([rad.elastic_tail(*p) for p in args(d)])
    keep = d["q2"] >= q2min
    d = {k: v[keep] for k, v in d.items()}
    d["spec"] = np.unique(np.stack([d["th"], d["e"]]), axis=1, return_inverse=True)[1].ravel()
    d["unit"] = rad.sigma_over_f2(d["e"], d["ep"], d["th"], ratio(big_r, d["q2"]))
    return d


def args(d):
    return [tuple(map(float, t)) for t in zip(d["e"], d["ep"], d["th"], d["tb"], d["ta"])]


if __name__ == "__main__":                      # the operator against the functions it replaces
    import json, time
    d = points(False)
    pick = np.arange(0, len(d["e"]), 6)
    t = time.time()
    with ProcessPoolExecutor(10) as ex:
        k = Kernel(args(d), ex)
    print("points", len(d["e"]), "nodes", len(k.q2), "seconds %.1f" % (time.time() - t))
    out = []
    for p in (0, 1, 2, 4):
        f2 = lambda q, w: sp.damping(q) * (1 + q / 0.71) ** -p * (1 - q / (q + w * w)) ** 3 * sp.threshold(w)
        v = k.sum(f2(k.q2, k.w))
        for i in pick:
            a = args(d)[i]
            sig = lambda es, ep: f2(rad.kinematics(es, ep, a[2])[0], np.sqrt(np.maximum(rad.kinematics(es, ep, a[2])[2], rad.WTH ** 2))) * rad.sigma_over_f2(es, ep, a[2])
            ref = rad.radiate_miller(sig, *a) + rad.full_minus_peaking(f2, *a, n=80)
            out.append(dict(p=p, point=int(i), ratio=v[i] / ref))
    worst = {p: float(max(abs(o["ratio"] - 1) for o in out if o["p"] == p)) for p in (0, 1, 2, 4)}
    print("largest deviation of the operator:", worst)
    print("points per spectrum", np.bincount(d["spec"]), "Q2>=1:", int((d["q2"] >= 1).sum()))
    (sp.ROOT / "results/kernel.json").write_text(json.dumps(dict(largest_deviation=worst, n_compared=len(out), nodes=len(k.q2)), indent=1))
