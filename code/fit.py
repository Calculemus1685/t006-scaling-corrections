"""Fit of an assumed structure function to the UNCORRECTED cross-sections (METHOD.md, sections 3 and 5).

Model per point: height * [ elastic tail * (1 + e_s) + soft part + hard part * (1 + i_s) ], hard = photon above 0.25 GeV.
Nuisances: e_s 3%, i_s 10% and height 3% per spectrum, one free overall height, trend with E' 0.0042 per GeV, factor g = 1 +- 0.3 on F2 below W = 2.
"""
import numpy as np
import radiation as rad
import spectra as sp

HARD = 0.25
PRIOR = dict(tail=0.03, hard=0.10, height=0.03, trend=0.0042, low=0.30, point=0.015, overall=10.0)
P_GRID = (0, 0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4)
M_GRID = tuple(np.arange(0, 4.01, 0.5))


def zvar(var, q2, w):
    return q2 / (q2 + w * w) if var == "xp" else q2 / (q2 + w * w - rad.MP ** 2)


def basis(kind, power, var, q2, w, damp=None):
    """Five functions of (Q2, W) whose sum with free coefficients is F2, without g."""
    d = (sp.damping(q2) if damp is None else damp(q2)) * sp.threshold(w)
    if kind == "A":
        z = zvar(var, q2, w)
        d = d * (1 + q2 / 0.71) ** -(power if np.isscalar(power) else power[0] + power[1] * z + power[2] * z * z)
        return [d * (1 - z) ** i for i in range(3, 8)]
    d = d * (1 + q2 / 0.71) ** -power
    return [d * np.log(w / 2) ** i for i in range(5)]


def matrices(k, kind, power, var, damp=None):
    """Soft-high, soft-low, hard-high, hard-low (high and low: W above and below 2 GeV): each points x 5."""
    hard = k.om > HARD
    b = basis(kind, power, var, k.q2, k.w, damp)
    code = k.idx * 4 + 2 * hard + k.low
    m = np.stack([np.bincount(code, k.wt * v, 4 * k.n).reshape(k.n, 4) for v in b], -1)
    return m[:, 0], m[:, 1], m[:, 2], m[:, 3]


def solve(d, mats, y, sig, prior=None, iterations=60):
    """Least squares over 5 coefficients and nuisances by Gauss-Newton with step halving.

    The free overall height o multiplies everything. Written with b = o * a it stands at the elastic tail only, and the problem is almost linear:
    model = (1 + h_s + trend) * [ o * tail * (1 + e_s) + soft @ b + (1 + i_s) * hard @ b ]. The basis is made orthonormal first.
    """
    pr = dict(PRIOR, **(prior or {}))
    lin = sum(mats)
    _, rr = np.linalg.qr(lin / np.abs(lin).max(0) / sig[:, None])
    turn = np.linalg.inv(rr) / np.abs(lin).max(0)[:, None]                # a = turn @ c
    s_hi, s_lo, h_hi, h_lo = (m @ turn for m in mats)
    sc, ns, nx = d["spec"], d["spec"].max() + 1, 5
    one = np.eye(ns)[sc]
    de = d["ep"] - d["ep"].mean()
    prior_s = np.concatenate([[pr["low"], pr["overall"], pr["trend"]], np.full(ns, pr["height"]), np.full(ns, pr["tail"]), np.full(ns, pr["hard"])])

    def parts(t):
        c, (g, o, tr) = t[:nx], t[nx:nx + 3]
        h, e, i = t[nx + 3:].reshape(3, ns)
        soft, hard = s_hi + (1 + g) * s_lo, h_hi + (1 + g) * h_lo
        height, tail, hc = 1 + tr * de + h[sc], d["tail"] * (1 + e[sc]), hard @ c
        return c, o, i[sc], soft, hard, height, tail, hc, (1 + o) * tail + soft @ c + (1 + i[sc]) * hc

    def cost(t):
        q = parts(t)
        r = np.concatenate([(y - q[5] * q[8]) / sig, -t[nx:] / prior_s])
        return r @ r, r, q
    t = np.concatenate([np.linalg.lstsq((lin @ turn) / sig[:, None], (y - d["tail"]) / sig, rcond=None)[0], np.zeros(3 + 3 * ns)])
    chi, r, q = cost(t)
    ok = False
    for _ in range(iterations):
        c, o, i, soft, hard, height, tail, hc, body = q
        j = np.column_stack([height[:, None] * (soft + (1 + i)[:, None] * hard), height * (s_lo @ c + (1 + i) * (h_lo @ c)), height * tail, body * de,
                             body[:, None] * one, (height * (1 + o) * d["tail"])[:, None] * one, (height * hc)[:, None] * one]) / sig[:, None]
        m = j.T @ j
        m[np.arange(nx, len(t)), np.arange(nx, len(t))] += 1 / prior_s ** 2
        grad = j.T @ r[:len(y)]
        grad[nx:] += r[len(y):] / prior_s
        w = 1 / np.sqrt(np.diag(m))
        step = w * np.linalg.solve(m * np.outer(w, w), w * grad)
        for f in 0.5 ** np.arange(25):
            new = cost(t + f * step)
            if new[0] <= chi:
                break
        else:
            ok = grad @ step < 1e-3
            break
        gain, t = chi - new[0], t + f * step
        chi, r, q = new
        if gain < 1e-6 and grad @ step < 1e-3:
            ok = True
            break
    o = 1 + t[nx + 1]
    model = q[5] * q[8]
    return dict(chi2=float(chi), a=turn @ t[:nx] / o, g=float(1 + t[nx]), overall=float(o), trend=float(t[nx + 2]), heights=t[nx + 3:nx + 3 + ns], tail=t[nx + 3 + ns:nx + 3 + 2 * ns],
                hard=t[nx + 3 + 2 * ns:], model=model, ok=bool(ok), pulls_point=(y - model) / sig)


def f2_of(kind, power, var, a, damp=None):
    return lambda q2, w: sum(c * b for c, b in zip(a, basis(kind, power, var, q2, w, damp)))


def slope(f2, x, q2, h=0.02):
    """-d ln F2 / d ln Q2 at fixed x."""
    f = [f2(q, np.sqrt(rad.MP ** 2 + q * (1 / x - 1))) for q in (q2 * np.exp(-h), q2 * np.exp(h))]
    return -np.log(np.where(f[1] / f[0] > 0, f[1] / f[0], np.nan)) / (2 * h)


def errors(d):
    return np.hypot(d["stat"], PRIOR["point"] * d["raw"])
