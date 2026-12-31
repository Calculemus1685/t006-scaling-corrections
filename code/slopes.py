"""Slope n = -d ln F2 / d ln Q2 at fixed x: one common value with a free height per bin (METHOD.md, section 1).

Within a bin the values are moved to the mean x with a smooth function at fixed Q2; the slope itself is not touched by that.
"""
import numpy as np
import radiation as rad

EDGES = (0.06, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85)


def scaling_variable(q2, w, var="x"):
    """x, xp, xi (Nachtmann), or a number s: Q2 / (2 M nu + s); s = 0 is x, s = M^2 is x'."""
    two = w * w - rad.MP ** 2 + q2
    if var == "xi":
        x = q2 / two
        return 2 * x / (1 + np.sqrt(1 + 4 * x * x * rad.MP ** 2 / q2))
    return q2 / (two + {"x": 0.0, "xp": rad.MP ** 2}.get(var, var))


def w_of(x, q2, var="x"):
    if var == "xi":
        return w_of(x / (1 - rad.MP ** 2 * x * x / q2), q2)
    if var not in ("x", "xp"):
        return np.sqrt(rad.MP ** 2 + q2 / x - var - q2)
    return np.sqrt(rad.MP ** 2 + q2 * (1 / x - 1)) if var == "x" else np.sqrt(q2 * (1 / x - 1))


def prepare(z, q2, f2, smooth, sel, var="x"):
    """Bins with a factor 1.5 in Q2: bin index per point (-1 = unused) and ln F2 moved to the mean of the bin."""
    b = np.full(len(z), -1)
    y = np.log(np.maximum(f2, 1e-12))
    for i, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        s = sel & (z >= lo) & (z < hi) & (f2 > 0)
        if s.sum() >= 2 and q2[s].max() / q2[s].min() >= 1.5:
            b[s] = i
            zc = z[s].mean()
            y[s] += np.log(smooth(q2[s], w_of(zc, q2[s], var)) / smooth(q2[s], w_of(z[s], q2[s], var)))
    return b, y


def weights(b, q2, cov, only=None):
    """Linear estimator of n: n = weights @ y."""
    u = b >= 0 if only is None else b == only
    out = np.zeros(len(b))
    if u.sum() < 2:
        return None
    bins = np.unique(b[u])
    a = np.column_stack([-np.log(q2[u])] + [(b[u] == i).astype(float) for i in bins])
    ci = np.linalg.inv(cov[np.ix_(u, u)])
    out[u] = np.linalg.solve(a.T @ ci @ a, a.T @ ci)[0]
    return out


def common(z, q2, f2, smooth, sel, cov, var="x", detail=False):
    b, y = prepare(z, q2, f2, smooth, sel, var)
    w = weights(b, q2, cov)
    if w is None:
        return None
    out = dict(n=float(w @ y), err=float(np.sqrt(w @ cov @ w)), points=int((b >= 0).sum()), bins=[EDGES[i] for i in np.unique(b[b >= 0])], w=w, y=y)
    if detail:
        u = b >= 0
        a = np.column_stack([-np.log(q2[u])] + [(b[u] == i).astype(float) for i in np.unique(b[u])])
        ci = np.linalg.inv(cov[np.ix_(u, u)])
        r = y[u] - a @ np.linalg.solve(a.T @ ci @ a, a.T @ ci @ y[u])
        out.update(chi2=float(r @ ci @ r), dof=int(u.sum() - a.shape[1]), per_bin=[])
        for i in np.unique(b[u]):
            wi = weights(b, q2, cov, i)
            s = b == i
            out["per_bin"].append(dict(lo=EDGES[i], hi=EDGES[i + 1], z=round(float(z[s].mean()), 3), points=int(s.sum()), Q2=[round(float(q2[s].min()), 2), round(float(q2[s].max()), 2)], n=round(float(wi @ y), 3), err=round(float(np.sqrt(wi @ cov @ wi)), 3)))
    return out


def covariance(d, hard_share, mult=None):
    """Of ln F2 of the corrected points; errors of METHOD section 3. hard_share: radiated part (photon above 0.25 GeV) of the inelastic cross-section."""
    from fit import PRIOR as P
    up = d["raw"] / (d["raw"] - d["tail"])
    same = (d["spec"][:, None] == d["spec"][None]).astype(float)
    ln = lambda v: np.outer(v, v)
    de = d["ep"] - d["ep"].mean()
    return (np.diag((np.hypot(d["stat"] / d["raw"], P["point"]) * up) ** 2) + same * (ln(P["tail"] * d["tail"] / d["raw"] * up) + ln(P["hard"] * hard_share) + ln(P["height"] * up)) + ln(P["trend"] * de * up))


def elastic_slope(q2, h=0.02):
    w = lambda q: rad.w_elastic(q)[1]
    return -(np.log(w(q2 * np.exp(h))) - np.log(w(q2 * np.exp(-h)))) / (2 * h)
