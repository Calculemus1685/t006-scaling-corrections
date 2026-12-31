"""After the first review, not in METHOD.md: (1) does the allowed range of the mean slope depend on the family of functions? (2) what do the limits 9 and 25 mean in simulated data?

(1) F2 = D(Q2) g(W) sum_i a_i (1-z)^i (1 + Q2/s)^-p(z), profile of chi2 over the mean slope for several choices of D, z, s, the number of terms and the degree of p(z).
(2) simulated uncorrected data, drawn as in forward_power.py, with the truth at the best fit and with a truth of mean slope 1.
Usage: families.py profile -> results/families.json; families.py best | one -> results/simulated_best.json, results/simulated_one.json (independent, may run side by side).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize
import fit, kernel, spectra as sp

flat = lambda q: np.minimum(sp.damping(q) / sp.damping(1.0), 1.0)          # constant above 1 GeV2: p = 0 then scales exactly in the region used
simple = lambda q: q / (q + 0.25)
FAM = dict(base={}, power_linear=dict(deg=1), power_cubic=dict(deg=3), four_terms=dict(terms=4), six_terms=dict(terms=6), damping_simple=dict(damp=simple), damping_flat=dict(damp=flat),
           scale_02=dict(s=0.2), scale_3=dict(s=3.0), scale_3_flat=dict(s=3.0, damp=flat), shape_in_x=dict(var="x"), shape_in_x_flat=dict(var="x", damp=flat), shape_in_x_cubic_six=dict(var="x", deg=3, terms=6), cubic_six_terms=dict(deg=3, terms=6))
TARGETS = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.75, 1.0)


class Family:
    def __init__(self, k, d, damp=sp.damping, var="xp", s=0.71, terms=5, deg=2):
        self.damp, self.var, self.s, self.terms, self.deg, self.d, self.n = damp, var, s, terms, deg, d, k.n
        o = np.argsort(k.idx, kind="stable")
        q2, w = k.q2[o], k.w[o]
        z = fit.zvar(var, q2, w)
        c = k.wt[o] * damp(q2) * sp.threshold(w)
        self.b = np.stack([c * (1 - z) ** i for i in range(3, 3 + terms)])
        self.z, self.log, self.code = z, np.log(1 + q2 / s), k.idx[o] * 4 + 2 * (k.om[o] > fit.HARD) + k.low[o]

    def power(self, b, z):
        return sum(v * z ** i for i, v in enumerate(b))

    def mats(self, b):
        f = np.exp(-self.power(b, self.z) * self.log)
        m = np.stack([np.bincount(self.code, f * v, 4 * self.n) for v in self.b], -1).reshape(self.n, 4, self.terms)
        return m[:, 0], m[:, 1], m[:, 2], m[:, 3]

    def f2(self, b, a):
        def g(q2, w):
            z = fit.zvar(self.var, q2, w)
            return self.damp(q2) * sp.threshold(w) * (1 + q2 / self.s) ** -self.power(b, z) * sum(c * (1 - z) ** (i + 3) for i, c in enumerate(a))
        return g

    def slope(self, b, a):
        return float(np.nanmean(fit.slope(self.f2(b, a), self.d["x"], self.d["q2"])))


def solve(d, mats, y, sig, terms):
    """fit.solve is written for five coefficients; for four or six the sums are the same with another width."""
    if terms == 5:
        return fit.solve(d, mats, y, sig)
    src = SOLVE[terms]
    return src(d, mats, y, sig)


def _variant(nx):                                             # fit.solve with nx coefficients, from its own source, so that both stay the same program
    import inspect
    code = inspect.getsource(fit.solve).replace('d["spec"].max() + 1, 5', 'd["spec"].max() + 1, %d' % nx)
    assert "+ 1, %d\n" % nx in code
    space = dict(vars(fit)); exec(code, space)
    return space["solve"]


SOLVE = {4: _variant(4), 6: _variant(6)}


def search(fam, y, sig, start, target=None, step=(0.1, 0.5, 0.8, 0.8), maxfev=400, again=True):
    keep = {}

    def cost(b):
        r = solve(fam.d, fam.mats(b), y, sig, fam.terms)
        n = fam.slope(b, r["a"])
        keep[tuple(b)] = r["chi2"], n
        v = r["chi2"] + (0 if target is None else ((n - target) / 0.003) ** 2)
        return v if np.isfinite(v) else 1e9
    s = np.array(start, float)
    simplex = np.vstack([s] + [s + step[i] * np.eye(len(s))[i] for i in range(len(s))])
    r = minimize(cost, s, method="Nelder-Mead", options=dict(initial_simplex=simplex, xatol=2e-3, fatol=0.03, maxfev=maxfev, maxiter=maxfev))
    if again:
        r = minimize(cost, r.x, method="Nelder-Mead", options=dict(initial_simplex=np.vstack([r.x] + [r.x + 0.3 * step[i] * np.eye(len(s))[i] for i in range(len(s))]), xatol=2e-3, fatol=0.02, maxfev=maxfev, maxiter=maxfev))
    return (*keep[tuple(r.x)], [float(v) for v in r.x], bool(r.success))


def setup():
    global D, K, SIG
    D = kernel.points(q2min=1.0)
    with ProcessPoolExecutor(10) as ex:
        K = kernel.Kernel(kernel.args(D), ex)
    SIG = fit.errors(D)


def first(name):
    fam = Family(K, D, **FAM[name])
    n0 = fam.deg + 1
    y = D["raw"]
    best = min((search(fam, y, SIG, s[:n0]) for s in ([0.0, 0, 0, 0], [0.014, -0.14, 0.45, 0])), key=lambda t: t[0])
    zero = solve(D, fam.mats([0.0] * n0), y, SIG, fam.terms)
    return name, dict(best=best, p0=[zero["chi2"], fam.slope([0.0] * n0, zero["a"])], profile=[])


def side(arg):                                                # outwards from the best fit, each start from the neighbour
    name, best, targets = arg
    fam = Family(K, D, **FAM[name])
    s, last, out = best[2], best[1], []
    for t in targets:
        a = search(fam, D["raw"], SIG, np.array(s) + np.r_[t - last, np.zeros(fam.deg)], t)
        out.append(dict(target=t, chi2=a[0], n=a[1], b=a[2], finished=a[3])); s, last = a[2], t
    return name, out


def simulate(arg):
    label, b, seed = arg
    fam = Family(K, D)
    r = fit.solve(D, fam.mats(b), D["raw"], SIG, dict(overall=0.03))         # height of the truth limited: with a free one the function of slope 1 turns negative
    a, n_true = r["a"], fam.slope(b, r["a"])
    rng = np.random.default_rng([int(100 * n_true), seed])
    ns, pr, sc = D["spec"].max() + 1, fit.PRIOR, D["spec"]
    sh, sl, hh, hl = fam.mats(b)
    g = 1 + pr["low"] * rng.normal()
    mu = (1 + pr["trend"] * rng.normal() * (D["ep"] - D["ep"].mean()) + pr["height"] * rng.normal(size=ns)[sc]) * (
        D["tail"] * (1 + pr["tail"] * rng.normal(size=ns)[sc]) + (sh + g * sl) @ a + (1 + pr["hard"] * rng.normal(size=ns)[sc]) * ((hh + g * hl) @ a))
    if (mu <= 0).any():
        raise ValueError("%s, set %d: simulated cross-section not positive" % (label, seed))
    sig = np.hypot(D["stat"] / D["raw"] * np.sqrt(D["raw"] / mu) * mu, pr["point"] * mu)
    y = mu + sig * rng.normal(size=len(mu))
    free = search(fam, y, sig, b, maxfev=220, again=False)
    held = search(fam, y, sig, b, n_true, maxfev=220, again=False)
    chi = min(free[0], held[0])
    return label, n_true, chi, free[1], (held[0] - chi) / max(1.0, chi / 132)


def crossing(p, best, s2, level, low):
    """Mean slope at which the loss passes the level, linear in the square root of the loss."""
    pts = sorted([(r["n"], np.sqrt(max(r["chi2"] - best, 0) / s2)) for r in p])
    lv = np.sqrt(level)
    i = min(range(len(pts)), key=lambda j: pts[j][1])
    seq = pts[:i + 1][::-1] if low else pts[i:]
    for (n0, d0), (n1, d1) in zip(seq[:-1], seq[1:]):
        if d0 < lv <= d1:
            return round(float(n0 + (n1 - n0) * (lv - d0) / (d1 - d0)), 3)
    return None


def run_profile():
    setup()
    with ProcessPoolExecutor(10) as ex:
        res = dict(ex.map(first, sorted(FAM, key=lambda n: -len(FAM[n]))))
        jobs = [(n, r["best"], ts) for n, r in res.items() for ts in (sorted(t for t in TARGETS if t <= r["best"][1])[::-1], sorted(t for t in TARGETS if t > r["best"][1]))]
        for n, p in ex.map(side, sorted(jobs, key=lambda j: -len(j[2]) * len(j[1][2]))):
            res[n]["profile"] = sorted(res[n]["profile"] + p, key=lambda r: r["target"])
    res = {n: res[n] for n in FAM}
    ref = min(min([r["best"][0]] + [q["chi2"] for q in r["profile"]]) for r in res.values())
    s2 = json.loads((sp.ROOT / "results/forward.json").read_text())["main"]["s2"]
    out = {}
    for name, r in res.items():
        own = min([r["best"][0]] + [q["chi2"] for q in r["profile"]])
        out[name] = row = dict(chi2=round(own, 2), n_best=round(r["best"][1], 3), p0_chi2=round(r["p0"][0], 2), p0_n=round(r["p0"][1], 3), own_range=[crossing(r["profile"], own, s2, 9, v) for v in (True, False)], common_range=[crossing(r["profile"], ref, s2, 9, v) for v in (True, False)],
                               delta={str(q["target"]): round((q["chi2"] - own) / s2, 1) for q in r["profile"]}, unfinished=[q["target"] for q in r["profile"] if not q["finished"]], profile=r["profile"])
        print("%-22s chi2 %.1f n %.3f | p=0: chi2 %.1f n %.3f | allowed (own best) %s (best of all) %s |" % (name, own, row["n_best"], *r["p0"], row["own_range"], row["common_range"]), row["delta"], row["unfinished"])
    (sp.ROOT / "results/families.json").write_text(json.dumps(out, indent=0))


def run_simulation(label, sets=100, workers=5):
    setup()
    b = (json.loads((sp.ROOT / "results/forward.json").read_text())["main"]["assumptions"][0]["power"] if label == "best" else
         next(r for r in json.loads((sp.ROOT / "results/slope_limit.json").read_text()) if r["target"] == 1.0)["b"])
    with ProcessPoolExecutor(workers) as ex:
        g = list(ex.map(simulate, [(label, b, s) for s in range(sets)]))
    v, n = np.array([q[4] for q in g]), np.array([q[3] for q in g])
    out = dict(true_n=round(g[0][1], 3), sets=sets, median_chi2=round(float(np.median([q[2] for q in g])), 1), delta_median=round(float(np.median(v)), 2), delta_95=round(float(np.percentile(v, 95)), 2), delta_max=round(float(v.max()), 2),
               above_4=int((v > 4).sum()), above_9=int((v >= 9).sum()), n_mean=round(float(n.mean()), 3), n_sd=round(float(n.std(ddof=1)), 3))
    print(label, out)
    (sp.ROOT / ("results/simulated_%s.json" % label)).write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    t = time.time()
    for what in sys.argv[1:] or ["profile", "best", "one"]:
        run_profile() if what == "profile" else run_simulation(what)
        print("seconds %.0f" % (time.time() - t))
