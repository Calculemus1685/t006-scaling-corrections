"""Phase 4: every ingredient of the correction varied, one at a time and in unfavourable combinations. Not in METHOD.md except where it names a variation.

For each variant: forward test (best assumption; smallest delta with n_eff >= 1 among the listed assumptions; delta of the best fit forced to n_eff = 1),
iterated unfolding from p = 0 and p = 4 (slope in x and x'), slope of the points with T <= 0.20. Usage: robust.py [variant ... | part/parts]; the variants are independent.
Each result is merged into results/robust.json as soon as it is there, so two calls may run side by side.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import csv, fcntl, json, sys, types
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize, nnls
import fit, kernel, radiation as rad, slopes, spectra as sp, unfold

V = dict(
    base={}, R_0=dict(r=0.0), R_05=dict(r=0.5), R_falling=dict(r=(0.5, 0.0)), R_rising=dict(r=(0.0, 0.5)),
    stein_form=dict(kern=dict(form="stein", full=False)), peaking_only=dict(kern=dict(full=False)), soft_limit_1=dict(kern=dict(frac=1.0)), soft_limit_01=dict(kern=dict(frac=0.1)),
    thickness_m10=dict(thick=0.9), thickness_p10=dict(thick=1.1), thickness_p25=dict(thick=1.25),
    form_factor_dipole=dict(form="dipole"), no_proton_radiation=dict(rt=False), tail_m10=dict(tail=0.9), tail_p10=dict(tail=1.1),
    radiated_part_m20=dict(hard=0.8), radiated_part_p20=dict(hard=1.2), radiated_part_m50=dict(hard=0.5), radiated_part_p50=dict(hard=1.5),
    tails_free=dict(prior=dict(tail=10.0, hard=10.0)), height_10pct=dict(prior=dict(height=0.10)), height_free=dict(prior=dict(height=1.0)), trend_free=dict(prior=dict(trend=0.05)),
    everything_free=dict(prior=dict(tail=10.0, hard=10.0, height=1.0, trend=0.05, low=3.0)),
    photon_limit_01=dict(limit=0.1), photon_limit_05=dict(limit=0.5), radiated_error_5=dict(prior=dict(hard=0.05)), radiated_error_20=dict(prior=dict(hard=0.20)), printed_errors=dict(printed=True),
    without_6=dict(drop=6.0), without_10=dict(drop=10.0), without_15=dict(drop=15.0), without_18=dict(drop=18.0), without_206=dict(drop=20.6),
    W_above_25=dict(wmin=2.5), Q2_above_2=dict(q2min=2.0), Eprime_above_4=dict(epmin=4.0),
    low_Q2_half=dict(low=0.5), low_Q2_double=dict(low=2.0), damping_simple=dict(damp=True),
    angle_formula_removed=dict(angle=-1), angle_formula_doubled=dict(angle=1),
    with_4deg=dict(four=1.0), with_4deg_m10=dict(four=0.9), with_4deg_p10=dict(four=1.1),
    steepest=dict(r=(0.5, 0.0), tail=0.9, hard=1.2, thick=1.1, low=2.0, angle=1), flattest=dict(r=(0.0, 0.5), tail=1.1, hard=0.8, thick=0.9, low=0.5, angle=-1),
    worst_up=dict(r=(0.5, 0.0), tail=0.9, hard=0.8, thick=0.9), worst_down=dict(r=(0.0, 0.5), tail=1.1, hard=1.2, thick=1.1),
)
simple = lambda q: q / (q + 0.25)


def subset(d, k, keep):
    new = np.cumsum(keep) - 1
    s = keep[k.idx]
    kk = types.SimpleNamespace(n=int(keep.sum()), idx=new[k.idx[s]], q2=k.q2[s], w=k.w[s], wt=k.wt[s], om=k.om[s], low=k.low[s])
    kk.sum = lambda values, sel=None: np.bincount(kk.idx, kk.wt * values * (1 if sel is None else sel), kk.n)
    dd = {q: v[keep] for q, v in d.items()}
    dd["spec"] = np.unique(dd["spec"], return_inverse=True)[1]
    return dd, kk


def setup(v):
    fit.PRIOR.update(v.get("prior", {}))
    fit.HARD = v.get("limit", 0.25)
    rad.FORM = v.get("form", rad.FORM)
    r = v.get("r", 0.18)
    d = kernel.points("four" not in v, big_r=r)
    f = v.get("thick", 1.0)
    d["tb"], d["ta"] = d["tb"] * f, d["ta"] * f
    d["tail"] = np.array([rad.elastic_tail(*p, rt=v.get("rt", True)) for p in kernel.args(d)]) * v.get("tail", 1.0)
    if "four" in v:
        d["raw"], d["stat"] = (d[q] * np.where(d["th"] == 4, v["four"], 1) for q in ("raw", "stat"))
    if "angle" in v:                                    # SLAC-214, page 74
        d["raw"] = d["raw"] * (1 + 0.0002 / np.sin(np.radians(d["th"])) ** 2 / (1 - d["xp"]) ** 2) ** v["angle"]
    if v.get("printed"):
        s = {(float(q["E_GeV"]), float(q["theta_deg"]), round(float(q["W_GeV"]), 3)): float(q["syst"]) for q in csv.DictReader(open(sp.ROOT / "data/slac214_hydrogen.csv")) if q["table"] == "raw"}
        d["stat"] = np.hypot(d["stat"], [s[float(a), float(b), round(float(c), 3)] for a, b, c in zip(d["e"], d["th"], d["w"])])
        fit.PRIOR.update(point=1e-5, tail=1e-5, hard=1e-5, height=1e-5, trend=1e-7)
    k = kernel.Kernel(kernel.args(d), r=r, **v.get("kern", {}))
    k.wt = k.wt * np.where(k.om > 0.25, v.get("hard", 1.0), 1.0) * np.where(k.q2 < 0.5, v.get("low", 1.0), 1.0)
    keep = (d["w"] >= v.get("wmin", 2.0)) & (d["ep"] >= v.get("epmin", 0.0)) & (d["th"] != v.get("drop", -1))
    return subset(d, k, keep)


class Fast:
    """fit.matrices for family A with everything that does not depend on the power computed once (same numbers, five times faster)."""

    def __init__(self, k, damp):
        self.k, self.damp, self.parts = k, damp, {}
        self.common = k.wt * (sp.damping(k.q2) if damp is None else damp(k.q2)) * sp.threshold(k.w)
        self.code, self.log = k.idx * 4 + 2 * (k.om > fit.HARD) + k.low, np.log(1 + k.q2 / 0.71)

    def __call__(self, kind, p, var):
        if kind != "A":
            return fit.matrices(self.k, kind, p, var, self.damp)
        if var not in self.parts:
            z = fit.zvar(var, self.k.q2, self.k.w)
            self.parts[var] = z, z * z, [self.common * (1 - z) ** i for i in range(3, 8)]
        z, zz, b = self.parts[var]
        m = np.zeros((4 * self.k.n, 5))
        for i in range(0, len(z), 8192):                      # blocks that fit into the cache
            c = slice(i, i + 8192)
            f = np.exp(-(p if np.isscalar(p) else p[0] + p[1] * z[c] + p[2] * zz[c]) * self.log[c])
            lo = self.code[c].min()
            for j, v in enumerate(b):
                t = np.bincount(self.code[c] - lo, f * v[c])
                m[lo:lo + len(t), j] += t
        m = m.reshape(self.k.n, 4, 5)
        return m[:, 0], m[:, 1], m[:, 2], m[:, 3]


def forward(d, k, damp):
    y, sig = d["raw"], fit.errors(d)
    mats = Fast(k, damp)
    for t in (("A", (0.1, -0.2, 0.4), "xp"), ("A", 1.5, "x")):
        assert all(np.allclose(a, b, rtol=1e-9, atol=0) for a, b in zip(mats(*t), fit.matrices(k, *t, damp)))

    def go(kind, p, var):
        f = fit.solve(d, mats(kind, p, var), y, sig)
        n = fit.slope(fit.f2_of(kind, p, var, f["a"], damp), d["x"], d["q2"])
        return f["chi2"], float(np.nanmean(n)), f
    res = [(*go("A", p, var), ("A", p, var)) for var in ("xp", "x") for p in fit.P_GRID] + [(*go("B", m, ""), ("B", m, "")) for m in fit.M_GRID]

    def free(target=None):
        s = 0.0 if target is None else target - 0.18
        cost = lambda b: (lambda g: g[0] + (0 if target is None else ((g[1] - target) / 0.003) ** 2))(go("A", tuple(b), "xp"))
        m = minimize(cost, [s, 0, 0], method="Nelder-Mead", options=dict(initial_simplex=[[s, 0, 0], [s + .1, 0, 0], [s, .4, 0], [s, 0, .7]], xatol=2e-3, fatol=0.03, maxfev=300))
        b = tuple(map(float, m.x))
        return (*go("A", b, "xp"), ("A", b, "xp"))
    best = free()
    res.append(best)
    res.sort(key=lambda t: t[0])
    dof = len(y) - 9
    s2 = max(1.0, res[0][0] / dof)
    delta = lambda t: (t[0] - res[0][0]) / s2
    far = [t for t in res if t[1] >= 1]
    one, half = free(1.0), free(0.5)
    p0 = next(t for t in res if t[3] == ("A", 0, "xp"))
    q = dict(points=len(y), chi2=round(res[0][0], 1), dof=dof, n_eff=round(res[0][1], 3), delta_falling=round(min(map(delta, far)), 0), delta_forced_1=round(delta(one), 0), n_forced_1=round(one[1], 3),
             delta_forced_05=round(delta(half), 0), n_forced_05=round(half[1], 3), delta_p0_xprime=round(delta(p0), 1))
    f = one[2]
    q["nuisances_forced_1"] = {a: [round(float(f[b].min()), 2), round(float(f[b].max()), 2)] for a, b in (("height", "heights"), ("elastic_tail", "tail"), ("radiated_part", "hard"))}
    q["trend_forced_1"], q["pull_forced_1"] = round(f["trend"], 4), round(float(np.abs(f["pulls_point"]).max()), 1)
    q_p0 = p0[2]["a"]
    return q, best, q_p0, [t[3][1:] for t in far if t[3][0] == "A" and np.isscalar(t[3][1])]


def shares(d, k, main, best, damp, falling):
    """T as in lowcorr.py: larger value of the best scaling and the best falling assumption, the latter with positive coefficients."""
    _, _, f, (kind, p, var) = best
    dm, km = subset(d, k, main)
    f2 = fit.f2_of(kind, p, var, f["a"], damp)(k.q2, k.w) * np.where(k.low, f["g"], 1)
    t = [(d["tail"] + k.sum(f2, k.om > 0.25)) / (d["tail"] + k.sum(f2))]
    cand = []
    for p, var in falling:
        lin, err = sum(fit.matrices(km, "A", p, var, damp)), np.hypot(fit.errors(dm), 0.05 * dm["raw"])
        norm = np.abs(lin).max(0)
        a, rn = nnls(lin / norm / err[:, None], (dm["raw"] - dm["tail"]) / err)
        g = fit.f2_of("A", p, var, a / norm, damp)
        if np.mean(fit.slope(g, dm["x"], dm["q2"])) >= 1:
            cand.append((rn, p, var, g))
    g = min(cand, key=lambda c: c[0])[3](k.q2, k.w)
    t.append((d["tail"] + k.sum(g, k.om > 0.25)) / (d["tail"] + k.sum(g)))
    return np.maximum(*t)


def run(name):
    v = V[name]
    d, k = setup(v)
    damp = simple if v.get("damp") else None
    main = d["q2"] >= v.get("q2min", 1.0)
    out, best, p0, falling = forward(*subset(d, k, main), damp)
    net = (d["raw"] - d["tail"]) / d["unit"]
    rel = np.hypot(np.hypot(d["stat"], fit.PRIOR["point"] * d["raw"]) / (d["raw"] - d["tail"]), 0.03)
    ok = np.all(net > 0)
    if not ok:
        out["negative_after_tail"] = int((net <= 0).sum())
        d, k = subset(d, k, net > 0)
        main = d["q2"] >= v.get("q2min", 1.0)
        rel, net = rel[net > 0], net[net > 0]
    runs = [unfold.iterate(d, k, unfold.free_fit(d["q2"], d["w"], net, rel * net, fixed=p)[0]) for p in (0, 4)]
    f2, (kind, p, var) = runs[0][0], best[3]
    smooth = fit.f2_of(kind, p, var, best[2]["a"], damp)
    out.update(rounds=[len(r[2]) for r in runs], converged=[bool(r[3]) for r in runs], start_worst=float("%.2g" % np.max(abs(runs[1][0] / f2 - 1))))
    w = runs[0][1](k.q2, k.w)
    cov = slopes.covariance(d, k.sum(w, k.om > fit.HARD) / k.sum(w))
    T = shares(d, k, main, best, damp, falling)
    for var in ("x", "xp"):
        a = slopes.common(d[var], d["q2"], f2, smooth, main, cov, var)
        b = slopes.common(d[var], d["q2"], f2, smooth, main & (T <= 0.20), cov, var)
        b4 = slopes.common(d[var], d["q2"], runs[1][0], smooth, main, cov, var)
        out["n_" + var] = [round(a["n"], 3), round(a["err"], 3)]
        out["n_from_p4_" + var] = round(b4["n"], 3)
        if b:
            u = b["w"] - a["w"]
            out["n_low_" + var] = [round(b["n"], 3), round(b["err"], 3), b["points"]]
            exact = np.log(fit.f2_of("A", 0, "xp", p0, damp)(d["q2"], d["w"]) / (sp.damping if damp is None else damp)(d["q2"]) / f2)       # a function of x' alone, same points and weights
            step = [b["w"] @ (b["y"] + exact), a["w"] @ (a["y"] + exact)]
            out["exact_xprime_" + var] = [round(float(q), 3) for q in step]
            out["excess_" + var] = [round(float(b["n"] - a["n"] - step[0] + step[1]), 3), round(float(np.sqrt(u @ cov @ u)), 3)]
            out["low_minus_all_sigma_" + var] = round(float((b["n"] - a["n"]) / np.sqrt(u @ cov @ u)), 1)
    out["n_T20"] = int((main & (T <= 0.2)).sum()); out["n_T_above_half"] = int((T > 0.5).sum())
    return name, out


if __name__ == "__main__":
    names, workers = sys.argv[1:] or list(V), 10
    if "/" in names[0]:
        i, of = map(int, names[0].split("/"))
        names, workers = list(V)[i - 1::of], 5
    path = sp.ROOT / "results/robust.json"
    with ProcessPoolExecutor(workers, max_tasks_per_child=1) as ex:
        for name, o in ex.map(run, names):
            with open(path, "a+") as fh:
                fcntl.flock(fh, fcntl.LOCK_EX)
                fh.seek(0)
                res = json.loads(fh.read() or "{}")
                res[name] = o
                fh.truncate(0)
                fh.write(json.dumps({q: res[q] for q in V if q in res}, indent=0))
            print("%-22s chi2 %6.1f/%d n_eff %.3f | falling %5.0f forced1 %5.0f forced.5 %5.0f p0 %5.1f | n x %s x' %s | T<.2 %s %s (%s, %s sigma) start %s %s T>.5 %d %s" % (
                name, o["chi2"], o["dof"], o["n_eff"], o["delta_falling"], o["delta_forced_1"], o["delta_forced_05"], o["delta_p0_xprime"], o["n_x"], o["n_xp"], o.get("n_low_x"), o.get("n_low_xp"),
                o.get("low_minus_all_sigma_x"), o.get("low_minus_all_sigma_xp"), o["start_worst"], o["rounds"], o["n_T_above_half"], "NEG %d" % o["negative_after_tail"] if "negative_after_tail" in o else ""), flush=True)
