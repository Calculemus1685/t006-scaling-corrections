"""Forward test (METHOD.md, section 5): assumed structure functions, radiated, against the UNCORRECTED cross-sections of SLAC-214.

Usage: forward.py [variant ...]; without arguments all variants. Writes results/forward.json.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize, minimize_scalar
import fit, kernel, radiation as rad, spectra as sp

VARIANTS = dict(main={}, all_Q2=dict(q2min=0.0), with_4deg=dict(q2min=0.0, main_only=False), peaking=dict(kern=dict(full=False)),
                damping_simple=dict(damp=True), height_3pct=dict(prior=dict(overall=0.03)), g_free=dict(prior=dict(low=3.0)))
simple = lambda q: q / (q + 0.25)


def prepare(name):
    v = VARIANTS[name]
    d = kernel.points(v.get("main_only", True), v.get("q2min", 1.0))
    with ProcessPoolExecutor(10) as ex:
        k = kernel.Kernel(kernel.args(d), ex, **v.get("kern", {}))
    return d, k, simple if v.get("damp") else None, v.get("prior")


def run(name, key):
    d, k, damp, prior = SETUP[name]
    kind, power, var = key
    y, sig = d["raw"], fit.errors(d)
    go = lambda p: fit.solve(d, fit.matrices(k, kind, p, var, damp), y, sig, prior)
    if power == "free":
        r = minimize_scalar(lambda p: go(p)["chi2"], bounds=(-1, 4.5), method="bounded", options=dict(xatol=1e-3))
        power = float(r.x)
    elif power == "z":
        r = minimize(lambda b: go(b)["chi2"], [0.0, 0.0, 0.0], method="Nelder-Mead", options=dict(initial_simplex=[[0, 0, 0], [.1, 0, 0], [0, .3, 0], [0, 0, .5]], xatol=2e-3, fatol=0.01, maxfev=250))
        power = tuple(map(float, r.x))
    f = go(power)
    f2 = fit.f2_of(kind, power, var, f["a"], damp)
    main = d["q2"] >= 1
    n = fit.slope(f2, d["x"][main], d["q2"][main])
    return dict(kind=kind, power=power, label=str(key[1]), var=var, chi2=round(f["chi2"], 2), n_eff=round(float(np.nanmean(n)), 3), n_undefined=int(np.isnan(n).sum()), converged=f["ok"], g=round(f["g"], 3),
                overall=round(f["overall"], 3), trend=round(f["trend"], 5), negative=int((f2(d["q2"], d["w"]) * np.sign(f["overall"]) <= 0).sum()), a=[float(v) for v in f["a"]],
                worst_pulls=sorted([[round(float(p), 1), float(d["e"][i]), float(d["th"][i]), float(d["w"][i])] for i, p in enumerate(f["pulls_point"])], key=lambda t: -abs(t[0]))[:4])


def main():
    global SETUP
    names = sys.argv[1:] or list(VARIANTS)
    SETUP = {n: prepare(n) for n in names}
    keys = [("A", p, v) for v in ("xp", "x") for p in fit.P_GRID + ("free", "z")] + [("B", m, "") for m in fit.M_GRID]
    jobs = sorted([(n, k) for n in names for k in keys], key=lambda j: {"z": 0, "free": 1}.get(j[1][1], 2))
    with ProcessPoolExecutor(10) as ex:
        got = list(ex.map(run, *zip(*jobs)))
    path = sp.ROOT / "results/forward.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for name in names:
        d = SETUP[name][0]
        res = sorted([g for (n, _), g in zip(jobs, got) if n == name], key=lambda g: g["chi2"])
        best = res[0]["chi2"]; dof = len(d["raw"]) - 6 - (3 if res[0]["label"] == "z" else 0)
        s2 = max(1.0, best / dof)
        for r in res:
            r["delta"] = round((r["chi2"] - best) / s2, 2)
            r["verdict"] = "excluded" if r["delta"] >= 25 else "allowed" if r["delta"] < 9 else "disfavoured"
            r["class"] = "clearly non-scaling" if r["n_eff"] >= 1 else "scaling" if abs(r["n_eff"]) <= 0.25 else "intermediate"
        out[name] = dict(points=len(d["raw"]), points_main_region=int((d["q2"] >= 1).sum()), dof=dof, s2=round(s2, 3), assumptions=res)
        print("==", name, "points", len(d["raw"]), "best chi2 %.1f / %d" % (best, dof))
        for r in res if name == "main" else res[:6] + [r for r in res if r["class"] == "clearly non-scaling"][:2]:
            print("  %s %-5s %-2s n_eff %5.2f chi2 %8.1f delta %8.1f %-11s %-19s g %.2f o %.2f neg %d %s" % (r["kind"], r["label"], r["var"], r["n_eff"], r["chi2"], r["delta"], r["verdict"], r["class"], r["g"], r["overall"], r["negative"], "" if r["converged"] else "NOT CONVERGED"),
                  np.round(r["power"], 3) if r["label"] in ("free", "z") else "", r["worst_pulls"][0] if name == "main" else "")
    path.write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
