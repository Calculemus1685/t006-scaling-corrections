"""Extra, not in METHOD.md: how large a mean slope do the uncorrected data allow if the fall may depend on x'? (A7: the boundary as a function of n)

Family A with p = b0 + b1 z + b2 z^2, z = x', best chi2 under the condition n_eff = target. Writes results/slope_limit.json.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize
import fit, forward, spectra as sp

TARGETS = (-0.1, 0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0)


def run(t):
    d, k, _, _ = S
    y, sig = d["raw"], fit.errors(d)
    keep = {}

    def cost(b):
        f = fit.solve(d, fit.matrices(k, "A", tuple(b), "xp"), y, sig)
        n = np.nanmean(fit.slope(fit.f2_of("A", tuple(b), "xp", f["a"]), d["x"], d["q2"]))
        keep[tuple(b)] = (f["chi2"], float(n))
        return f["chi2"] + ((n - t) / 0.003) ** 2
    s = t - 0.18
    r = minimize(cost, [s, 0, 0], method="Nelder-Mead", options=dict(initial_simplex=[[s, 0, 0], [s + .1, 0, 0], [s, .5, 0], [s, 0, .8]], xatol=2e-3, fatol=0.05, maxfev=300))
    c, n = keep[tuple(r.x)]
    return dict(target=t, n_eff=round(n, 4), chi2=round(c, 2), b=[round(float(v), 4) for v in r.x], finished=bool(r.success))


if __name__ == "__main__":
    S = forward.prepare("main")
    with ProcessPoolExecutor(10) as ex:
        res = list(ex.map(run, TARGETS[::-1]))[::-1]
    best = json.loads((sp.ROOT / "results/forward.json").read_text())["main"]
    for r in res:
        r["delta"] = round((r["chi2"] - best["assumptions"][0]["chi2"]) / best["s2"], 2)
        print(r)
    (sp.ROOT / "results/slope_limit.json").write_text(json.dumps(res, indent=0))
