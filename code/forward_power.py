"""Power check of the forward test on simulated uncorrected data (METHOD.md, section 5). Run and stored BEFORE the test on the data.

Truth: x' dependence fitted to the published CORRECTED data with p fixed to 0 or 1, so nothing is learned here about the uncorrected ones.
Writes results/forward_power.json.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import fit, kernel, radiation as rad, spectra as sp

N = 100
D = kernel.points(q2min=1.0)
LIST = [("A", p, v) for v in ("xp", "x") for p in fit.P_GRID] + [("B", m, "") for m in fit.M_GRID]


def truth(p):
    fin = sp.slac214("final")
    s = sp.Smooth.__new__(sp.Smooth)
    q, w, y, e = [], [], [], []
    for (en, th), d in fin.items():
        d = d[(d[:, 0] >= 2) & (d[:, 1] > 0)]
        ep = rad.eprime(en, d[:, 0], th)
        u = rad.sigma_over_f2(en, ep, th)
        q += list(rad.kinematics(en, ep, th)[0]); w += list(d[:, 0]); y += list(d[:, 1] / u); e += list(np.hypot(0.03, d[:, 2] / d[:, 1]) * d[:, 1] / u)
    q, w, y, e = map(np.array, (q, w, y, e))
    b = np.array(fit.basis("A", p, "xp", q, w)).T
    return np.linalg.lstsq(b / e[:, None], y / e, rcond=None)[0]


def setup():
    global MATS
    with ProcessPoolExecutor(10) as ex:
        k = kernel.Kernel(kernel.args(D), ex)
    MATS = {key: fit.matrices(k, *key) for key in LIST}
    MATS["T0"], MATS["T1"] = (fit.matrices(k, "A", p, "xp") for p in (0, 1))


def job(arg):
    p, seed = arg
    rng = np.random.default_rng([p, seed])
    ns, pr, sc = D["spec"].max() + 1, fit.PRIOR, D["spec"]
    sh, sl, hh, hl = MATS["T%d" % p]
    a, g = truth(p), 1 + pr["low"] * rng.normal()
    mu = (1 + pr["trend"] * rng.normal() * (D["ep"] - D["ep"].mean()) + pr["height"] * rng.normal(size=ns)[sc]) * (
        D["tail"] * (1 + pr["tail"] * rng.normal(size=ns)[sc]) + (sh + g * sl) @ a + (1 + pr["hard"] * rng.normal(size=ns)[sc]) * ((hh + g * hl) @ a))
    sig = np.hypot(D["stat"] / D["raw"] * np.sqrt(D["raw"] / mu) * mu, pr["point"] * mu)
    y = mu + sig * rng.normal(size=len(mu))
    r = [fit.solve(D, MATS[key], y, sig) for key in LIST]
    return p, [v["chi2"] for v in r], sum(not v["ok"] for v in r)


def main():
    x, q2 = D["x"], D["q2"]
    setup()                                     # the workers inherit it (fork)
    with ProcessPoolExecutor(10) as ex:
        res = list(ex.map(job, [(p, s) for p in (0, 1) for s in range(N)], chunksize=5))
    # class of each assumption when its x dependence is that of the corrected data; for family B the class follows from a fit to one simulated set
    neff = {}
    for p in (0, 1):
        mu = D["tail"] + sum(MATS["T%d" % p]) @ truth(p)
        for key in LIST:
            f = fit.solve(D, MATS[key], mu, 0.03 * mu)
            n = fit.slope(fit.f2_of(key[0], key[1], key[2], f["a"]), x, q2)
            neff[p, key] = float(np.nanmean(n))
    dof = len(x) - 6
    lost = sum(r[2] for r in res)
    print("fits not converged:", lost, "of", len(res) * len(LIST))
    out = dict(points=len(x), dof=dof, sets=N, not_converged=lost, assumptions=[list(map(str, k)) for k in LIST], truth={})
    for p in (0, 1):
        c = np.array([r[1] for r in res if r[0] == p])
        best = c.min(1, keepdims=True); s2 = np.maximum(1, best / dof)
        delta = (c - best) / s2
        ne = np.array([neff[p, key] for key in LIST])
        far, near = ne >= 1, abs(ne) <= 0.25
        if p == 0:
            right = (delta[:, far] >= 25).all(1) & (delta[:, near] < 9).any(1)
        else:
            i = LIST.index(("A", 1, "xp"))
            right = (delta[:, near] >= 25).all(1) & (delta[:, i] < 9)
        out["truth"][str(p)] = dict(right=int(right.sum()), n_eff=[round(v, 3) for v in ne], median_delta=[round(float(v), 1) for v in np.median(delta, 0)], min_delta=[round(float(v), 1) for v in delta.min(0)],
                                    median_chi2_best=round(float(np.median(best)), 1))
        print("truth p=%d: right class in %d of %d; median best chi2 %.0f / %d" % (p, right.sum(), N, np.median(best), dof))
        for key, n, m, lo in zip(LIST, ne, np.median(delta, 0), delta.min(0)):
            print("   ", *key, "n_eff %.2f  median delta %.0f  smallest %.0f" % (n, m, lo))
    (sp.ROOT / "results/forward_power.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
