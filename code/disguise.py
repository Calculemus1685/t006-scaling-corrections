"""How far can radiation make a falling cross-section look as if it scaled? After forward.py and unfold.py. Writes results/disguise.json. Thought of after the results.

Each assumption F2 = D(Q2) f(z) (1 + Q2/0.71)^-p (all coefficients of f >= 0, height 1, fitted to the uncorrected data) is radiated, the elastic tail added, and the slope
taken from the sum in the same way as from the uncorrected measurements. No correction of any kind is applied to either.
Also written: the scan of the muon slope against the size of the muon correction, and the uncorrected slopes per bin with errors.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import csv, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import nnls
import fit, kernel, slopes, spectra as sp


def main():
    d = kernel.points()
    with ProcessPoolExecutor(10) as ex:
        k = kernel.Kernel(kernel.args(d), ex)
    main_ = d["q2"] >= 1
    fw = json.loads((sp.ROOT / "results/forward.json").read_text())["main"]["assumptions"]
    b = fw[0]
    smooth = fit.f2_of(b["kind"], tuple(b["power"]), b["var"], np.array(b["a"]))
    hard = np.array([float(r["hard_share_of_inelastic"]) for r in csv.DictReader(open(sp.ROOT / "results/corrected.csv"))])
    cov = slopes.covariance(d, hard)
    eq = np.eye(len(hard)) * 0.05 ** 2
    err = np.hypot(fit.errors(d), 0.05 * d["raw"])
    show = lambda r: dict(n=round(r["n"], 3), bins=[[q["lo"], q["hi"], q["z"], q["n"], q["err"]] for q in r["per_bin"]])
    out = dict(measured_uncorrected={v: show(slopes.common(d[v], d["q2"], d["raw"] / d["unit"], smooth, main_, cov, v, detail=True)) for v in ("x", "xp")}, assumptions=[])
    for p in (0, 0.5, 1, 1.5, 2, 3, 4):
        for var in ("xp", "x"):
            m = sum(fit.matrices(k, "A", p, var))
            norm = np.abs(m).max(0)
            a, _ = nnls((m / norm / err[:, None])[main_], ((d["raw"] - d["tail"]) / err)[main_])
            a = a / norm
            f2 = fit.f2_of("A", p, var, a)
            calc = m @ a + d["tail"]
            true = fit.slope(f2, d["x"][main_], d["q2"][main_])
            row = dict(p=p, z=var, slope_true=round(float(true.mean()), 3), calculated_over_measured=[round(float(v), 2) for v in np.percentile((calc / d["raw"])[main_], (0, 50, 100))])
            for name, c in (("full", cov), ("equal_weights", eq)):
                row["assumed_" + name] = show(slopes.common(d["x"], d["q2"], f2(d["q2"], d["w"]), f2, main_, c, "x", detail=True))
                row["radiated_" + name] = show(slopes.common(d["x"], d["q2"], calc / d["unit"], f2, main_, c, "x", detail=True))
            row["radiated_share"] = round(float(np.median((1 - (k.sum(f2(k.q2, k.w), k.om <= fit.HARD) / calc))[main_])), 2)
            out["assumptions"].append(row)
            print(p, var, "true mean %.2f" % row["slope_true"], "assumed %.2f %.2f" % (row["assumed_full"]["n"], row["assumed_equal_weights"]["n"]), "radiated %.2f %.2f" % (row["radiated_full"]["n"], row["radiated_equal_weights"]["n"]), "per bin", [q[3] for q in row["radiated_equal_weights"]["bins"]], row["calculated_over_measured"], "T median", row["radiated_share"])
    import muons as mu                                       # repeats muons.py; its result file is rewritten with the same content
    x, q = mu.x, mu.q
    sel = np.zeros(len(x), bool)
    for lo, hi in ((0.15, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5)):      # the bins and ranges of muons.py
        s = main_ & (d["x"] >= lo) & (d["x"] < hi)
        sel |= (x >= lo) & (x < hi) & (q >= d["q2"][s].min() * 0.999) & (q <= d["q2"][s].max() * 1.001)
    c = np.abs(1 / mu.ratio - 1)                             # |one-photon over measured - 1|, the measure c of METHOD section 2
    out["muon_scan"] = []
    for lim in (0.01, 0.02, 0.03, 0.05, 0.1, 1.0):
        r = slopes.common(x, q, mu.nmc["F2"], smooth, sel & (c <= lim), mu.CM, "x", detail=True)
        out["muon_scan"].append(dict(limit=lim, points=int((sel & (c <= lim)).sum()), **({} if r is None else dict(used=r["points"], n=round(r["n"], 3), err=round(r["err"], 3)))))
        print("muons", out["muon_scan"][-1])
    out["muon_c_max"] = round(float(c[sel].max()), 3)
    (sp.ROOT / "results/disguise.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
