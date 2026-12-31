"""Phase 4: how far the common slope depends on how the points are weighted, and why. Writes results/weights.json."""
import csv, json
import numpy as np
import fit, kernel, slopes, spectra as sp

rows = lambda n: list(csv.DictReader(open(sp.ROOT / n)))
b = json.loads((sp.ROOT / "results/forward.json").read_text())["main"]["assumptions"][0]
smooth = fit.f2_of(b["kind"], tuple(b["power"]), b["var"], np.array(b["a"]))
d = kernel.points()
c = rows("results/corrected.csv")
f2, hard = (np.array([float(r[k]) for r in c]) for k in ("F2_iterated", "hard_share_of_inelastic"))
T = np.array([float(r["T"]) for r in rows("results/correction_map_final.csv")])
main = d["q2"] >= 1
keep = dict(fit.PRIOR)


def cov(**kw):
    fit.PRIOR.update(keep); fit.PRIOR.update(kw)
    m = slopes.covariance(d, hard)
    fit.PRIOR.update(keep)
    return m


full = cov()
C = dict(full=full, equal_weights=np.eye(len(f2)) * 0.05 ** 2, point_errors_only=np.diag(np.diag(cov(tail=0, hard=0, height=0, trend=0))), diagonal_of_full=np.diag(np.diag(full)),
         no_height=cov(height=1e-6), no_radiated=cov(hard=1e-6), no_tail=cov(tail=1e-6), no_trend=cov(trend=1e-9), only_height=cov(tail=1e-6, hard=1e-6, trend=1e-9), only_radiated=cov(tail=1e-6, height=1e-6, trend=1e-9))
values = dict(corrected=f2, tail_subtracted=(d["raw"] - d["tail"]) / d["unit"], uncorrected=d["raw"] / d["unit"], fitted_function=smooth(d["q2"], d["w"]))
out = {}
for var in ("x", "xp"):
    for vn, v in values.items():
        for cn, m in C.items():
            r = slopes.common(d[var], d["q2"], v, smooth, main, m, var, detail=True)
            err = float(np.sqrt(r["w"] @ full @ r["w"]))                       # error with the full covariance, whatever the weights
            out.setdefault(var, {}).setdefault(vn, {})[cn] = dict(n=round(r["n"], 3), err=round(err, 3), per_bin=[q["n"] for q in r["per_bin"]])
    print(var); [print("  %-17s" % cn, " ".join("%s %6.3f+-%.3f" % (vn[:9], out[var][vn][cn]["n"], out[var][vn][cn]["err"]) for vn in values)) for cn in C]
    print("  per bin, full      ", out[var]["corrected"]["full"]["per_bin"], "\n  per bin, equal     ", out[var]["corrected"]["equal_weights"]["per_bin"], "\n  uncorrected, equal ", out[var]["uncorrected"]["equal_weights"]["per_bin"], "\n  uncorrected, full  ", out[var]["uncorrected"]["full"]["per_bin"])
true = fit.slope(smooth, d["x"][main], d["q2"][main])
out["mean_local_slope_of_fit"] = dict(mean=round(float(true.mean()), 3), min=round(float(true.min()), 3), max=round(float(true.max()), 3))
low = {}
for cn in ("full", "equal_weights", "diagonal_of_full"):
    for var in ("x", "xp"):
        a, l = (slopes.common(d[var], d["q2"], f2, smooth, s, C[cn], var) for s in (main, main & (T <= 0.2)))
        u = l["w"] - a["w"]
        low[cn + " " + var] = dict(n_low=round(l["n"], 3), err=round(float(np.sqrt(l["w"] @ full @ l["w"])), 3), n_all=round(a["n"], 3), sigmas=round(float((l["n"] - a["n"]) / np.sqrt(u @ full @ u)), 1))
out["low_T"] = low
print(out["mean_local_slope_of_fit"], *low.items(), sep="\n")
(sp.ROOT / "results/weights.json").write_text(json.dumps(out, indent=0))
