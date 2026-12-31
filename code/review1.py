"""After the first review: a pair of measured points as an example, the counts of points, what the errors of the common slope leave out, the dipole benchmark. Writes results/review1.json."""
import csv, json
import numpy as np
import fit, kernel, radiation as rad, slopes, spectra as sp
L = lambda n: json.loads((sp.ROOT / "results" / (n + ".json")).read_text())
d = kernel.points()
main = d["q2"] >= 1
out = {}
# two points at nearly equal x, same beam energy, uncorrected
i = np.where((abs(d["e"] - 19.5) < .2) & (d["th"] == 6.0) & (abs(d["w"] - 2.031) < 2e-3))[0]; j = np.where((abs(d["e"] - 19.5) < .2) & (d["th"] == 20.6) & (abs(d["w"] - 3.692) < 2e-3))[0]
assert len(i) == len(j) == 1
i, j = int(i[0]), int(j[0])
f = d["raw"] / d["unit"]
pt = rad.mott(d["e"], d["th"])
el = rad.w_elastic(d["q2"])[1]
cor = [float(r["F2_iterated"]) for r in csv.DictReader(open(sp.ROOT / "results/corrected.csv"))]
out["pair"] = dict(raw=[d["raw"][i], d["raw"][j]], E=[d["e"][i], d["e"][j]], x=[round(float(d["x"][k]), 3) for k in (i, j)], Q2=[round(float(d["q2"][k]), 2) for k in (i, j)], ratio_raw=round(float(d["raw"][i] / d["raw"][j]), 1), ratio_point_charge=round(float(pt[i] / pt[j]), 1),
                   ratio_F2_uncorrected=round(float(f[j] / f[i]), 3), ratio_F2_corrected=round(cor[j] / cor[i], 3), F2_uncorrected=[round(float(f[k]), 4) for k in (i, j)], ratio_form_factors=round(float(el[i] / el[j]), 0), error_of_ratio=round(float(np.hypot(*(np.hypot(d["stat"][k] / d["raw"][k], .015) for k in (i, j)))), 3),
                   ratio_F2_R0_R05=[round(float((d["raw"][j] / rad.sigma_over_f2(d["e"][j], d["ep"][j], d["th"][j], r)) / (d["raw"][i] / rad.sigma_over_f2(d["e"][i], d["ep"][i], d["th"][i], r))), 3) for r in (0, .5)])
# counts
pub = np.array([r["F2_published_corrected"] not in ("", "nan") for r in csv.DictReader(open(sp.ROOT / "results/corrected.csv"))])
used = {}
for v in ("x", "xp"):
    b, _ = slopes.prepare(d[v], d["q2"], np.array(cor), lambda q, w: np.ones_like(q), main, v)
    used[v] = dict(in_bins=int((b >= 0).sum()), bins=len(np.unique(b[b >= 0])), dof=int((b >= 0).sum()) - len(np.unique(b[b >= 0])) - 1, left_out=[[round(float(d[v][k]), 3), round(float(d["q2"][k]), 2)] for k in np.where(main & (b < 0))[0]])
out["counts"] = dict(all=len(main), main=int(main.sum()), published=int(pub.sum()), three_angles=int(np.isin(d["th"], (6.0, 15.0, 18.0)).sum()), by_angle={str(t): int((d["th"] == t).sum()) for t in np.unique(d["th"])}, bins=used)
# factor D over the main set, and the slope that D alone causes
D = sp.damping(d["q2"][main]); h = .02
out["D"] = dict(range=[round(float(D.min()), 3), round(float(D.max()), 3)], mean_slope=round(float(np.mean(-(np.log(sp.damping(d["q2"][main] * np.exp(h))) - np.log(sp.damping(d["q2"][main] * np.exp(-h)))) / (2 * h))), 3))
# common slopes: the errors if the misfit between the bins is charged to them
LO = L("lowcorr")
s = next(r for r in LO["scans"]["x:T"] if r["limit"] == .2)
sc = np.sqrt(LO["all_x"]["chi2"] / LO["all_x"]["dof"])
rho = (s["err"] ** 2 + LO["all_x"]["err"] ** 2 - s["diff_err"] ** 2) / (2 * s["err"] * LO["all_x"]["err"])
out["step"] = dict(diff=s["diff"], diff_err=s["diff_err"], correlation=round(rho, 2), used=s["used"], scale=round(float(sc), 2), sigmas_scaled=round(s["sigmas"] / float(sc), 1), exact_step=round(s["exact_xprime"]["n"] - s["exact_xprime"]["n_all"], 3))
(sp.ROOT / "results/review1.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
