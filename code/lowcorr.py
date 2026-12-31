"""Scaling slope of the points whose correction stays below a limit (METHOD.md, sections 2 and 8). After unfold.py.

T = share of the uncorrected cross-section from other kinematics (elastic tail + photon above 0.25 GeV), the larger value of the best scaling and the
best clearly non-scaling assumption, both fitted to the uncorrected data. Writes results/lowcorr.json and results/correction_map_final.csv.
"""
import csv, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import nnls
import fit, kernel, slopes, spectra as sp

LIMITS = (0.05, 0.10, 0.20, 0.30, 0.50, 1.0)


def main():
    d = kernel.points()
    with ProcessPoolExecutor(10) as ex:
        k = kernel.Kernel(kernel.args(d), ex)
    y, sig, main_region = d["raw"], fit.errors(d), d["q2"] >= 1
    fw = [r for r in json.loads((sp.ROOT / "results/forward.json").read_text())["main"]["assumptions"]]
    dm = {q: v[main_region] for q, v in d.items()}
    dm["spec"] = np.unique(dm["spec"], return_inverse=True)[1]
    share = {}

    def shares(kind, power, var, a, g=1.0):
        s_hi, s_lo, h_hi, h_lo = fit.matrices(k, kind, power, var)
        soft, tot = (s_hi + g * s_lo) @ a, None
        out = {}
        for c in (0.1, 0.25, 0.5):
            f = fit.f2_of(kind, power, var, a)(k.q2, k.w) * np.where(k.low, g, 1)
            tot = k.sum(f); out[c] = (d["tail"] + k.sum(f, k.om > c)) / (d["tail"] + tot)
        return out, tot
    b = fw[0]
    power = tuple(b["power"]) if isinstance(b["power"], list) else b["power"]
    share["scaling"], tot_s = shares(b["kind"], power, b["var"], np.array(b["a"]), b["g"])
    cand = []
    for r in fw:
        if r["n_eff"] < 1 or r["kind"] != "A" or r["label"] in ("free", "z"):
            continue
        m = tuple(x[main_region] for x in fit.matrices(k, "A", r["power"], r["var"]))
        # physical version: coefficients >= 0, so F2 > 0 and T <= 1. In the forward test height, g and F2 may turn negative, which T cannot use.
        lin, err = sum(m), np.hypot(sig[main_region], 0.05 * dm["raw"])
        norm = np.abs(lin).max(0)
        a, rn = nnls(lin / norm / err[:, None], (dm["raw"] - dm["tail"]) / err)
        n = float(np.mean(fit.slope(fit.f2_of("A", r["power"], r["var"], a / norm), dm["x"], dm["q2"])))
        cand.append((rn ** 2, r["power"], r["var"], n, a / norm))
    chi, p, var, n_ns, a = min((c for c in cand if c[3] >= 1), key=lambda c: c[0])
    share["falling"], _ = shares("A", p, var, a)
    print("falling assumption used for T: p = %g, z = %s, n_eff %.2f, chi2 %.0f" % (p, var, n_ns, chi))
    T = {c: np.maximum(share["scaling"][c], share["falling"][c]) for c in (0.1, 0.25, 0.5)}
    cor = list(csv.DictReader(open(sp.ROOT / "results/corrected.csv")))
    f2 = np.array([float(r["F2_iterated"]) for r in cor])
    assert np.allclose([float(r["Q2_GeV2"]) for r in cor], d["q2"], atol=1e-3)
    c = abs(f2 * d["unit"] / d["raw"] - 1)
    smooth = fit.f2_of(b["kind"], power, b["var"], np.array(b["a"]))
    hs = np.array([float(r["hard_share_of_inelastic"]) for r in cor])
    cov = slopes.covariance(d, hs)
    p0 = next(r for r in fw if r["kind"] == "A" and r["label"] == "0" and r["var"] == "xp")
    exact = fit.f2_of("A", 0, "xp", np.array(p0["a"]))(d["q2"], d["w"]) / sp.damping(d["q2"])      # exact scaling in x', no dependence on Q2 at all
    model = np.log(exact) - np.log(f2)
    out = dict(falling=dict(p=p, var=var, n_eff=round(n_ns, 3), chi2=round(chi, 1)), scans={})
    print("T over all points: scaling max %.2f, falling max %.2f; |difference| median %.3f max %.3f" % (share["scaling"][.25].max(), share["falling"][.25].max(), *(f(abs(share["scaling"][.25] - share["falling"][.25])) for f in (np.median, np.max))))
    for zname in ("x", "xp"):
        z = d[zname]
        ref = slopes.common(z, d["q2"], f2, smooth, main_region, cov, zname, detail=True)
        out["all_" + zname] = {q: v for q, v in ref.items() if q not in ("w", "y")}
        out["all_" + zname]["n_elastic"] = float(slopes.elastic_slope(d["q2"][main_region]).mean())
        print("all points, %s: n %.3f +- %.3f, chi2 %.0f/%d, elastic %.2f" % (zname, ref["n"], ref["err"], ref["chi2"], ref["dof"], out["all_" + zname]["n_elastic"]))
        for q in ref["per_bin"]:
            print("     ", q)
        measures = dict(T=T[.25], T_photon_0_1=T[.1], T_photon_0_5=T[.5], T_scaling_only=share["scaling"][.25], T_falling_only=share["falling"][.25], c=c)
        for mname, m in measures.items():
            rows = []
            for lim in LIMITS:
                s = main_region & ((m <= lim) if lim < 1 else True)
                r = slopes.common(z, d["q2"], f2, smooth, s, cov, zname)
                row = dict(limit=lim, points=int(s.sum()))
                if r:
                    dw = r["w"] @ r["y"] - ref["w"] @ ref["y"]
                    v = r["w"] - ref["w"]
                    e = float(np.sqrt(max(v @ cov @ v, 0)))
                    row.update(used=r["points"], bins=r["bins"], n=round(r["n"], 3), err=round(r["err"], 3), diff=round(float(dw), 3), diff_err=round(e, 3), sigmas=round(float(dw / e), 2) if e > 1e-6 else 0.0)
                    same = slopes.common(z, d["q2"], f2, smooth, main_region & np.isin(np.digitize(z, slopes.EDGES) - 1, [slopes.EDGES.index(b) for b in r["bins"]]), cov, zname)
                    v = r["w"] - same["w"]                      # extra, not in METHOD.md: all points of the SAME bins
                    e = float(np.sqrt(max(v @ cov @ v, 0)))
                    dw = r["w"] @ r["y"] - same["w"] @ same["y"]
                    row["same_bins"] = dict(n=round(same["n"], 3), err=round(same["err"], 3), points=same["points"], diff=round(float(dw), 3), diff_err=round(e, 3), sigmas=round(float(dw / e), 2) if e > 1e-6 else 0.0)
                    # extra: what a function of x' alone gives for the same points and weights
                    dm_ = r["w"] @ (r["y"] + model) - ref["w"] @ (ref["y"] + model)
                    v = r["w"] - ref["w"]
                    e = float(np.sqrt(max(v @ cov @ v, 0)))
                    row["exact_xprime"] = dict(n=round(float(r["w"] @ (r["y"] + model)), 3), n_all=round(float(ref["w"] @ (ref["y"] + model)), 3), excess_of_data=round(float(row["diff"] - dm_), 3), sigmas=round(float((row["diff"] - dm_) / e), 2) if e > 1e-6 else 0.0)
                    row["n_elastic"] = round(float(slopes.elastic_slope(d["q2"][s]).mean()), 2)
                rows.append(row)
            out["scans"][zname + ":" + mname] = rows
            print("  scan", zname, mname)
            for r in rows if mname in ("T", "c") else rows[2:3]:
                q = r.get("same_bins", {})
                print("      <=%.2f %3d points n %s +- %s bins %s, against all %s sigma; same bins n %s, %s +- %s, %s sigma" % (r["limit"], r["points"], r.get("n"), r.get("err"), r.get("bins"), r.get("sigmas"), q.get("n"), q.get("diff"), q.get("diff_err"), q.get("sigmas")), r.get("exact_xprime"))
    counts = {str(l): int((T[.25] <= l).sum()) for l in LIMITS}
    corner = T[.25] > 0.5
    out["T"] = dict(counts_all_Q2=counts, max=float(T[.25].max()), median=float(np.median(T[.25])), above_half=int(corner.sum()), above_half_scaling=int((share["scaling"][.25] > .5).sum()),
                    corner=dict(Ep=[float(d["ep"][corner].min()), float(d["ep"][corner].max())], E=[float(d["e"][corner].min()), float(d["e"][corner].max())], x=[float(d["x"][corner].min()), float(d["x"][corner].max())], Q2=[float(d["q2"][corner].min()), float(d["q2"][corner].max())]))
    print(out["T"])
    with open(sp.ROOT / "results/correction_map_final.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["E_GeV", "theta_deg", "W_GeV", "Eprime_GeV", "Q2_GeV2", "x", "corrected_over_uncorrected", "elastic_share", "T_scaling", "T_falling", "T"])
        for i in range(len(f2)):
            w.writerow([d["e"][i], d["th"][i], round(d["w"][i], 3)] + ["%.4f" % v for v in (d["ep"][i], d["q2"][i], d["x"][i], f2[i] * d["unit"][i] / d["raw"][i], d["tail"][i] / d["raw"][i], share["scaling"][.25][i], share["falling"][.25][i], T[.25][i])])
    (sp.ROOT / "results/lowcorr.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
