"""Slope of F2 with muons (NMC) against electrons (this work) in the overlap (METHOD.md, section 7). After unfold.py. Writes results/muons.json."""
import csv, json
import numpy as np
import fit, slopes, spectra as sp

ALPHA, MP, MMU, HC2 = 1 / 137.036, 0.938272, 0.105658, 0.3893794e-3
nmc = {k: np.array([float(r[k]) for r in csv.DictReader(open(sp.ROOT / "data/nmc_table3.csv"))]) for k in next(csv.reader(open(sp.ROOT / "data/nmc_table3.csv")))}
x, q, y, e = nmc["x"], nmc["Q2_GeV2"], nmc["y"], nmc["E_GeV"]
born = 4 * np.pi * ALPHA ** 2 * HC2 / q ** 2 * nmc["F2"] / x * (1 - y - q / (4 * e * e) + (1 - 2 * MMU ** 2 / q) * (y * y + q / e ** 2) / (2 * (1 + nmc["R"])))
ratio = nmc["sigma_measured_b_per_GeV2"] / born
b = json.loads((sp.ROOT / "results/forward.json").read_text())["main"]["assumptions"][0]
smooth = fit.f2_of(b["kind"], tuple(b["power"]), b["var"], np.array(b["a"]))
c = {k: np.array([float(r[k] or "nan") for r in csv.DictReader(open(sp.ROOT / "results/corrected.csv"))]) for k in ("Q2_GeV2", "x", "F2_iterated", "hard_share_of_inelastic")}
import kernel
d = kernel.points()
assert np.allclose(d["q2"], c["Q2_GeV2"], atol=1e-3)
cov_e = slopes.covariance(d, c["hard_share_of_inelastic"])


def cov_mu():
    """Caption of NMC's Table 3: the errors of the incident and the scattered energy are independent between beam energies, the other three common to all (until the first review all five were taken as common)."""
    m = np.diag((nmc["F2_stat"] / nmc["F2"]) ** 2)
    same = (e[:, None] == e[None]) * 1.0
    for k in ("err_E_pct", "err_Eprime_pct", "err_acceptance_pct", "err_radiative_pct", "err_efficiency_pct"):
        v = nmc[k] / 100
        m += np.outer(v, v) * (same if k in ("err_E_pct", "err_Eprime_pct") else 1)
    return m + same * 0.02 ** 2             # height of each beam energy, 2%


CM = cov_mu()


def show(r):
    return dict(n=round(r["n"], 3), err=round(r["err"], 3), points=r["points"], chi2=round(r["chi2"], 1), dof=r["dof"], per_bin=r["per_bin"])


out = dict(measured_over_one_photon={}, comparison={})
for name, s in (("all", x > 0), ("overlap x 0.07 to 0.5", (x > 0.06) & (x < 0.55)), ("x > 0.2", x > 0.2)):
    out["measured_over_one_photon"][name] = dict(points=int(s.sum()), min=round(float(ratio[s].min()), 4), max=round(float(ratio[s].max()), 4), median=round(float(np.median(ratio[s])), 4))
print(out["measured_over_one_photon"])
for var in ("x", "xp"):
    zm, ze = (x, d["x"]) if var == "x" else (q / (q + MP ** 2 + q * (1 / x - 1)), d["xp"])
    main_e = (d["q2"] >= 1)
    sel_m, sel_e, bins = np.zeros(len(x), bool), np.zeros(len(ze), bool), []
    for lo, hi in zip(slopes.EDGES[:-1], slopes.EDGES[1:]):
        se = main_e & (ze >= lo) & (ze < hi)
        if se.sum() < 2:
            continue
        sm = (zm >= lo) & (zm < hi) & (q >= d["q2"][se].min() * 0.999) & (q <= d["q2"][se].max() * 1.001)
        if sm.sum() < 2:
            continue
        se2 = se & (d["q2"] >= q[sm].min() / 1.3) & (d["q2"] <= q[sm].max() * 1.3)
        if se2.sum() < 2 or q[sm].max() / q[sm].min() < 1.5 or d["q2"][se2].max() / d["q2"][se2].min() < 1.5:
            continue
        sel_m |= sm; sel_e |= se2; bins.append(lo)
    rm = slopes.common(zm, q, nmc["F2"], smooth, sel_m, CM, var, detail=True)
    re = slopes.common(ze, d["q2"], c["F2_iterated"], smooth, sel_e, cov_e, var, detail=True)
    full = slopes.common(zm, q, nmc["F2"], smooth, (q >= 1) & (zm >= 0.06), CM, var, detail=True)
    diff, err = rm["n"] - re["n"], float(np.hypot(rm["err"], re["err"]))
    out["comparison"][var] = dict(bins=bins, muons=show(rm), electrons=show(re), difference=round(diff, 3), error=round(err, 3), sigmas=round(diff / err, 2), muons_all_Q2=show(full),
                                  n_elastic=round(float(slopes.elastic_slope(q[sel_m]).mean()), 2), per_bin_sigmas=[round((a["n"] - b_["n"]) / np.hypot(a["err"], b_["err"]), 2) for a, b_ in zip(rm["per_bin"], re["per_bin"])])
    print(var, "bins", bins, "muons %.3f +- %.3f (%d points, chi2 %.0f/%d)  electrons %.3f +- %.3f (%d, %.0f/%d)  difference %.1f sigma; muons at all Q2 %.3f +- %.3f" % (rm["n"], rm["err"], rm["points"], rm["chi2"], rm["dof"], re["n"], re["err"], re["points"], re["chi2"], re["dof"], diff / err, full["n"], full["err"]))
    for a, b_ in zip(rm["per_bin"], re["per_bin"]):
        print("   ", a["lo"], "muons", a["n"], a["err"], a["Q2"], "electrons", b_["n"], b_["err"], b_["Q2"])
# height: F2 of muons against electrons is not used; only slopes are compared
(sp.ROOT / "results/muons.json").write_text(json.dumps(out, indent=0))
