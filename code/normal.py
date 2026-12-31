"""Phase 4: scaling variable, slope without any correction, heights of the experiments against each other, data of 1968. After forward.py and unfold.py.

Writes results/normal.json. Not in METHOD.md except the choice between x and x'.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import csv, json
import numpy as np
import fit, kernel, radiation as rad, slopes, spectra as sp

M2 = rad.MP ** 2
load = lambda n: json.loads((sp.ROOT / n).read_text())
rows = lambda n: list(csv.DictReader(open(sp.ROOT / n)))
fw = load("results/forward.json")["main"]["assumptions"]
best = fw[0]
smooth = fit.f2_of(best["kind"], tuple(best["power"]), best["var"], np.array(best["a"]))
cor, tmap = rows("results/corrected.csv"), rows("results/correction_map_final.csv")
d = kernel.points()
f2, hard = (np.array([float(r[q]) for r in cor]) for q in ("F2_iterated", "hard_share_of_inelastic"))
T = np.array([float(r["T"]) for r in tmap])
assert np.allclose([float(r["Q2_GeV2"]) for r in cor], d["q2"], atol=1e-3)
main, cov = d["q2"] >= 1, slopes.covariance(d, hard)
out = {}


def n_of(v, var, sel=main, detail=False):
    return slopes.common(slopes.scaling_variable(d["q2"], d["w"], var), d["q2"], v, smooth, sel, cov, var, detail)


print("== scaling variable Q2 / (2 M nu + s)")
out["variables"] = []
for var in ("x", 0.25 * M2, 0.5 * M2, 0.75 * M2, "xp", 1.25 * M2, 1.5 * M2, 2 * M2, 3 * M2, "xi"):
    a, b = n_of(f2, var, detail=True), n_of(f2, var, main & (T <= 0.2))
    u = b["w"] - a["w"]
    r = dict(variable=var if isinstance(var, str) else "s=%.2f M^2" % (var / M2), n=round(a["n"], 3), err=round(a["err"], 3), chi2=round(a["chi2"], 0), dof=a["dof"], bins=len(a["bins"]), points=a["points"], n_bins=[q["n"] for q in a["per_bin"]],
             n_low=round(b["n"], 3), err_low=round(b["err"], 3), points_low=b["points"], sigma=round(float((b["n"] - a["n"]) / np.sqrt(u @ cov @ u)), 1))
    out["variables"].append(r); print(r)

print("== without correction, and with the correction taken to a power")
raw, net = d["raw"] / d["unit"], (d["raw"] - d["tail"]) / d["unit"]
out["elastic"] = round(float(slopes.elastic_slope(d["q2"][main]).mean()), 2)
out["no_correction"] = {}
for name, v in dict(nothing_corrected=raw, elastic_tail_only=net, half_inelastic=net * (f2 / net) ** 0.5, all=f2, inelastic_x15=net * (f2 / net) ** 1.5, inelastic_x2=net * (f2 / net) ** 2, inelastic_x3=net * (f2 / net) ** 3).items():
    out["no_correction"][name] = {var: [round(n_of(v, var)["n"], 3), round(n_of(v, var)["err"], 3)] for var in ("x", "xp")}
    print(name, out["no_correction"][name])
c = (f2 / net)[main]
out["inelastic_factor_main"] = [round(float(c.min()), 3), round(float(c.max()), 3)]
det = n_of(f2, "x", detail=True)["per_bin"]
out["needed_to_hide_n1"] = [dict(x=q["z"], Q2=q["Q2"], factor=round((q["Q2"][1] / q["Q2"][0]) ** (1 - q["n"]), 2)) for q in det]
print("inelastic factor", out["inelastic_factor_main"], "factor needed across a bin to hide n = 1", out["needed_to_hide_n1"])

print("== heights: other experiments over the fit to the uncorrected data of 1974")
o = best["overall"]                                       # height of the 1974 data over the model
out["overall_1974"] = o


def height(r, e):
    w = 1 / e ** 2
    m = (r * w).sum() / w.sum()
    return dict(points=len(r), mean=round(float(m), 3), err=round(float(w.sum() ** -0.5), 3), scatter=round(float(np.sqrt((w * (r - m) ** 2).sum() / w.sum())), 3), chi2=round(float((w * (r - m) ** 2).sum()), 1))


b = {k: np.array([float(r[k]) for r in rows("data/pub642_table1.csv")]) for k in rows("data/pub642_table1.csv")[0]}
q2, nu, w2 = rad.kinematics(b["E_GeV"], b["Ep_GeV"], b["theta_deg"])
w = np.sqrt(w2)
F = b["sigma_corrected_pb_per_GeV_sr"] / rad.sigma_over_f2(b["E_GeV"], b["Ep_GeV"], b["theta_deg"])
eF = np.hypot(b["stat"] / b["sigma_corrected_pb_per_GeV_sr"], 0.015)
ok = (q2 >= 1) & (w >= 1.99)
rat = F / (o * smooth(q2, w))
out["heights"] = {"1968 corrected, 6 deg": height(rat[ok & (b["theta_deg"] == 6)], eF[ok & (b["theta_deg"] == 6)]), "1968 corrected, 10 deg": height(rat[ok & (b["theta_deg"] == 10)], eF[ok & (b["theta_deg"] == 10)])}
for name, s in (("Q2 0.2 to 0.5", (q2 < 0.5) & (w >= 1.99)), ("Q2 0.5 to 1", (q2 >= 0.5) & (q2 < 1) & (w >= 1.99))):
    out["heights"]["1968 corrected, 6 and 10 deg, " + name] = height(rat[s], eF[s])
sysb = np.interp(b["Ep_GeV"], [3, 5], [0.10, 0.05])       # printed estimate: 5% above 5 GeV, 10% at 3 GeV; taken as common to all points
key = b["E_GeV"] * 100 + b["theta_deg"]
covb = np.diag(eF ** 2) + np.outer(sysb, sysb) + (key[:, None] == key[None]) * 0.03 ** 2
out["slope_1968"] = {}
for var in ("x", "xp"):
    r = slopes.common(slopes.scaling_variable(q2, w, var), q2, F, smooth, ok, covb, var, detail=True)
    z74, mask = slopes.scaling_variable(d["q2"], d["w"], var), np.zeros(len(d["q2"]), bool)
    for lo in r["bins"]:
        hi = slopes.EDGES[slopes.EDGES.index(lo) + 1]
        z68 = slopes.scaling_variable(q2, w, var)
        s = ok & (z68 >= lo) & (z68 < hi)
        mask |= main & (z74 >= lo) & (z74 < hi) & (d["q2"] >= q2[s].min() / 1.1) & (d["q2"] <= q2[s].max() * 1.1)
    e = slopes.common(z74, d["q2"], f2, smooth, mask, cov, var)
    out["slope_1968"][var] = dict(n=round(r["n"], 3), err=round(r["err"], 3), points=r["points"], chi2=round(r["chi2"], 1), dof=r["dof"], bins=r["bins"], n_1974_same_range=round(e["n"], 3), err_1974=round(e["err"], 3), points_1974=e["points"], bins_1974=e["bins"])
    print("1968", var, out["slope_1968"][var])

d4 = kernel.points(False)
s4 = d4["th"] == 4
d4 = {k: v[s4] for k, v in d4.items()}
k4 = kernel.Kernel(kernel.args(d4))
g = lambda k: np.where(k.low, best["g"], 1)
m4 = o * k4.sum(smooth(k4.q2, k4.w) * g(k4)) + d4["tail"]
r4 = d4["raw"] / m4
out["four_degrees_Q2"] = [round(float(d4["q2"].min()), 3), round(float(d4["q2"].max()), 3)]
for e in (13.0, 20.0):
    out["heights"]["1971 uncorrected, 4 deg, %g GeV" % e] = height(r4[d4["e"] == e], np.hypot(d4["stat"] / d4["raw"], 0.015)[d4["e"] == e])
nm = {k: np.array([float(r[k]) for r in rows("data/nmc_table3.csv")]) for k in ("x", "Q2_GeV2", "F2", "F2_stat", "E_GeV")}
wn = slopes.w_of(nm["x"], nm["Q2_GeV2"])
inside = (nm["Q2_GeV2"] >= 1) & (nm["x"] >= 0.06) & (nm["x"] < 0.55) & (nm["Q2_GeV2"] <= d["q2"].max()) & (wn >= 2)
near = np.array([np.min(np.hypot(np.log(d["q2"][main] / q), np.log(d["x"][main] / x))) for q, x in zip(nm["Q2_GeV2"], nm["x"])]) < 0.15
rn = nm["F2"] / (o * smooth(nm["Q2_GeV2"], wn))
s = inside & near
out["heights"]["NMC, near an electron point"] = height(rn[s], np.hypot(nm["F2_stat"] / nm["F2"], 0.015)[s])
for k, v in out["heights"].items():
    print(k, v)

print("== 1968, uncorrected, 10 GeV, 6 degrees (Fig. 1), predicted by the fits to 1974")
fig = load("data/pub642_fig1.json")
e, th, (tb, ta) = 10.005, 6.0, (fig["radiation_lengths"][k] for k in ("before", "after"))
W = np.array([p["W_GeV"] for p in fig["uncorrected"]])
y, ye = (1e6 * np.array([p[k] for p in fig["uncorrected"]]) for k in ("value", "bar"))
pts = [(e, float(rad.eprime(e, v, th)), th, tb, ta) for v in W]
k6 = kernel.Kernel(pts)
tail = np.array([rad.elastic_tail(*p) for p in pts])
out["fig1_1968"] = dict(W=list(W), measured=list(y), bar=list(ye), tail=[round(float(t), 0) for t in tail], tail_printed_at_3_5=1e6 * fig["elastic_tail_at_W_3.5"], predictions={})
far = min((r for r in fw if r["n_eff"] >= 1), key=lambda r: r["chi2"])
for name, r in (("best", best), ("exact scaling in x'", next(r for r in fw if r["label"] == "0" and r["var"] == "xp" and r["kind"] == "A")), ("least bad falling", far), ("p = 4, x'", next(r for r in fw if r["label"] == "4" and r["var"] == "xp"))):
    p = tuple(r["power"]) if isinstance(r["power"], list) else r["power"]
    v = fit.f2_of(r["kind"], p, r["var"], np.array(r["a"]))(k6.q2, k6.w) * g(k6) * (np.where(k6.low, r["g"] / best["g"], 1))
    m = r["overall"] * (k6.sum(v) + tail)
    out["fig1_1968"]["predictions"][name] = [round(float(q), 3) for q in y / m]
    print(name, "measured/predicted", out["fig1_1968"]["predictions"][name])
print("tail", tail, "printed", out["fig1_1968"]["tail_printed_at_3_5"])
print("== muons and electrons: heights between and inside the experiments")
nmc = {k: np.array([float(r[k]) for r in rows("data/nmc_table3.csv")]) for k in rows("data/nmc_table3.csv")[0]}


def cov_mu(h):
    m = np.diag((nmc["F2_stat"] / nmc["F2"]) ** 2) + (nmc["E_GeV"][:, None] == nmc["E_GeV"][None]) * h ** 2
    for q in ("err_E_pct", "err_Eprime_pct", "err_acceptance_pct", "err_radiative_pct", "err_efficiency_pct"):      # as in muons.py
        m += np.outer(nmc[q], nmc[q]) / 1e4 * ((nmc["E_GeV"][:, None] == nmc["E_GeV"][None]) if q in ("err_E_pct", "err_Eprime_pct") else 1)
    return m


def cov_el(h):
    keep = fit.PRIOR["height"]
    fit.PRIOR["height"] = h
    c = slopes.covariance(d, hard)
    fit.PRIOR["height"] = keep
    return c


xm, qm = nmc["x"], nmc["Q2_GeV2"]
sm, se = np.zeros(len(xm), bool), np.zeros(len(d["q2"]), bool)
for lo, hi in ((0.15, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5)):             # the bins used by muons.py, same ranges of Q2
    e0 = main & (d["x"] >= lo) & (d["x"] < hi)
    m0 = (xm >= lo) & (xm < hi) & (qm >= d["q2"][e0].min() * 0.999) & (qm <= d["q2"][e0].max() * 1.001)
    sm |= m0
    se |= e0 & (d["q2"] >= qm[m0].min() / 1.3) & (d["q2"] <= qm[m0].max() * 1.3)
out["muon_heights"] = []
for hm, he in ((0.02, 0.03), (0.0, 0.03), (0.05, 0.03), (0.02, 0.10), (0.05, 0.10)):
    a, b = slopes.common(xm, qm, nmc["F2"], smooth, sm, cov_mu(hm), "x"), slopes.common(d["x"], d["q2"], f2, smooth, se, cov_el(he), "x")
    out["muon_heights"].append(dict(per_energy_muons=hm, per_spectrum_electrons=he, muons=[round(a["n"], 3), round(a["err"], 3)], electrons=[round(b["n"], 3), round(b["err"], 3)], sigmas=round(float((a["n"] - b["n"]) / np.hypot(a["err"], b["err"])), 2)))
    print(out["muon_heights"][-1])
out["joint"] = []                                          # both experiments in one fit of the slope, x 0.06 to 0.5, height of the muons shifted by hand or left free
wide_m, wide_e = (qm >= 1) & (xm >= 0.06) & (xm < 0.5), main & (d["x"] < 0.5)
n1, n2 = len(xm), len(d["x"])
for shift, free in ((1.0, 0.0), (1 / out["heights"]["NMC, near an electron point"]["mean"], 0.0), (1.10, 0.0), (0.95, 0.0), (1.0, 1.0)):
    c = np.zeros((n1 + n2, n1 + n2)); c[:n1, :n1] = cov_mu(0.02) + free ** 2; c[n1:, n1:] = cov
    r = slopes.common(np.r_[xm, d["x"]], np.r_[qm, d["q2"]], np.r_[nmc["F2"] * shift, f2], smooth, np.r_[wide_m, wide_e], c, "x", detail=True)
    out["joint"].append(dict(muons_times=round(shift, 3), relative_height_free=bool(free), n=round(r["n"], 3), err=round(r["err"], 3), chi2=round(r["chi2"], 0), dof=r["dof"], Q2_max=round(float(max(qm[wide_m].max(), 1)), 1)))
    print(out["joint"][-1])
(sp.ROOT / "results/normal.json").write_text(json.dumps(out, indent=0))
