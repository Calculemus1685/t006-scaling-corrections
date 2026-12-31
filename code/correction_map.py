"""Map of the radiative correction over the kinematic plane (brief, section 2.3). Hydrogen, W >= 2 GeV.

Per point: published factor corrected/uncorrected; share of the elastic tail; factor of the inelastic part alone; share T of events from other
kinematics. The tail and T are calculated here (needs results/gate2.json and results/gate1.json). T is PROVISIONAL: it uses the published corrected
data as the true cross-section. METHOD.md, section 2, asks for the larger value of the best scaling and the best non-scaling assumption (phase 3).
Writes results/correction_map.csv and results/correction_map.json.
"""
import csv, json
from pathlib import Path
import numpy as np
import radiation as rad

ROOT = Path(__file__).resolve().parent.parent
rows = []
for r in json.loads((ROOT / "results/gate2.json").read_text())["points"]:
    if r["W"] < 2:
        continue
    q = r["Q2"]
    om = 1 + r["W"] ** 2 / q
    s = np.sin(np.radians(r["theta"]))
    rows.append(dict(source="SLAC-214", E=r["E"], theta=r["theta"], W=r["W"], Ep=r["Ep"], Q2=q, x=r["x"], raw=r["raw"], stat_rel=round(r["stat"] / r["raw"], 4),
                     factor_total=r["final_over_raw"], elastic_share=r["elastic_share"], factor_inelastic=round(r["final_over_raw"] / (1 - r["elastic_share"]), 4),
                     T01=r["share"]["0.1"], T025=r["share"]["0.25"], T05=r["share"]["0.5"],
                     factor_formula=round((1.6 - 0.36 * s) / om ** (0.29 + 0.31 * s), 4)))          # printed approximation, SLAC-214 page 79
stein = {(r["E"], r["W"]): r for r in json.loads((ROOT / "results/check_stein_inelastic.json").read_text())}
for r in csv.DictReader(open(ROOT / "data/stein_table14_hydrogen.csv")):
    k = (float(r["E_GeV"]), float(r["W_GeV"]))
    if k not in stein:
        continue
    raw, less = float(r["raw"]), float(r["raw_minus_tail"])
    ep = float(rad.eprime(k[0], k[1], 4.0))
    q, nu, _ = rad.kinematics(k[0], ep, 4.0)
    c = stein[k]["corrected_over_measured"]                     # Appendix C, text layer, median of bins of 0.02 GeV
    rows.append(dict(source="SLAC-PUB-1528", E=k[0], theta=4.0, W=k[1], Ep=round(ep, 3), Q2=round(float(q), 3), x=round(float(q / (2 * rad.MP * nu)), 4), raw=raw * 1e6, stat_rel=round(float(r["raw_err"]) / raw, 4),
                     factor_total=round(c * less / raw, 4), elastic_share=round(1 - less / raw, 4), factor_inelastic=c, T01="", T025="", T05="", factor_formula=""))
with open(ROOT / "results/correction_map.csv", "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)

m = [r for r in rows if r["source"] == "SLAC-214"]
f, t, el, inel, fo = (np.array([r[k] for r in m], float) for k in ("factor_total", "T025", "elastic_share", "factor_inelastic", "factor_formula"))
q2, ep = (np.array([r[k] for r in m], float) for k in ("Q2", "Ep"))
out = dict(n=len(m), n_4deg=len(rows) - len(m), factor=dict(min=float(f.min()), max=float(f.max()), below_08=int((f < 0.8).sum()), above_14=int((f > 1.4).sum())),
           inelastic=dict(min=float(inel.min()), max=float(inel.max())), elastic_share=dict(max=float(el.max())),
           T=dict(min=float(t.min()), max=float(t.max()), median=float(np.median(t))),
           T_counts={str(v): int((t <= v).sum()) for v in (0.05, 0.1, 0.2, 0.3, 0.5, 1)}, T_counts_Q2_ge_1={str(v): int(((t <= v) & (q2 >= 1)).sum()) for v in (0.05, 0.1, 0.2, 0.3, 0.5, 1)},
           c_counts={str(v): int((abs(f - 1) <= v).sum()) for v in (0.05, 0.1, 0.2, 0.3, 0.5, 10)},
           small_c_large_T=int(((abs(f - 1) <= 0.05) & (t > 0.2)).sum()), T_where_c_le_005=[float(t[abs(f - 1) <= 0.05].min()), float(t[abs(f - 1) <= 0.05].max())],
           formula_over_table=dict(rms=round(float(np.sqrt(((fo / f - 1) ** 2).mean())), 4), worst=round(float((fo / f - 1)[np.argmax(abs(fo / f - 1))]), 3)),
           Ep_below_4=dict(n=int((ep < 4).sum()), T=[float(t[ep < 4].min()), float(t[ep < 4].max())]), Ep_above_8=dict(n=int((ep > 8).sum()), T=[float(t[ep > 8].min()), float(t[ep > 8].max())]))
line = sorted((r["Ep"], r["elastic_share"], r["T025"]) for r in m if r["E"] == 16 and r["theta"] == 6)
a = np.array(line)
out["pub642_16GeV_6deg_Ep3.8"] = dict(printed_elastic_share=0.26, here=round(float(np.interp(3.8, a[:, 0], a[:, 1])), 3), lowest_Ep=float(a[0, 0]), note="other target and windows in 1968")
i = int(np.argmin(f)); out["smallest_factor_at"] = {k: m[i][k] for k in ("E", "theta", "W", "Ep", "Q2", "x", "factor_total", "elastic_share", "factor_inelastic", "T025")}
(ROOT / "results/correction_map.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
for r in m:
    if r["Ep"] < 4 or r["W"] < 2.05: print(*[r[k] for k in ("E", "theta", "W", "Ep", "Q2", "x", "factor_total", "elastic_share", "factor_inelastic", "T01", "T025", "T05", "factor_formula")])
