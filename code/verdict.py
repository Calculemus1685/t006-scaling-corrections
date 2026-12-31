"""Applies the conditions of METHOD.md, section 8, to the results of phase 3. Writes results/verdict.json."""
import json
from pathlib import Path
R = Path(__file__).resolve().parent.parent / "results"
load = lambda n: json.loads((R / (n + ".json")).read_text())
f, u, l, m, p = load("forward")["main"], load("unfold"), load("lowcorr"), load("muons"), load("forward_power")
a = f["assumptions"]
far = [r for r in a if r["n_eff"] >= 1]
near = [r for r in a if abs(r["n_eff"]) <= 0.25 and r["delta"] < 9]
it, fills = u["iterated"].values(), [v for k, v in u["one_pass"].items() if "wide" not in k and "peaking" not in k]
same = lambda rows: max(r["n"] for r in rows) - min(r["n"] for r in rows)
low = next(r for r in l["scans"]["x:T"] if r["limit"] == 0.2)
mu = m["comparison"]["x"]
out = dict(
    power=dict(met=all(t["right"] >= 95 for t in p["truth"].values()), right=[t["right"] for t in p["truth"].values()]),
    S1=dict(met=all(r["delta"] >= 25 for r in far) and any(r["chi2"] / f["dof"] <= 2 for r in near), smallest_delta_non_scaling=min(r["delta"] for r in far), best_chi2_dof=[a[0]["chi2"], f["dof"]]),
    S2_starts=dict(met=same(it) <= min(0.05, min(r["err"] for r in it)) and all(r["median_diff"] <= 0.01 and r["max_diff"] <= 0.05 for r in it), spread_n=round(same(it), 4), worst=max(r["max_diff"] for r in it)),
    S2_with_fillings=dict(met=same(fills) <= 0.0156 and all(r["max_diff"] <= 0.05 for r in fills), spread_n=round(same(fills), 4), worst=max(r["max_diff"] for r in fills)),
    S3=dict(met=abs(low["sigmas"]) <= 2 and low["err"] <= 0.25, n=low["n"], err=low["err"], sigmas=low["sigmas"], exact_function_of_xprime=low["exact_xprime"]),
    S4=dict(met=abs(mu["sigmas"]) <= 2, muons=[mu["muons"]["n"], mu["muons"]["err"]], electrons=[mu["electrons"]["n"], mu["electrons"]["err"]], sigmas=mu["sigmas"]),
    O1=dict(met=any(r["delta"] < 9 for r in far)),
    O2_starts=dict(met=same(it) > min(r["err"] for r in it)), O2_with_fillings=dict(met=same(fills) > min(r["err"] for r in fills)),
    O3=dict(met=low["n"] >= 0.5 and low["sigmas"] > 2, n=low["n"], limit=0.5))
s = [out[k]["met"] for k in ("S1", "S2_starts", "S3", "S4")]
o = [out[k]["met"] for k in ("O1", "O2_starts", "O3")]
out["verdict"] = "supports the standard account" if all(s) else "supports the objection" if any(o) else "undecided"
(R / "verdict.json").write_text(json.dumps(out, indent=1))
for k, v in out.items():
    print(k, v)
