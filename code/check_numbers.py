"""Every number meant for the paper, evaluated from results/ and compared with the value as printed (tolerance: half a unit of the last digit).

Reads code/paper_claims.txt (id | printed value | expression), writes results/paper_numbers.json. Exit code 1 if one differs.
"""
import json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
L = lambda n: json.loads((ROOT / "results" / (n + ".json")).read_text())
FW, SL, UN, LO, MU, PW, VE, RO, NO, CO, SI, WE, G1, G2, G3, PK, SE, DI, FV, ST = (L(n) for n in ("forward", "slope_limit", "unfold", "lowcorr", "muons", "forward_power", "verdict", "robust", "normal", "corner", "simple", "weights", "gate1", "gate2", "gate3", "check_peaking", "second_reading", "disguise", "figure_values", "check_stein_inelastic"))
FA, SB, S1, R1, NM = (L(n) for n in ("families", "simulated_best", "simulated_one", "review1", "nmc_shifts"))
FX, FXP = [r for k, r in FA.items() if k.startswith("shape_in_x")], [r for k, r in FA.items() if not k.startswith("shape_in_x")]
A = FW["main"]["assumptions"]
FAR = [r for r in A if r["n_eff"] >= 1]
IT, OP = UN["iterated"], UN["one_pass"]
LIT = [v for k, v in OP.items() if "wide" not in k and "peaking" not in k]
get = lambda label, var="xp", kind="A": next(r for r in A if r["label"] == label and r["var"] == var and r["kind"] == kind)
lim = lambda t: next(r for r in SL if r["target"] == t)
scan = lambda var, l: next(r for r in LO["scans"][var + ":T"] if r["limit"] == l)
LOOSE = ("everything_free", "height_free", "tails_free", "height_10pct", "printed_errors")          # variants that give up knowledge of the errors
PHYS = [v for k, v in RO.items() if k not in LOOSE]
LOWX = [v for v in RO.values() if "n_low_x" in v]
SIG = lambda v, var="x": v["excess_" + var][0] / v["excess_" + var][1]
VAR = lambda n: next(r for r in NO["variables"] if r["variable"] == n)
HT = NO["heights"]
W1 = lambda what, var="x": [r["n"] for r in WE[var][what].values()]
DA = DI["assumptions"]
RAD = lambda rows: [r["radiated_" + w]["n"] for r in rows for w in ("full", "equal_weights")]       # slope of the calculated, uncorrected values
PEAK = lambda p: [q["miller_over_exact"] for q in PK["points"] if q["p"] == p]
BIN = lambda lo, k="n", var="x": next(q for q in LO["all_" + var]["per_bin"] if q["lo"] == lo)[k]
out, bad = {}, 0
for i, line in enumerate((ROOT / "code/paper_claims.txt").read_text().splitlines(), 1):
    line = line.strip()
    if not line or line[0] == "#":
        continue
    k, s, e = (t.strip() for t in line.split(" | ", 2))
    assert k not in out, "line %d: %s twice" % (i, k)
    try:
        v = float(eval(e))
    except Exception as x:
        v = None
        print("line %d %s: %s %s" % (i, k, type(x).__name__, x))
    tol = 0.5 * 10.0 ** -(len(s.split(".")[1]) if "." in s else 0) * 1.0001
    ok = v is not None and abs(v - float(s)) <= tol
    bad += not ok
    out[k] = dict(printed=s, value=v, source=e, ok=ok)
    if not ok:
        print("DIFFERS %-34s printed %s, results give %s" % (k, s, v))
(ROOT / "results/paper_numbers.json").write_text(json.dumps(out, indent=1))
print(len(out), "numbers checked,", bad, "differ")
sys.exit(bad > 0)
