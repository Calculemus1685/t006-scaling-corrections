"""Gate G1: elastic tail of SLAC-PUB-1528, Table XIV (hydrogen, 4 degrees): Raw minus Raw-Tails. Writes results/gate1.json."""
import csv, json
from pathlib import Path
import radiation as rad
ROOT = Path(__file__).resolve().parent.parent
TB, TA = 0.005459, 0.011129
rows = [r for r in csv.DictReader(open(ROOT / "data/stein_table14_hydrogen.csv"))]
out = []
for r in rows:
    if not r["raw_minus_tail"]:
        continue
    e, w = float(r["E_GeV"]), float(r["W_GeV"])
    ep = rad.eprime(e, w, 4.0)
    raw, tail = float(r["raw"]), float(r["raw"]) - float(r["raw_minus_tail"])
    c = {k: rad.elastic_tail(e, ep, 4.0, TB, TA, **a) / 1e6 for k, a in
         dict(squared={"form": "squared"}, linear={"form": "linear"}, dipole={"form": "dipole"}, no_proton={"form": "squared", "rt": False},
              peaking={"form": "squared", "peak": True}).items()}
    big = tail / raw >= 0.05
    lim = 0.05 * tail + 0.0007 if big else 0.005 * raw + 0.0007       # rounding of two numbers of three decimals
    out.append(dict(E=e, W=w, Ep=round(ep, 3), raw=raw, tail_printed=round(tail, 4), **{k: round(v, 4) for k, v in c.items()}, limit=round(lim, 5),
                    passed={k: abs(v - tail) <= lim for k, v in c.items()}))
for o in out:
    print(o["E"], o["W"], o["Ep"], o["tail_printed"], *["%s %.3f" % (k, o[k] / o["tail_printed"]) for k in ("squared", "linear", "dipole", "no_proton", "peaking")], o["passed"]["squared"], o["passed"]["linear"])
summary = {k: sum(o["passed"][k] for o in out) for k in ("squared", "linear", "dipole", "no_proton", "peaking")}
print(len(out), summary)
(ROOT / "results/gate1.json").write_text(json.dumps({"unit": "microbarn/GeV/sr", "points": out, "passed": summary, "n": len(out)}, indent=1))
