"""Gate G3: the three largest corrections quoted by Miller (SLAC-129, pages 52-53): total factor and share of the elastic tail.

The cross-section is the smooth fit to Mestayer's corrected spectra, so the shape of the assumed cross-section is not Miller's own.
Writes results/gate3.json.
"""
import json
from pathlib import Path
import radiation as rad
import spectra as sp

ROOT = Path(__file__).resolve().parent.parent
TB, TA = 0.0052, 0.0126                 # SLAC-129, page 19
POINTS = [(18.0, 17.0, 2.0, 0.54, 0.18), (26.0, 18.03, 1.75, 0.70, 0.11), (34.0, 15.0, 1.5, 0.78, 0.11)]
smooth = sp.Smooth(sp.slac214("final"))
out = []
for th, e, ep, c, t in POINTS:
    sig = sp.Interpolated(smooth, {}, th, use_ratio=False)
    tail = rad.elastic_tail(e, ep, th, TB, TA)
    q2, nu, w2 = rad.kinematics(e, ep, th)
    row = dict(theta=th, E=e, Ep=ep, W=round(w2 ** 0.5, 3), Q2=round(q2, 3), x=round(q2 / (2 * rad.MP * nu), 3), printed_factor=c, printed_tail=t)
    for name, f in (("stein", rad.radiate), ("miller", rad.radiate_miller)):
        tot = f(sig, e, ep, th, TB, TA) + tail
        row[name] = dict(factor=round(float(sig(e, ep)) / tot, 3), tail_share=round(tail / tot, 3))
        row[name]["passed"] = abs(row[name]["factor"] - c) <= 0.05 and abs(row[name]["tail_share"] - t) <= 0.02
    out.append(row)
    print(row, flush=True)
(ROOT / "results/gate3.json").write_text(json.dumps(out, indent=1, default=lambda v: v.item()))
