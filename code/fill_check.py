"""Extra, not in METHOD.md: do the uncorrected data at other angles allow the fillings of the one-pass unfolding? After unfold.py.

The filled region of 15 and 18 degrees (beam energy below 13.3 and 6.5 GeV) has been measured at 6 and 10 degrees. Filling = smooth function at the lowest beam
energy times the assumed fall to lower Q2 at the same W. Compared with F2 (iterated) at the measured points. Also n of the points that need no filling.
"""
import csv, json
import numpy as np
import fit, kernel, radiation as rad, slopes, spectra as sp, unfold

d = kernel.points()
net = (d["raw"] - d["tail"]) / d["unit"]
rel = np.hypot(np.hypot(d["stat"], fit.PRIOR["point"] * d["raw"]) / (d["raw"] - d["tail"]), 0.03)
f2 = np.array([float(r["F2_iterated"]) for r in csv.DictReader(open(sp.ROOT / "results/corrected.csv"))])
smooth = unfold.free_fit(d["q2"], d["w"], f2, rel * f2)[0]
shapes = {p: unfold.free_fit(d["q2"], d["w"], net, rel * net, fixed=p)[0] for p in (0, 4)}
out = []
for th, low in ((15.0, 13.3), (18.0, 6.5)):
    nu = d["nu"]; s2 = rad.s2(th)
    beam = nu / 2 + np.sqrt(nu ** 2 / 4 + d["q2"] / (4 * s2))
    ep_low = rad.eprime(low, d["w"], th)
    s = (d["th"] < th) & (beam < low) & (ep_low > 0.5)
    q0 = rad.kinematics(low, ep_low[s], th)[0]
    for p in (0, 4):
        g = smooth(q0, d["w"][s]) * shapes[p](d["q2"][s], d["w"][s]) / shapes[p](q0, d["w"][s])
        for c in (1.0, 0.5, 2.0):
            r = c * g / f2[s]
            err = np.hypot(rel[s], 0.05)
            out.append(dict(angle=th, below_GeV=low, fill="p=%d x %g" % (p, c), points=int(s.sum()), Q2=[round(float(d["q2"][s].min()), 2), round(float(d["q2"][s].max()), 2)], median_ratio=round(float(np.median(r)), 3), min=round(float(r.min()), 3), max=round(float(r.max()), 3),
                            rms_sigma=round(float(np.sqrt((((r - 1) / err) ** 2).mean())), 1)))
            print(out[-1])
(sp.ROOT / "results/fill_check.json").write_text(json.dumps(out, indent=0))
