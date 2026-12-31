"""Miller's corrections again, with his own corrected cross-sections (SLAC-PUB-815, Table I) as input.

a) elastic tail in absolute size at the three points of SLAC-129, pages 52-53: printed share x (corrected cross-section / printed factor);
b) the correction along the line E = 18.03 GeV, 26 degrees, against SLAC-PUB-815, Fig. 2(b).
Writes results/gate3_line.json.
"""
import json
from pathlib import Path
import numpy as np
import radiation as rad
import spectra as sp

ROOT = Path(__file__).resolve().parent.parent
TB, TA = 0.0052, 0.0126


def table():
    out, key = {}, None
    for l in (ROOT / "data/transcription/pub815_table1.txt").read_text().splitlines():
        if l.startswith("@"):
            th, e = map(float, l.split()[1:])
            key = (e, th)
        elif l and l[0] != "#":
            ep, s, d = map(float, l.split())
            w = np.sqrt(rad.kinematics(key[0], ep, key[1])[2])
            out.setdefault(key, []).append((w, 10 * s, 10 * d))
    return {k: np.array(sorted(v)) for k, v in out.items()}


def main():
    t = table()
    smooth = sp.Smooth(t)
    print("fit to SLAC-PUB-815: p = %.2f, chi2 %.0f / %d" % (smooth.p, smooth.chi2, smooth.n))
    res = {"tails": [], "line": []}
    for th, e, ep, c, share in ((18.0, 17.0, 2.0, 0.54, 0.18), (26.0, 18.03, 1.75, 0.70, 0.11), (34.0, 14.996, 1.5, 0.78, 0.11)):
        d = t[(e, th)]
        w = np.sqrt(rad.kinematics(e, ep, th)[2])
        i = int(np.argmin(abs(d[:, 0] - w)))
        printed = share * d[i, 1] / c
        tail = rad.elastic_tail(e, ep, th, TB, TA)
        row = dict(theta=th, E=e, Ep=ep, corrected=round(d[i, 1], 1), error=round(d[i, 2], 1), tail_from_print=round(printed, 1), rounding=round(printed * 0.5 / (100 * share), 1), tail_calculated=round(tail, 1), ratio=round(tail / printed, 3))
        res["tails"].append(row)
        print(row)
    fig = json.loads((ROOT / "data/pub815_fig2b.json").read_text())
    sig = sp.Interpolated(smooth, t, 26.0)
    sig0 = sp.Interpolated(smooth, {}, 26.0, use_ratio=False)
    for ep, f in zip(fig["Eprime_GeV"], fig["final_over_measured"]):
        tail = rad.elastic_tail(18.03, ep, 26.0, TB, TA)
        r = dict(Ep=ep, printed=f)
        for n, fn, s in (("miller", rad.radiate_miller, sig), ("stein", rad.radiate, sig), ("miller_smooth", rad.radiate_miller, sig0)):
            r[n] = round(float(s(18.03, ep)) / (fn(s, 18.03, ep, 26.0, TB, TA) + tail), 3)
        res["line"].append(r)
        print(r)
    for n in ("miller", "stein", "miller_smooth"):
        d = np.array([r[n] - r["printed"] for r in res["line"]])
        res["rms_" + n] = round(float(np.sqrt((d ** 2).mean())), 4)
        print(n, "rms", res["rms_" + n], "mean %.3f max %.3f" % (d.mean(), d[np.argmax(abs(d))]))
    (ROOT / "results/gate3_line.json").write_text(json.dumps(res, indent=0, default=float))


if __name__ == "__main__":
    main()
