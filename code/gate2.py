"""Gate G2: Mestayer's FINAL (corrected) spectra, interpolated and radiated, must return his RAW (uncorrected) ones.

Tests the code only: corrected data go in. Writes results/gate2.json.
"""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import radiation as rad
import spectra as sp

ROOT = Path(__file__).resolve().parent.parent


def one(key):
    e, th = key
    raw, fin = sp.slac214("raw"), sp.slac214("final")
    smooth = sp.Smooth(fin)
    sig = sp.Interpolated(smooth, fin, th)
    tb, ta = sp.TBEFORE, sp.THICK[th]
    f = {round(r[0], 3): r[1] for r in fin[key]}
    out = []
    for w, s, st in raw[key]:
        if round(w, 3) not in f or f[round(w, 3)] <= 0:
            continue
        ep = float(rad.eprime(e, w, th))
        tail = rad.elastic_tail(e, ep, th, tb, ta)
        tot, soft, bef, aft, hard = rad.radiate(sig, e, ep, th, tb, ta, parts=True, cuts=(0.1, 0.25, 0.5))
        tm, _, _, _, hm = rad.radiate_miller(sig, e, ep, th, tb, ta, parts=True, cuts=(0.1, 0.25, 0.5))
        add = rad.full_minus_peaking(smooth.f2, e, ep, th, tb, ta)
        q2, nu, _ = rad.kinematics(e, ep, th)
        out.append(dict(miller_over_raw=round((tm + tail) / s, 4), full_over_raw=round((tm + tail + add) / s, 4), E=e, theta=th, W=w, Ep=round(ep, 3), Q2=round(q2, 3), x=round(q2 / (2 * rad.MP * nu), 4), raw=s, stat=st,
                        final=f[round(w, 3)], final_over_raw=round(f[round(w, 3)] / s, 4), calc=float("%.5g" % (tot + tail)),
                        calc_over_raw=round((tot + tail) / s, 4), elastic_tail=float("%.4g" % tail), elastic_share=round(tail / s, 4),
                        unfold=round((s - tail) * float(sig(e, ep)) / tot / f[round(w, 3)], 4),
                        share={str(c): round((tail + h + add) / (tm + tail + add), 4) for c, h in hm.items()}))
    return out


def main():
    keys = sorted(sp.slac214("raw"), key=lambda k: (k[1], k[0]))
    with ProcessPoolExecutor(10) as ex:
        res = [p for r in ex.map(one, keys) for p in r]
    smooth = sp.Smooth(sp.slac214("final"))
    print("smooth fit p = %.2f, chi2 %.0f / %d" % (smooth.p, smooth.chi2, smooth.n))
    summ = {}
    for name, sel in (("W>=2, final/raw>0.5 (gate)", lambda r: r["W"] >= 2 and r["final_over_raw"] > 0.5), ("W>=2, final/raw<=0.5", lambda r: r["W"] >= 2 and r["final_over_raw"] <= 0.5),
                      ("W<2, statistical error below 5%", lambda r: r["W"] < 2 and r["stat"] < 0.05 * r["raw"] and r["W"] > 1.15)):
        q = [r for r in res if sel(r)]
        d = np.array([r["calc_over_raw"] - 1 for r in q])
        k = int(np.argmax(abs(d)))
        dm = np.array([r["miller_over_raw"] - 1 for r in q])
        df = np.array([r["full_over_raw"] - 1 for r in q])
        summ[name] = dict(full=dict(rms=round(float(np.sqrt((df ** 2).mean())), 4), mean=round(float(df.mean()), 4), beyond_10=int((abs(df) > 0.1).sum())), miller=dict(rms=round(float(np.sqrt((dm ** 2).mean())), 4), mean=round(float(dm.mean()), 4), beyond_10=int((abs(dm) > 0.1).sum())), n=len(q), rms=round(float(np.sqrt((d ** 2).mean())), 4), mean=round(float(d.mean()), 4), worst=round(float(d[k]), 4),
                          worst_at=[float(q[k][v]) for v in ("E", "theta", "W")], beyond_10=int((abs(d) > 0.1).sum()))
        print(name, summ[name])
    for key in keys:
        q = [r for r in res if (r["E"], r["theta"]) == key and r["W"] >= 2]
        print(key, " ".join("%.2f:%.3f/%.3f" % (r["W"], r["miller_over_raw"], r["full_over_raw"]) for r in q))
    (ROOT / "results/gate2.json").write_text(json.dumps(dict(summary=summ, smooth=dict(p=round(float(smooth.p), 3), a=[round(float(v), 4) for v in smooth.a], chi2=round(float(smooth.chi2), 1), n=smooth.n), points=res), indent=0))


if __name__ == "__main__":
    main()
