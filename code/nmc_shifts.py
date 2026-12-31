"""After the first review, not in METHOD.md: does the comparison with muons survive when the shifts between the NMC beam energies are undone? After muons.py. Writes results/nmc_shifts.json.

hep-ph/9610231v2, Table 2 and section 3.3: the data sets were shifted by -2.7% (90 GeV), +1.1% (120), +1.1 or -2.9% (200, large and small angle trigger), +1.7 or +2.0% (280), fitted together with SLAC and BCDMS.
Caption of Table 3: the errors of the incident and the scattered energy are independent between beam energies; the other three are common to all.
Here: shifts as printed, undone, and applied twice (in case the sign were meant the other way); R of the electrons 0.18 as in this work, or the values printed by NMC for the muons used for both.
"""
import json
import numpy as np
import muons as mu, slopes, spectra as sp

E, d, x, q, F2 = mu.e, mu.d, mu.x, mu.q, mu.nmc["F2"]
SHIFT = {"large": {90: -.027, 120: .011, 200: .011, 280: .017}, "small": {90: -.027, 120: .011, 200: -.029, 280: .020}}
fac = lambda t: np.array([1 + SHIFT[t][int(v)] for v in E])


def cov(energy_errors_common, height=0.02):
    m = np.diag((mu.nmc["F2_stat"] / F2) ** 2)
    same = (E[:, None] == E[None]) * 1.0
    for k in ("err_E_pct", "err_Eprime_pct", "err_acceptance_pct", "err_radiative_pct", "err_efficiency_pct"):
        v = mu.nmc[k] / 100
        m += np.outer(v, v) * (same if k in ("err_E_pct", "err_Eprime_pct") and not energy_errors_common else 1)
    return m + same * height ** 2


def select():
    m, el, me = np.zeros(len(x), bool), np.zeros(len(d["x"]), bool), d["q2"] >= 1
    for lo, hi in ((.15, .2), (.2, .3), (.3, .4), (.4, .5)):                    # as in muons.py
        se = me & (d["x"] >= lo) & (d["x"] < hi)
        sm = (x >= lo) & (x < hi) & (q >= d["q2"][se].min() * .999) & (q <= d["q2"][se].max() * 1.001)
        m |= sm; el |= se & (d["q2"] >= q[sm].min() / 1.3) & (d["q2"] <= q[sm].max() * 1.3)
    return m, el


sm, se = select()
el = slopes.common(d["x"], d["q2"], mu.c["F2_iterated"], mu.smooth, se, mu.cov_e, "x", detail=True)
ref = json.loads((sp.ROOT / "results/muons.json").read_text())["comparison"]["x"]
out = dict(points_by_energy={str(int(v)): int((sm & (E == v)).sum()) for v in np.unique(E)}, R_nmc=[round(float(mu.nmc["R"][sm].min()), 3), round(float(mu.nmc["R"][sm].max()), 3)], y=[round(float(mu.y[sm].min()), 3), round(float(mu.y[sm].max()), 3)], electrons=[round(el["n"], 3), round(el["err"], 3)], variants={})
y, R = mu.y, mu.nmc["R"]
mass = 1 - 2 * mu.MMU ** 2 / q
flux = lambda r: 1 - y - q / (4 * E * E) + mass * (y * y + q / E ** 2) / (2 * (1 + r))
for name, f, common in (("as printed, energy errors common to all (first version)", F2, True), ("as printed", F2, False), ("shifts undone, large-angle trigger", F2 / fac("large"), False), ("shifts undone, small-angle trigger", F2 / fac("small"), False),
                        ("shifts applied twice", F2 * fac("large"), False), ("R = 0.18", F2 * flux(R) / flux(0.18), False), ("shifts undone, height known to 1%", F2 / fac("large"), (False, .01)), ("shifts undone, height free", F2 / fac("large"), (False, 1.0))):
    c = cov(*common) if isinstance(common, tuple) else cov(common)
    r = slopes.common(x, q, f, mu.smooth, sm, c, "x", detail=True)
    s = float((r["n"] - el["n"]) / np.hypot(r["err"], el["err"]))
    b = [round(float((a["n"] - b_["n"]) / np.hypot(a["err"], b_["err"])), 2) for a, b_ in zip(r["per_bin"], el["per_bin"])]
    out["variants"][name] = dict(n=round(r["n"], 3), err=round(r["err"], 3), chi2=round(r["chi2"], 1), dof=r["dof"], sigmas=round(s, 2), per_bin=[q_["n"] for q_ in r["per_bin"]], per_bin_sigmas=b)
    print("%-46s n %.3f +- %.3f chi2 %.1f/%d | to electrons %.2f sigma, bins %s" % (name, r["n"], r["err"], r["chi2"], r["dof"], s, b))
assert out["variants"]["as printed"]["n"] == ref["muons"]["n"]
print({k: v for k, v in out.items() if k != "variants"})
(sp.ROOT / "results/nmc_shifts.json").write_text(json.dumps(out, indent=0))
