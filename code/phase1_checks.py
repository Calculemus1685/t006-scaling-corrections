"""Two checks made before the rules were fixed. No scaling result is computed here.

1. What the column 'measured cross section' of NMC (hep-ph/9610231, Table 3a) contains:
   one row is compared with the one-photon cross section built from its own F2 and R.
2. Which (x, Q2) the 14 hydrogen spectra of Mestayer's thesis (SLAC-214, Table III-5) reach.
Writes results/phase1_checks.json.
"""
import json, math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ALPHA, MP, MMU, HC2 = 1 / 137.036, 0.938272, 0.105658, 0.3893794e-3  # last: b GeV^2


def one_photon(x, q2, y, r, f2, e, m):
    """d2sigma/dx dQ2 in b/GeV^2."""
    return (4 * math.pi * ALPHA**2 * HC2 / q2**2 * f2 / x *
            (1 - y - q2 / (4 * e * e) + (1 - 2 * m * m / q2) * (y * y + q2 / e**2) / (2 * (1 + r))))


row = dict(x=0.0348, Q2=1.76, y=0.309, sigma_meas=6.482e-7, R=0.108, F2=0.3306, E=90.0)
born = one_photon(row["x"], row["Q2"], row["y"], row["R"], row["F2"], row["E"], MMU)
nmc = {"row": row, "one_photon_b_per_GeV2": born, "measured_over_one_photon": row["sigma_meas"] / born}

SETTINGS = {6.0: [7, 13.5, 16, 19.5], 10.0: [19.5], 15.0: [13.3, 16, 19.5],
            18.0: [6.5, 10.4, 13.3, 16, 19.5], 20.6: [19.5]}
reach = []
for th, energies in SETTINGS.items():
    s = math.sin(math.radians(th / 2)) ** 2
    for e in energies:
        for w in (2, 3, 4, 5):
            ep = (MP**2 + 2 * MP * e - w * w) / (2 * MP + 4 * e * s)
            if ep > 1:
                q2 = 4 * e * ep * s
                reach.append({"theta_deg": th, "E_GeV": e, "W_GeV": w, "Eprime_GeV": round(ep, 2),
                              "Q2_GeV2": round(q2, 2), "x": round(q2 / (2 * MP * (e - ep)), 3)})
out = ROOT / "results" / "phase1_checks.json"
out.write_text(json.dumps({"nmc_column": nmc, "reach": reach}, indent=1))
print("NMC measured/one-photon %.3f" % nmc["measured_over_one_photon"], len(reach), "kinematic points,",
      sum(len(v) for v in SETTINGS.values()), "spectra")
