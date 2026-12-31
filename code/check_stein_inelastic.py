"""Second check of the inelastic part, independent of SLAC-214: 4 degrees, SLAC-PUB-1528.

Corrected spectra of Appendix C (text layer of the PDF, 7 beam energies, split at the printed headings) are interpolated, radiated
and compared with Raw-Tails of Table XIV. The text layer has misread digits; points more than 12% off the running median of their neighbours are
dropped, so single values are not to be quoted. Needs the PDF (code/fetch_literature.py) and pdftotext. Writes results/check_stein_inelastic.json.
"""
import csv, json, re, subprocess
from pathlib import Path
import numpy as np
import radiation as rad
import spectra as sp

ROOT = Path(__file__).resolve().parent.parent
TB, TA = 0.005459, 0.011129
ENERGIES = [4.499, 7.000, 9.993, 13.000, 16.0, 18.010, 20.005]


def increasing(c):
    """Longest run of points with rising W in reading order (the tables rise along each line); misread W values break the order."""
    best, prev = [1] * len(c), [-1] * len(c)
    for i in range(len(c)):
        for j in range(i):
            if c[j][0] < c[i][0] and best[j] + 1 > best[i]:
                best[i], prev[i] = best[j] + 1, j
    i, out = int(np.argmax(best)), []
    while i >= 0:
        out.append(c[i]); i = prev[i]
    return out[::-1]


def blocks():
    txt = subprocess.run(["pdftotext", "-layout", "-f", "106", "-l", "111", str(ROOT / "literature/pdf/pub1528/paper.pdf"), "-"], capture_output=True, text=True).stdout
    out = []
    for line in txt.splitlines():
        if "ydrogen" in line:                               # the seven printed headings, in the order of ENERGIES
            out.append([])
        line = line.replace("l.", "1.").replace("I.", "1.").replace("O.", "0.").replace("Z.", "2.")
        for w, s in re.findall(r"(?<![\d.])([1-5]\.\d{3})\s+(\d{1,2}\.\d{3})(?!\d)", line):
            if out:
                out[-1].append((float(w), float(s)))
    good = []
    for e, c in zip(ENERGIES, out):
        c = np.array(increasing(c))
        c = c[rad.eprime(e, c[:, 0], 4.0) > 0.3]
        med = np.array([np.median(c[max(0, i - 5):i + 6, 1]) for i in range(len(c))])
        k = (abs(c[:, 1] / med - 1) < 0.12) | (c[:, 0] < 1.4)
        good.append(c[k])
    return good


def binned(c, step=0.02):
    e = np.arange(1.08, c[-1, 0] + step, step)
    i = np.digitize(c[:, 0], e)
    return np.array([(c[i == k, 0].mean(), np.median(c[i == k, 1]) * 1e6, 0.02 * np.median(c[i == k, 1]) * 1e6) for k in np.unique(i)])


b = blocks()
print([(len(c), round(float(c[0, 0]), 2), round(float(c[-1, 0]), 2)) for c in b])
if len(b) == len(ENERGIES):
    data = {(e, 4.0): binned(c) for e, c in zip(ENERGIES, b)}
    smooth = sp.Smooth(data)
    print("fit p = %.2f chi2 %.0f / %d" % (smooth.p, smooth.chi2, smooth.n))
    sig = sp.Interpolated(smooth, data, 4.0)
    res = []
    for r in csv.DictReader(open(ROOT / "data/stein_table14_hydrogen.csv")):
        if not r["raw_minus_tail"]:
            continue
        e, w, m = float(r["E_GeV"]), float(r["W_GeV"]), float(r["raw_minus_tail"]) * 1e6
        ep = float(rad.eprime(e, w, 4.0))
        a, c = rad.radiate(sig, e, ep, 4.0, TB, TA), rad.radiate_miller(sig, e, ep, 4.0, TB, TA)
        res.append(dict(E=e, W=w, measured_minus_tail=m / 1e6, error=float(r["raw_err"]), stein_over_measured=round(float(a) / m, 3), miller_over_measured=round(float(c) / m, 3), corrected_over_measured=round(float(sig(e, ep)) / m, 3)))
        print(*res[-1].values())
    for k in ("stein_over_measured", "miller_over_measured"):
        d = np.array([r[k] - 1 for r in res]); print(k, "rms %.3f mean %.3f" % (np.sqrt((d ** 2).mean()), d.mean()))
    (ROOT / "results/check_stein_inelastic.json").write_text(json.dumps(res, indent=0))
