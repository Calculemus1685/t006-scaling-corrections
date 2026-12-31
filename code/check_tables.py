"""Consistency checks of the transcribed SLAC-214 tables (no second look at the page).

1. The printed systematic error is a fixed fraction of the cross-section (5.0 to 5.2 per cent at low W): checks digits and exponents.
2. W rises in steps.  3. FINAL/RAW is a smooth function of W in each spectrum; relative statistical errors of RAW and FINAL are related.
Writes data/slac214_hydrogen.csv and results/table_checks.json.
"""
import csv, json, math, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent


def value(tok):
    m, e = tok.split("e")
    sign = -1 if m[0] == "-" else 1
    m = m.lstrip("-")
    return sign * float("0." + m) * 10 ** int(e), 10.0 ** (int(e) - len(m))   # value, unit of last digit


def read(kind):
    out = {}
    for f in sorted((ROOT / "data/transcription").glob(f"r214_{kind}_*.txt")):
        key = None
        for line in f.read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            if line.startswith("@"):
                key = tuple(float(v) for v in line.split()[1:])
                out.setdefault(key, [])
                continue
            w, s, st, sy = line.split()
            out[key].append((float(w), *value(s), *value(st), *value(sy)))
    return out


def main():
    raw, fin = read("raw"), read("final")
    flags, rows, ratios = [], [], []
    for kind, d in (("raw", raw), ("final", fin)):
        for (e, th), pts in d.items():
            last = 0
            for w, s, us, st, ust, sy, usy in pts:
                lo, hi = (0.0497, 0.0527) if w < 3.9 else (0.0480, 0.062)
                low = (sy - 0.55 * usy) / (abs(s) + 0.5 * us)
                high = (sy + 0.55 * usy) / (abs(s) - 0.5 * us)
                if high < lo or low > hi:
                    flags.append([kind, e, th, w, "syst/sigma %.4f" % (sy / abs(s))])
                if w <= last:
                    flags.append([kind, e, th, w, "W order"])
                step = w - last
                if last and w < 2.0 and min(abs(step / 0.01985 - k) for k in range(1, 12)) > 0.08:
                    flags.append([kind, e, th, w, "W step %.3f" % step])
                last = w
                rows.append([kind, e, th, w, s, st, sy])
    for key, pts in fin.items():
        r = {p[0]: p for p in raw[key]}
        q = []
        for p in pts:
            if p[0] not in r:
                flags.append(["final", *key, p[0], "W not in RAW"]); continue
            a = r[p[0]]
            q.append((p[0], p[1] / a[1], p[3] / a[3], a[2] / abs(a[1]) + p[2] / abs(p[1]), a[4] / a[3] + p[4] / p[3]))
        for i in range(1, len(q) - 1):
            w, c, t, uc, ut = q[i]
            (w0, c0, *_), (w1, c1, *_) = q[i - 1], q[i + 1]
            mid = c0 + (c1 - c0) * (w - w0) / (w1 - w0)
            if w > 1.25 and abs(c / mid - 1) > 0.04 + uc:
                flags.append(["ratio", *key, w, "final/raw %.3f, neighbours %.3f" % (c, mid)])
        ratios.append({"E": key[0], "theta": key[1], "W": [a[0] for a in q], "final_over_raw": [round(a[1], 4) for a in q]})
    with open(ROOT / "data/slac214_hydrogen.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["table", "E_GeV", "theta_deg", "W_GeV", "sigma_pb_per_GeV_sr", "stat", "syst"])
        for r in rows:
            wr.writerow(r[:4] + ["%.4g" % v for v in r[4:]])
    n = {k: sum(len(v) for v in d.values()) for k, d in (("raw", raw), ("final", fin))}
    (ROOT / "results/table_checks.json").write_text(json.dumps(
        {"points": n, "spectra": {k: len(d) for k, d in (("raw", raw), ("final", fin))}, "flags": flags, "ratios": ratios}, indent=1))
    print(n, len(flags), "flags")
    for f in flags:
        print(*f)


if __name__ == "__main__":
    main()
