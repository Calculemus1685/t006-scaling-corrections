"""Phase 4: the headline numbers a second time by a deliberately simple route (no covariance matrix, no shared code for the slope), and counts from the final map. Writes results/simple.json."""
import csv, json, math
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parent.parent
rows = lambda n: list(csv.DictReader(open(R / n)))
c, m = rows("results/corrected.csv"), rows("results/correction_map_final.csv")
col = lambda t, k: np.array([float(r[k] or "nan") for r in t])
M = 0.938256
E, th, W, F = (col(c, k) for k in ("E_GeV", "theta_deg", "W_GeV", "F2_iterated"))
raw, tail, pub = (col(c, k) for k in ("raw_pb_per_GeV_sr", "elastic_tail", "F2_published_corrected"))
s2 = np.sin(np.radians(th) / 2) ** 2
Ep = (M * M + 2 * M * E - W * W) / (2 * M + 4 * E * s2)
Q2, nu = 4 * E * Ep * s2, E - Ep
x, xp = Q2 / (2 * M * nu), Q2 / (Q2 + W * W)
mott = 3.8937937e8 / 137.03604 ** 2 * (1 - s2) / (4 * E * E * s2 * s2)
unit = mott / nu * (1 + 2 * s2 / (1 - s2) * (1 + nu ** 2 / Q2) / 1.18)
T, ratio, el = (col(m, k) for k in ("T", "corrected_over_uncorrected", "elastic_share"))
main = Q2 >= 1
EDGES = (0.06, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85)


def slope(z, f, sel):
    """ln F2 = height of the bin + (quadratic in ln(1 - z) common to all bins) - n ln Q2, equal weights."""
    b = np.digitize(z, EDGES) - 1
    ok = sel & (b >= 0) & (b < 9)
    for i in range(9):
        s = ok & (b == i)
        if s.sum() < 2 or Q2[s].max() < 1.5 * Q2[s].min():
            ok &= b != i
    u = np.unique(b[ok])
    a = np.column_stack([-np.log(Q2[ok])] + [(b[ok] == i) * 1.0 for i in u] + [np.log(1 - z[ok]) ** k for k in (1, 2, 3)])
    q, *_ = np.linalg.lstsq(a, np.log(f[ok]), rcond=None)
    r = np.log(f[ok]) - a @ q
    return round(float(q[0]), 3), round(float(math.sqrt(r @ r / (ok.sum() - a.shape[1]) * np.linalg.pinv(a.T @ a)[0, 0])), 3), int(ok.sum())


out = dict(all_x=slope(x, F, main), all_xprime=slope(xp, F, main), uncorrected_x=slope(x, raw / unit, main), uncorrected_xprime=slope(xp, raw / unit, main), tail_only_x=slope(x, (raw - tail) / unit, main),
           low_T_x=slope(x, F, main & (T <= 0.2)), low_T_xprime=slope(xp, F, main & (T <= 0.2)), published_x=slope(x, np.where(np.isfinite(pub), pub, F), main))
near = abs(ratio - 1) <= 0.05
pr = pub * unit / raw
fin = np.isfinite(pr)
out["counts"] = dict(points=len(T), main=int(main.sum()), T_le_02=int((T <= 0.2).sum()), T_gt_05=int((T > 0.5).sum()), T_max=round(float(T.max()), 3), T_median=round(float(np.median(T)), 3), factor_near_1=int(near.sum()), factor_near_1_T_above_02=int((near & (T > 0.2)).sum()),
                     published_near_1=int((fin & (abs(pr - 1) <= 0.05)).sum()), published_near_1_T_above_02=int((fin & (abs(pr - 1) <= 0.05) & (T > 0.2)).sum()), published_factor=[round(float(np.nanmin(pr)), 2), round(float(np.nanmax(pr)), 2)], published_points=int(fin.sum()), published_below_08=int((pr[fin] < 0.8).sum()),
                     our_factor=[round(float(ratio.min()), 2), round(float(ratio.max()), 2)], elastic_share_max=round(float(el.max()), 3), T_gt_05_at_6deg=int(((T > 0.5) & (th == 6)).sum()), x_min_T_le_02=round(float(x[T <= 0.2].min()), 3), T_gt_05_in_main=int(((T > 0.5) & main).sum()))
d = F / pub - 1
corner = fin & (th == 6) & (Ep < 5.2)
out["against_published"] = dict(corner_points=int(corner.sum()), corner_in_main=int((corner & main).sum()), corner_rms=round(float(np.sqrt((d[corner] ** 2).mean())), 3), rest_points=int((fin & ~corner).sum()), rest_rms=round(float(np.sqrt((d[fin & ~corner] ** 2).mean())), 4), rest_worst=round(float(abs(d[fin & ~corner]).max()), 3))
print(json.dumps(out, indent=1))
(R / "results/simple.json").write_text(json.dumps(out, indent=1))
