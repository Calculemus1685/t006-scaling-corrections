"""The historical unfolding from different starting assumptions (METHOD.md, section 6). Writes results/unfold.json and results/corrected.csv.

Iterated: correct with an assumed F2, fit the free form (p = b0 + b1 z + b2 z^2, z = x') to the result, repeat until no point moves by more than 0.2%.
One pass: the corrected spectra of one angle are the solution of a linear system; only beam energies below the lowest measured one need an assumption.
"""
import csv, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import least_squares
import fit, kernel, radiation as rad, slopes, spectra as sp


def free_fit(q2, w, f2, err, b0=(0.0, 0.0, 0.0), fixed=None):
    """Free form (or family A with fixed p) fitted to values of F2. Returns a function."""
    def lin(b):
        a = np.array(fit.basis("A", fixed if fixed is not None else tuple(b), "xp", q2, w)).T / err[:, None]
        c = np.linalg.lstsq(a, f2 / err, rcond=None)[0]
        return c, a @ c - f2 / err
    b = fixed if fixed is not None else tuple(least_squares(lambda b: lin(b)[1], b0, x_scale=[0.1, 0.5, 1.0]).x)
    return fit.f2_of("A", b, "xp", lin(b)[0]), b


def iterate(d, k, start, fixed=None, rounds=30, slope=None):
    net = (d["raw"] - d["tail"]) / d["unit"]
    rel = np.hypot(np.hypot(d["stat"], fit.PRIOR["point"] * d["raw"]) / (d["raw"] - d["tail"]), 0.03)
    f2, b, old, hist = start, (0.0, 0.0, 0.0), None, []
    for i in range(1, rounds + 1):
        new = net * f2(d["q2"], d["w"]) * d["unit"] / k.sum(f2(k.q2, k.w))
        step = float(np.max(abs(new / old - 1))) if old is not None else None
        hist.append((new, step))
        if step is not None and step < 0.002:
            break
        f2, b = free_fit(d["q2"], d["w"], new, rel * new, b, fixed)
        old = new
    return new, f2, hist, step is not None and step < 0.002


def one_pass(theta, smooth, shape, factor, full, wide):
    """All points of one angle, W >= 1.15. Unknown: ratio r of F2 to `smooth` at the measured points; linear in between at fixed W.

    The assumption fills beam energies below the lowest measured one (METHOD). With wide=True it also fills the region above that energy in which no
    spectrum of lower energy reaches the W needed; otherwise r of the next higher spectrum is used there.
    """
    spec = {e: s[s[:, 0] >= 1.15] for (e, th), s in sp.slac214("raw").items() if th == theta}
    es = sorted(spec)
    first = np.cumsum([0] + [len(spec[e]) for e in es])
    pts = [(e, float(rad.eprime(e, w, theta)), theta, sp.TBEFORE, sp.THICK[theta]) for e in es for w in spec[e][:, 0]]
    raw = np.concatenate([spec[e][:, 1] for e in es])
    k = kernel.Kernel(pts, full=False)
    kf = kernel.Kernel(pts) if full else None
    tail = np.array([rad.elastic_tail(*p) for p in pts])
    n = len(pts)
    m = np.zeros((n, n))
    base = smooth(k.q2, k.w)
    # W of each spectrum's grid, and Q2 of each spectrum at the W of the node
    q_at = np.array([rad.kinematics(e, rad.eprime(e, k.w, theta), theta)[0] for e in es])
    cover = np.array([k.w <= spec[e][-1, 0] + 1e-6 for e in es])
    q_at = np.where(cover & (q_at > 0), q_at, np.nan)
    lq = np.log(k.q2)
    lk = np.log(q_at)
    below = np.where(lk <= lq + 1e-9, lk, -np.inf); above = np.where(lk > lq + 1e-9, lk, np.inf)
    ib, ia = np.nanargmax(np.where(np.isnan(below), -np.inf, below), 0), np.nanargmin(np.where(np.isnan(above), np.inf, above), 0)
    lb, la = below[ib, np.arange(len(lq))], above[ia, np.arange(len(lq))]
    lb, la = np.where(np.isnan(lb), -np.inf, lb), np.where(np.isnan(la), np.inf, la)
    has_b, has_a = np.isfinite(lb), np.isfinite(la)
    t = np.where(has_b & has_a, (lq - np.where(has_b, lb, 0)) / np.where(has_b & has_a, np.where(has_a, la, 1) - np.where(has_b, lb, 0), 1), np.where(has_b, 0.0, 1.0))
    s2 = rad.s2(theta)
    nu = (k.w ** 2 - rad.MP ** 2 + k.q2) / (2 * rad.MP)
    beam = nu / 2 + np.sqrt(nu ** 2 / 4 + k.q2 / (4 * s2))
    filled = ~has_b & has_a if wide else (beam < es[0] - 1e-9) & has_a
    qa = np.exp(la[filled]) if wide else rad.kinematics(es[0], rad.eprime(es[0], k.w[filled], theta), theta)[0]          # where the assumption is tied to the data
    val = k.wt * base
    val[filled] = k.wt[filled] * smooth(qa, k.w[filled]) * factor * shape(k.q2[filled], k.w[filled]) / shape(qa, k.w[filled])
    for which, wgt in ((ib, np.where(has_b, 1 - t, 0.0)), (ia, np.where(has_a, t, 0.0))):
        for j, e in enumerate(es):
            s = (which == j) & (wgt != 0)
            g = spec[e][:, 0]
            i = np.clip(np.searchsorted(g, k.w[s]) - 1, 0, len(g) - 2)
            u = np.clip((k.w[s] - g[i]) / (g[i + 1] - g[i]), 0, 1)
            np.add.at(m, (k.idx[s], first[j] + i), val[s] * wgt[s] * (1 - u))
            np.add.at(m, (k.idx[s], first[j] + i + 1), val[s] * wgt[s] * u)
    assert (has_a | has_b).all()
    extra = kf.sum(smooth(kf.q2, kf.w)) - k.sum(base) if full else 0.0
    r = np.linalg.solve(m, raw - tail - extra)
    share = np.bincount(k.idx, np.where(filled, val, 0), n) / (raw - tail)
    out = {}
    for i, (e, ep, *_x) in enumerate(pts):
        q2, _, w2 = rad.kinematics(e, ep, theta)
        out[e, theta, round(float(np.sqrt(w2)), 3)] = (float(r[i] * smooth(q2, np.sqrt(w2))), float(share[i]))
    return out


def main():
    d = kernel.points()
    with ProcessPoolExecutor(10) as ex:
        k = kernel.Kernel(kernel.args(d), ex)
    net = (d["raw"] - d["tail"]) / d["unit"]
    rel = np.hypot(np.hypot(d["stat"], fit.PRIOR["point"] * d["raw"]) / (d["raw"] - d["tail"]), 0.03)
    starts = {"p=%g" % p: free_fit(d["q2"], d["w"], net, rel * net, fixed=p)[0] for p in (0, 1, 2, 4)}
    starts["F2 constant"] = lambda q, w: 0.3 * (np.asarray(w) > rad.WTH)
    starts["uncorrected data"] = free_fit(d["q2"], d["w"], net, rel * net)[0]
    main_region = d["q2"] >= 1
    runs = {s: iterate(d, k, f) for s, f in starts.items()}
    ref_f2 = runs["p=0"][1]
    hard = k.sum(ref_f2(k.q2, k.w), k.om > fit.HARD) / k.sum(ref_f2(k.q2, k.w))
    cov = slopes.covariance(d, hard)

    def n_of(v, f2, var="x"):
        r = slopes.common(d["x" if var == "x" else "xp"], d["q2"], v, f2, main_region, cov, var)
        return r["n"], r["err"]
    out = dict(points=len(net), points_main=int(main_region.sum()), iterated={})
    ref = runs["p=0"][0]
    for s, (v, f2, hist, ok) in runs.items():
        n, err = n_of(v, f2)
        dev = abs(v / ref - 1)
        hs = [round(n_of(h[0], f2)[0], 4) for h in hist]
        out["iterated"][s] = dict(converged=ok, rounds=len(hist), n=round(n, 4), err=round(err, 4), n_xprime=round(n_of(v, f2, "xp")[0], 4), n_by_round=hs, negative=int((v <= 0).sum()), median_diff=round(float(np.median(dev)), 5), max_diff=round(float(dev.max()), 5),
                                  first_round=dict(median_diff=round(float(np.median(abs(hist[0][0] / ref - 1))), 4), max_diff=round(float(abs(hist[0][0] / ref - 1).max()), 4)))
        print("%-17s rounds %2d %s n %.4f +- %.4f  against p=0: median %.5f max %.5f; after one round: median %.3f max %.3f, n by round %s" % (s, len(hist), ok, n, err, np.median(dev), dev.max(), *out["iterated"][s]["first_round"].values(), hs[:6]))
    fin = {(e, th, round(w, 3)): s for (e, th), t in sp.slac214("final").items() for w, s, _ in t}
    have = np.array([(e, th, round(w, 3)) in fin for e, th, w in zip(d["e"], d["th"], d["w"])])
    pub = np.array([fin.get((e, th, round(w, 3)), np.nan) for e, th, w in zip(d["e"], d["th"], d["w"])]) / d["unit"]
    q = (ref / pub)[have & (pub > 0)]
    out["against_published"] = dict(points=len(q), mean=round(float(q.mean() - 1), 4), rms=round(float(np.sqrt(((q - 1) ** 2).mean())), 4), worst=round(float((q - 1)[np.argmax(abs(q - 1))]), 4))
    use = np.where(pub > 0, pub, ref)
    out["n_published_corrected"] = round(n_of(use, ref_f2)[0], 4)
    print("against the published corrected values:", out["against_published"], "n of those", out["n_published_corrected"])
    # one pass
    shapes = {p: free_fit(d["q2"], d["w"], net, rel * net, fixed=p)[0] for p in (0, 4)}
    fills = [(p, c, True, wide) for wide in (False, True) for p in (0, 4) for c in (1.0, 0.5, 2.0)] + [(0, 1.0, False, False)]
    jobs = [(th, *f) for f in fills for th in (6.0, 15.0, 18.0)]
    global SM
    SM = (ref_f2, shapes)
    with ProcessPoolExecutor(10) as ex:
        got = list(ex.map(_one, jobs))
    out["one_pass"] = {}
    vals = {}
    for p, c, full, wide in fills:
        v, share = ref.copy(), np.zeros(len(ref))
        for (th, *key), g in zip(jobs, got):
            if tuple(key) == (p, c, full, wide):
                for i in np.where(d["th"] == th)[0]:
                    v[i], share[i] = g[d["e"][i], th, round(float(d["w"][i]), 3)]
        name = "p=%d x %g%s" % (p, c, (", wide" if wide else "") + ("" if full else ", peaking only"))
        vals[name] = v
        base = vals["p=0 x 1"]
        n, err = n_of(v, ref_f2)
        mr = np.isin(d["th"], (6.0, 15.0, 18.0)) & main_region
        al = np.isin(d["th"], (6.0, 15.0, 18.0))
        dev, dit = abs(v / base - 1), v / ref - 1
        j = int(np.argmax(np.where(al, dev, 0)))
        out["one_pass"][name] = dict(n=round(n, 4), err=round(err, 4), median_diff=round(float(np.median(dev[mr])), 5), max_diff=round(float(dev[mr].max()), 5), max_diff_all_Q2=round(float(dev[al].max()), 5), max_at=[float(d[q][j]) for q in ("e", "th", "w", "q2")],
                                     against_iterated_rms=round(float(np.sqrt((dit[al] ** 2).mean())), 4), filled_share_max=round(float(share.max()), 4), filled_share_above_1pct=int((share[al] > 0.01).sum()), negative=int((v <= 0).sum()))
        print("one pass, fill", name, out["one_pass"][name])
    lit = [v for q, v in vals.items() if "wide" not in q and "peaking" not in q]
    al = np.isin(d["th"], (6.0, 15.0, 18.0))
    spread = np.max([abs(v / vals["p=0 x 1"] - 1) for v in lit], 0)
    firm = al & main_region & (spread < 0.05)                       # extra: points that no filling moves by 5%
    res = {}
    for q, v in vals.items():
        r = slopes.common(d["x"], d["q2"], v, ref_f2, firm, cov)
        res[q] = round(r["n"], 4)
    r = slopes.common(d["x"], d["q2"], ref, ref_f2, firm, cov)
    rp = slopes.common(d["xp"], d["q2"], ref, ref_f2, firm, cov, "xp")
    every = slopes.common(d["x"], d["q2"], ref, ref_f2, main_region & al, cov)
    out["firm_points"] = dict(points=int(firm.sum()), of=int((al & main_region).sum()), lowest_Ep=round(float(d["ep"][firm].min()), 2), x=[round(float(d["x"][firm].min()), 3), round(float(d["x"][firm].max()), 3)], bins=r["bins"], n=res, err=round(r["err"], 4), n_iterated=round(r["n"], 4), n_iterated_xprime=round(rp["n"], 4), err_xprime=round(rp["err"], 4), n_iterated_all_points_of_these_angles=round(every["n"], 4))
    print("firm points", out["firm_points"])
    ns = [r["n"] for r in out["iterated"].values()]; no = [r["n"] for r in out["one_pass"].values()]
    out["n_range_iterated"], out["n_range_one_pass"] = [min(ns), max(ns)], [min(no), max(no)]
    out["b_final"] = [round(float(v), 4) for v in free_fit(d["q2"], d["w"], ref, rel * ref)[1]]
    (sp.ROOT / "results/unfold.json").write_text(json.dumps(out, indent=0))
    with open(sp.ROOT / "results/corrected.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["E_GeV", "theta_deg", "W_GeV", "Q2_GeV2", "x", "raw_pb_per_GeV_sr", "elastic_tail", "hard_share_of_inelastic", "F2_iterated", "F2_one_pass", "F2_published_corrected"])
        for i in range(len(ref)):
            wr.writerow([d["e"][i], d["th"][i], round(d["w"][i], 3), round(d["q2"][i], 4), round(d["x"][i], 5), d["raw"][i], "%.5g" % d["tail"][i], "%.4f" % hard[i], "%.5f" % ref[i], "%.5f" % vals["p=0 x 1"][i], "%.5f" % pub[i] if np.isfinite(pub[i]) else ""])


def _one(job):
    th, p, c, full, wide = job
    return one_pass(th, SM[0], SM[1][p], c, full, wide)


if __name__ == "__main__":
    main()
