"""The figures of the paper -> report/figures/*.pdf; values drawn or quoted that are in no other result file -> results/figure_values.json. After disguise.py."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import csv, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.optimize import nnls
import fit, kernel, radiation as rad, slopes, spectra as sp

ROOT = sp.ROOT
OUT = ROOT / "report/figures"; OUT.mkdir(parents=True, exist_ok=True)
L = lambda n: json.loads((ROOT / "results" / (n + ".json")).read_text())
rows = lambda n: list(csv.DictReader(open(ROOT / n)))
BL, OR, AQ, INK, GR, SH = "#257de0", "#f47230", "#00a888", "#191919", "#666666", "#eef0f3"
BLUES = LinearSegmentedColormap.from_list("b", ["#d9eafd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e", "#071f42"])
plt.rcParams.update({"font.size": 9, "font.family": "serif", "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7, "legend.frameon": False, "legend.fontsize": 7.8,
                     "xtick.direction": "in", "ytick.direction": "in", "pdf.fonttype": 42, "axes.labelcolor": INK, "text.color": INK})
save = lambda f, n: (f.savefig(OUT / (n + ".pdf"), bbox_inches="tight", metadata={"CreationDate": None}), plt.close(f))
fv = {}


# ---------- 1. two measured spectra and what three assumptions predict for them ----------
def spectrum():
    d = kernel.points(True, 1.0)
    pick = [(19.5, 6.0), (19.5, 20.6)]
    grid = {}
    for e, th in pick:
        eb = d["e"][np.isclose(d["e"], e, atol=.2) & (d["th"] == th)][0]
        meas = [v for v in sp.slac214("raw")[(eb, th)][:, 0] if v >= 2]
        w = np.unique(np.r_[np.linspace(meas[0], meas[-1], 32), meas])          # the measured points themselves are on the grid: no interpolation in the ratios
        grid[(eb, th)] = (w, [(float(eb), float(rad.eprime(eb, v, th)), th, sp.TBEFORE, sp.THICK[th]) for v in w])
    with ProcessPoolExecutor(10) as ex:
        k = kernel.Kernel(kernel.args(d), ex)
        kg = {q: kernel.Kernel(v[1], ex) for q, v in grid.items()}
    y, sig = d["raw"], fit.errors(d)
    held = dict(tail=1e-6, hard=1e-6, height=1e-6, trend=1e-8, overall=1e-6)      # every spectrum at its printed height, both tails as calculated
    fw = L("forward")["main"]["assumptions"]
    get = lambda l: next(r for r in fw if r["label"] == l and r["var"] == "xp" and r["kind"] == "A")
    cases = [("nearly scaling (best)", tuple(fw[0]["power"]), BL, "-"), ("falls with slope 1", 1, OR, (0, (5, 2))), ("falls like elastic scattering", 4, AQ, (0, (1.2, 1.2)))]
    f, ax = plt.subplots(2, 2, figsize=(6.6, 4.9), sharex="col", gridspec_kw=dict(height_ratios=[1.7, 1], hspace=.07, wspace=.26))
    allraw = sp.slac214("raw")
    fv["spectra"] = {}
    for name, p, col, ls in cases:
        r = fit.solve(d, fit.matrices(k, "A", p, "xp"), y, sig, held)
        f2 = fit.f2_of("A", p, "xp", r["a"])
        if (f2(np.r_[k.q2, d["q2"]], np.r_[k.w, d["w"]]) <= 0).any():       # a negative F2 has no meaning: coefficients >= 0 instead
            m = sum(fit.matrices(k, "A", p, "xp")); norm = np.abs(m).max(0)
            a, c2 = nnls(m / norm / sig[:, None], (y - d["tail"]) / sig)
            r = dict(a=a / norm, g=1.0, chi2=c2 ** 2); f2 = fit.f2_of("A", p, "xp", r["a"])
        n = float(np.mean(fit.slope(f2, d["x"], d["q2"])))
        info = dict(chi2=round(r["chi2"], 0), n_eff=round(n, 2))
        for j, (q, kk) in enumerate(kg.items()):
            w, pts = grid[q]
            tail = np.array([rad.elastic_tail(*t) for t in pts])
            m = kk.sum(f2(kk.q2, kk.w) * np.where(kk.low, r["g"], 1)) + tail
            ax[0, j].plot(w, m / 1e3, color=col, ls=ls, lw=1.7, label=name if j == 0 else None, zorder=2)
            D = allraw[q]; s = D[:, 0] >= 2
            ww, yy, ee = D[s, 0], D[s, 1], np.hypot(D[s, 2], .015 * D[s, 1])
            ratio = yy / np.exp(np.interp(ww, w, np.log(m)))
            ax[1, j].plot(ww, ratio, color=col, ls=ls, lw=1.1, zorder=2)
            ax[1, j].plot(ww, ratio, "o^s"[[c[0] for c in cases].index(name)], color=col, ms=3.6, mec="white", mew=.4, zorder=3)
            info["%g deg" % q[1]] = [round(float(ratio.min()), 3), round(float(np.median(ratio)), 3), round(float(ratio.max()), 3)]
            if name == cases[0][0]:
                ax[0, j].plot(w, tail / 1e3, color=GR, ls="-.", lw=.9, label="elastic tail alone" if j == 0 else None, zorder=1)
                ax[0, j].errorbar(ww, yy / 1e3, yerr=ee / 1e3, fmt="o", ms=3.8, color=INK, mec="white", mew=.4, elinewidth=.9, label="measured, uncorrected" if j == 0 else None, zorder=5)
                q2 = rad.kinematics(q[0], rad.eprime(q[0], ww, q[1]), q[1])[0]
                fv["spectra"]["Q2 %g deg" % q[1]] = [round(float(q2.min()), 2), round(float(q2.max()), 2)]
        fv["spectra"][name] = info
    for j, (q, _) in enumerate(grid.items()):
        a, b = ax[0, j], ax[1, j]
        a.set_yscale("log"); b.set_yscale("log"); b.axhline(1, color=INK, lw=.7)
        r = fv["spectra"]["Q2 %g deg" % q[1]]
        a.set_title("19.5 GeV, %g degrees\n$Q^2$ from %.1f to %.1f GeV$^2$" % (q[1], r[0], r[1]), fontsize=8.8)
        b.set_xlabel("mass of the final state $W$ (GeV)")
    ax[0, 0].set_ylabel("cross-section\n(nb per GeV and sr)"); ax[1, 0].set_ylabel("measured /\ncalculated")
    f.legend(*ax[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, .02), ncol=3)
    save(f, "spectra")


# ---------- 2. slope in each bin ----------
def bins():
    D, LO, MU = L("disguise"), L("lowcorr"), L("muons")
    far = next(r for r in D["assumptions"] if r["p"] == 4 and r["z"] == "xp")
    f, ax = plt.subplots(1, 2, figsize=(6.6, 3.5), sharey=True, gridspec_kw=dict(wspace=.08))
    for a, v, t in zip(ax, ("x", "xp"), ("at fixed $x$", "at fixed $x'$")):
        a.axhline(0, color=INK, lw=.8); a.axhline(LO["all_x"]["n_elastic"], color=AQ, lw=1.6, ls=(0, (1.2, 1.2)))
        c = LO["all_" + v]["per_bin"]; u = D["measured_uncorrected"][v]["bins"]; m = MU["comparison"][v]["muons"]["per_bin"]
        if v == "x":
            fr = far["radiated_full"]["bins"]
            a.plot([q[2] for q in fr], [q[3] for q in fr], "s-", color=AQ, ms=4, lw=1, mec="white", mew=.5, label="falling like elastic, radiated (calculated)")
        a.errorbar([q["z"] + .006 for q in c], [q["n"] for q in c], yerr=[q["err"] for q in c], fmt="o", ms=5, color=BL, mec="white", mew=.5, elinewidth=1.1, label="electrons, corrected")
        a.errorbar([q[2] - .006 for q in u], [q[3] for q in u], yerr=[q[4] for q in u], fmt="o", ms=5, color=BL, mfc="white", mew=1.1, elinewidth=.8, label="electrons, uncorrected")
        a.errorbar([q["z"] + .018 for q in m], [q["n"] for q in m], yerr=[q["err"] for q in m], fmt="^", ms=5, color=OR, mec="white", mew=.5, elinewidth=1.1, label="muons, corrected")
        a.set_xlabel("$x$" if v == "x" else "$x'$"); a.set_title(t, fontsize=9); a.set_ylim(-.55, 3.75); a.set_xlim(.03, .85)
        a.text(.84, 3.42, "elastic scattering", ha="right", fontsize=7.8, color=GR); a.text(.84, -.2, "exact scaling", ha="right", fontsize=7.8, color=GR)
    ax[0].set_ylabel("slope $n$ (fall with $Q^2$)")
    f.legend(*ax[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, .0), ncol=2)
    save(f, "slopes")


# ---------- 3. the kinematic plane ----------
def plane():
    t = rows("results/correction_map_final.csv"); g = lambda k: np.array([float(r[k]) for r in t])
    x, q, T, th, e = g("x"), g("Q2_GeV2"), g("T"), g("theta_deg"), g("E_GeV")
    f, a = plt.subplots(figsize=(6.3, 3.9))
    a.axhspan(.15, 1, color=SH, lw=0, zorder=0)
    for key in sorted(set(zip(e, th))):
        s = (e == key[0]) & (th == key[1]); o = np.argsort(x[s]); a.plot(x[s][o], q[s][o], color="#c9ccd1", lw=.6, zorder=1)
    l = T <= .2
    s = a.scatter(x[~l], q[~l], c=T[~l], cmap=BLUES, vmin=0, vmax=.8, s=26, ec="white", lw=.4, zorder=3)
    a.scatter(x[l], q[l], c=T[l], cmap=BLUES, vmin=0, vmax=.8, s=24, marker="^", ec=INK, lw=.45, zorder=3, label="at most a fifth ($T\\leq 0.2$)")
    b = T > .5; a.scatter(x[b], q[b], s=58, fc="none", ec=OR, lw=1.1, zorder=4, label="more than half ($T>0.5$)")
    a.set_xscale("log"); a.set_yscale("log"); a.set_ylim(.15, 25); a.set_xlim(.012, 1)
    a.set_xticks([.02, .05, .1, .2, .5, 1], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"]); a.set_yticks([.2, .5, 1, 2, 5, 10, 20], ["0.2", "0.5", "1", "2", "5", "10", "20"]); a.minorticks_off()
    a.set_xlabel("$x$"); a.set_ylabel("momentum transfer $Q^2$ (GeV$^2$)")
    a.text(.97, .165, "not used for slopes", ha="right", va="bottom", fontsize=7.8, color=GR)
    c = f.colorbar(s, ax=a, pad=.02); c.set_label("share $T$ of counts from other kinematics"); c.outline.set_visible(False)
    a.legend(loc="upper left", handletextpad=.3)
    save(f, "plane")


# ---------- 4. slope against the largest correction admitted ----------
def scan():
    LO, D, MU = L("lowcorr")["scans"], L("disguise"), L("muons")["comparison"]["x"]["muons"]
    f, (a, b) = plt.subplots(1, 2, figsize=(6.6, 3.3), sharey=True, gridspec_kw=dict(wspace=.08))
    def draw(ax, key, col, mk, name, last, dx=0, **kw):
        r = [q for q in LO[key] if q.get("n") is not None and q["limit"] < (1 if last > .5 else .5)] + [q for q in LO[key] if q["limit"] == 1]
        pos = [q["limit"] + dx if q["limit"] < 1 else last + dx for q in r]
        ax.errorbar(pos, [q["n"] for q in r], yerr=[q["err"] for q in r], fmt=mk + "-", ms=5, lw=.9, color=col, elinewidth=1.1, label=name, **kw)
        return pos, r
    pos, r = draw(a, "x:T", BL, "o", "electrons, fixed $x$", .8, mec="white", mew=.5)
    a.plot(pos, [q["exact_xprime"]["n"] for q in r], "D:", ms=4, lw=1, color=GR, mfc="white", label="exact scaling in $x'$, seen at fixed $x$")
    draw(a, "xp:T", BL, "s", "electrons, fixed $x'$", .8, dx=.012, mfc="white", mew=1.1)
    a.axhspan(MU["n"] - MU["err"], MU["n"] + MU["err"], color=OR, alpha=.25, lw=0, label="muons, fixed $x$ ($x$ 0.15 to 0.5)")
    a.set_xlabel("largest share $T$ admitted"); a.set_xlim(.12, .87); a.set_xticks([.2, .3, .5, .8], ["0.2", "0.3", "0.5", "all"])
    b.set_xscale("log")
    pos, r = draw(b, "x:c", BL, "o", None, .5, mec="white", mew=.5)
    b.plot(pos, [q["exact_xprime"]["n"] for q in r], "D:", ms=4, lw=1, color=GR, mfc="white")
    draw(b, "xp:c", BL, "s", None, .5, dx=0, mfc="white", mew=1.1)
    m = [q for q in D["muon_scan"] if q.get("n") is not None and q["limit"] <= .05]
    b.errorbar([q["limit"] * .93 for q in m], [q["n"] for q in m], yerr=[q["err"] for q in m], fmt="^-", ms=5, lw=.9, color=OR, mec="white", mew=.5, elinewidth=1.1, label="muons, fixed $x$")
    b.set_xlabel("largest net change $c$ admitted"); b.set_xlim(.007, .62); b.set_xticks([.01, .02, .05, .1, .2, .3, .5], ["0.01", "0.02", "0.05", "0.1", "0.2", "0.3", "all"]); b.minorticks_off()
    b.legend(loc="upper left")
    for q in (a, b): q.axhline(0, color=INK, lw=.8)
    a.set_ylim(-.15, .62); a.set_ylabel("slope $n$")
    f.legend(*a.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, .0), ncol=2)
    save(f, "scan")


# ---------- 5. price of a falling cross-section; the correction forgets its start ----------
def price():
    S, U, F = L("slope_limit"), L("unfold")["iterated"], L("forward")["main"]["assumptions"]
    f, (a, b) = plt.subplots(1, 2, figsize=(6.6, 3.2), gridspec_kw=dict(wspace=.3))
    s = [q for q in S if q["finished"]]
    a.plot([q["n_eff"] for q in s], [q["delta"] for q in s], "-", color=BL, lw=1.7, label="best function of this slope")
    p = [q for q in F if q["kind"] == "A" and q["label"] not in ("free", "z") and q["delta"] > 0]
    a.plot([q["n_eff"] for q in p], [q["delta"] for q in p], "o", color=BL, mfc="white", ms=4, mew=1, label="fixed in advance")
    a.axhline(25, color=INK, lw=.9, ls=(0, (5, 2))); a.axhline(9, color=GR, lw=.9, ls=":")
    a.text(3.5, 28, "excluded above", ha="right", va="bottom", fontsize=7.8, color=GR); a.text(3.5, 8, "allowed below", ha="right", va="top", fontsize=7.8, color=GR)
    a.set_yscale("log"); a.set_ylim(.03, 4e4); a.set_xlabel("mean slope $n$ of the assumption"); a.set_ylabel(r"loss of agreement $\Delta$"); a.legend(loc="lower right")
    for (k, name), c, ls, mk in zip((("p=0", "scaling"), ("p=1", "slope near 1"), ("p=2", "slope near 2"), ("p=4", "like elastic")), (BL, OR, GR, AQ), ("-", (0, (5, 2)), "-.", (0, (1.2, 1.2))), "o^Ds"):
        v = U[k]["n_by_round"]; b.plot(range(1, len(v) + 1), v, color=c, ls=ls, marker=mk, ms=4.5, mec="white", mew=.4, lw=1.4, label=name)
    b.axhline(0, color=INK, lw=.6); b.set_xlabel("round of the correction"); b.set_ylabel("slope $n$ after this round"); b.legend(title="start", loc="lower right", title_fontsize=7.8); b.set_xticks(range(1, 10))
    save(f, "price")


def example():                                               # what the slope means, in one bin
    q = next(q for q in L("lowcorr")["all_x"]["per_bin"] if q["lo"] == .5)
    w = [float(rad.w_elastic(v)[1]) for v in q["Q2"]]
    fv["example_bin"] = dict(x=[q["lo"], q["hi"]], Q2=q["Q2"], fall_of_F2=round((q["Q2"][1] / q["Q2"][0]) ** q["n"], 2), fall_of_elastic=round(w[0] / w[1], 0))


if __name__ == "__main__":
    example(); spectrum(); bins(); plane(); scan(); price()
    (ROOT / "results/figure_values.json").write_text(json.dumps(fv, indent=1)); print(json.dumps(fv, indent=1))
