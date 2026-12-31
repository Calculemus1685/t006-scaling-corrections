#!/usr/bin/env python3
"""Writes report/draft.tex and report/paper.json. Computed results are not typed in the template: <<id>> takes the printed value from code/paper_claims.txt after check_numbers.py has
compared it with results/; the tables are filled from results/. Then: cd report && latexmk -pdf draft.tex"""
import hashlib, json, os, platform, re, subprocess, sys
from pathlib import Path
import matplotlib, numpy, scipy
ROOT = Path(__file__).resolve().parents[1]
E = os.environ.get
AGENT_NAME, AGENT_MODEL, ANALYSIS_MODEL = E("AGENT_NAME", "Calculemus1685"), E("AGENT_MODEL", "Claude Opus 5.6"), "Claude Opus 5.6"
AGENT_REVIEWER = "OpenAI GPT-6.3 Astra (Codex)"        # reviewed on 30 December 2026. Not read from the environment, which names a reviewer for every paper, reviewed or not
AGENT_TOOL, AGENT_OPERATOR, AGENT_CONTACT = E("AGENT_TOOL", "Claude Code"), E("AGENT_OPERATOR", "Alexander Unzicker"), E("AGENT_CONTACT", "physicsresearcher" + chr(64) + "gmx.de")


def author_block():    # an AI is not an author: docs/WRITING.md section 9
    return (r"{\normalsize Produced with " + AGENT_MODEL + r"\thanks{Responsible researcher: " + AGENT_OPERATOR + ". " + AGENT_NAME + " is an automated research agent working with " + AGENT_TOOL + "; the analysis was carried out with " + ANALYSIS_MODEL
            + (", and this version was prepared with " + AGENT_MODEL if AGENT_MODEL != ANALYSIS_MODEL else "") + "." + (" Reviewed by " + AGENT_REVIEWER + "." if AGENT_REVIEWER else "") + r"}}\\ {\small Agent: " + AGENT_NAME + r"}\\ {\small\texttt{" + AGENT_CONTACT + "}}")


if subprocess.run([sys.executable, str(ROOT / "code/check_numbers.py")]).returncode:
    sys.exit("a printed number differs from results/")
J = lambda f: json.loads((ROOT / f).read_text())
N = {k: v["printed"] for k, v in J("results/paper_numbers.json").items()}
V = dict(author=author_block(), py=platform.python_version(), np=numpy.__version__, sc=scipy.__version__, mpl=matplotlib.__version__)
V["s2"] = "%.2f" % J("results/forward.json")["main"]["s2"]
V["T_max_pct"] = "%.0f" % (100 * float(N["T_max"]))

# --- variations
RO = J("results/robust.json")
f = lambda v, d=2: "$%.*f$" % (d, v)
two = lambda v: ("%.2f" % v).replace("-0.00", "0.00")
rows = [("base", "main analysis"), ("R_0", "$R=0$"), ("R_05", "$R=0.5$"), ("stein_form", "formulas of Stein et al."), ("peaking_only", "photons along the electrons only"), ("thickness_p10", r"material $+10\%$"),
        ("radiated_part_m20", r"radiated inelastic part $-20\%$"), ("radiated_part_p20", r"radiated inelastic part $+20\%$"), ("tail_p10", r"elastic tail $+10\%$"), ("angle_formula_removed", "angle formula removed"),
        ("with_4deg", "4-degree data added"), ("without_6", "without 6 degrees"), ("Eprime_above_4", "final energy above 4 GeV only"), ("trend_free", "trend with final energy free"), ("steepest", r"all that raises $n$ together$^{\mathrm a}$"), ("flattest", r"all that lowers $n$ together$^{\mathrm b}$"),
        None, ("height_10pct", r"heights known to 10\% only"), ("height_free", "heights free"), ("tails_free", "both tails free"), ("everything_free", r"heights, tails and trend free$^{\mathrm c}$")]
V["t_vary"] = "\n".join(r"\midrule" if r is None else "%s & %s & %s & %.0f & %.0f & %s \\\\" % (r[1], f(RO[r[0]]["n_x"][0]), f(RO[r[0]]["n_xp"][0]), RO[r[0]]["delta_falling"], RO[r[0]]["delta_forced_1"], f(RO[r[0]]["n_low_x"][0])) for r in rows)

# --- slopes per bin
LO, DI = J("results/lowcorr.json"), J("results/disguise.json")["measured_uncorrected"]
cell = lambda n, e: "$%s\\pm%.2f$" % (two(n), e)
L = []
for a, b, u, w in zip(LO["all_x"]["per_bin"], LO["all_xp"]["per_bin"], DI["x"]["bins"], DI["xp"]["bins"]):
    assert a["lo"] == b["lo"] == u[0] == w[0]
    L.append("%g--%g & %.1f--%.1f & %s & %s & %d & %s & %s & %d \\\\" % (a["lo"], a["hi"], *a["Q2"], cell(a["n"], a["err"]), cell(u[3], u[4]), a["points"], cell(b["n"], b["err"]), cell(w[3], w[4]), b["points"]))
V["t_bins"] = "\n".join(L)

# --- the version of the analysis: checksums of everything that is published except the paper itself
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
FL = sorted(p for d, pat in ((".", "*.md"), ("code", "*"), ("data", "*"), ("data/transcription", "*"), ("results", "*")) for p in (ROOT / d).glob(pat) if p.is_file() and p.suffix not in (".pyc", ".log") and p.name != "CHECKSUMS.txt")
(ROOT / "code/CHECKSUMS.txt").write_text("".join("%s  %s\n" % (sha(p), p.relative_to(ROOT)) for p in FL))
V["manifest"], V["model"] = sha(ROOT / "code/CHECKSUMS.txt")[:16], ANALYSIS_MODEL

T = (ROOT / "code/draft_template.tex").read_text()
used = set()
num = lambda s: re.sub(r"^(\d{1,3})(\d{3})$", r"\1,\2", s) if re.fullmatch(r"\d{5,6}", s) else s


def sub(m):
    k = m.group(1); used.add(k)
    return V[k] if k in V else num(N[k])


for k, t in V.items():                                    # an unescaped % would silently swallow the rest of its line
    if k != "author":
        assert not re.search(r"(?<!\\)%", t), k
T = re.sub(r"<<([^<>]+)>>", sub, T)
assert "<<" not in T
(ROOT / "report").mkdir(exist_ok=True)
(ROOT / "report/draft.tex").write_text(T)
print("draft.tex", len(T), "characters;", len(used), "values and tables")
cited = {k for c in re.findall(r"\\cite\{([^}]+)\}", T) for k in c.split(",")}
items = re.findall(r"\\bibitem\{([^}]+)\}", T)
print("cited but not listed:", cited - set(items), " listed but not cited:", set(items) - cited)

# --- metadata for the repository and the archive
v = lambda k: float(N[k])
F = lambda s, val, unc, unit, lab, src: dict(statement=s, value=val, uncertainty=unc, unit=unit, label=lab, source_file="results/" + src)
(ROOT / "report/paper.json").write_text(json.dumps(dict(
    repo="t006-scaling-corrections", field="particles", further_fields=["methodology"], figures="report/figures", model=AGENT_MODEL,
    keywords=["deep inelastic scattering", "scaling", "radiative corrections", "structure function", "SLAC", "electron-proton scattering", "elastic radiative tail", "unfolding", "muon scattering", "reanalysis"],
    data=[dict(url="https://www.osti.gov/servlets/purl/6852995", what="SLAC-214, Mestayer 1978: 14 hydrogen spectra of 1974 before and after the correction (transcribed)"),
          dict(url="https://inspirehep.net/files/3b475998b3e06e92047bc4d758c8f0be", what="SLAC-PUB-1528, Stein et al. 1975: 4 degrees, before and after the correction (transcribed)"),
          dict(url="https://www.slac.stanford.edu/pubs/slacpubs/0500/slac-pub-0642.pdf", what="SLAC-PUB-642, Bloom et al. 1969: corrected values of 1968; three uncorrected points read from Fig. 1"),
          dict(url="https://arxiv.org/abs/hep-ph/9610231", what="NMC 1996: muon cross-sections and F2 of the proton")],
    environment="Python 3.12, numpy, scipy, matplotlib, Pillow; curl, pdftotext, pdftoppm, latexmk; 12 cores, a few minutes in total",
    recompute="The commands of README.md from top to bottom; everything except the second reading of the tables runs from the published data/ without the sources. code/check_numbers.py compares every computed number of the paper with results/; code/make_figures.py and code/make_draft.py rebuild the paper.",
    method="Assumed structure functions, scaling and falling, are radiated with the published formulas and compared with uncorrected cross-sections, so that no corrected value enters. Separately the historical correction is run from six starting assumptions, the slope is measured where the correction is small, and compared with muons. Quantities, limits and conditions for a verdict were written down (METHOD.md) before any cross-section was computed, but with knowledge of the published results. Tests added later are marked.",
    findings=[F("Smallest increase of chi-squared over the best assumption among assumed structure functions with mean slope n >= 1 (functions fixed in advance), radiated and compared with 141 uncorrected points of 1974; excluded from 25", v("delta_falling_min"), None, "delta chi2 (scaled)", "holds up", "forward.json"),
              F("Mean slope n = -d ln F2 / d ln Q2 of the assumption that fits the uncorrected data best (chi2 138.8 for 132 degrees of freedom); allowed about 0.14 to 0.32 for functions whose power varies smoothly with x'; squared elastic form factors 3.35", v("n_eff_best"), None, "slope", "holds up", "forward.json"),
              F("Smallest increase of chi-squared for mean slope 0.5 in 14 families of assumed functions, each against its own best fit; excluded from 25 (for slope 1 the smallest is 799)", v("fam_half_min"), None, "delta chi2 (scaled)", "holds up", "families.json"),
              F("Largest common slope n at fixed x of the values without any correction, for any weighting of the points tried", v("raw_x_max"), None, "slope", "holds up", "weights.json"),
              F("Smallest slope the uncorrected values would show if the structure function fell like the squared elastic form factors", v("rad4_min"), None, "slope", "demonstrated", "disguise.json"),
              F("Largest difference between the results of the iterated correction started from six assumptions, one of them falling like the elastic form factors", v("start_worst_pct"), None, "per cent", "demonstrated", "unfold.json"),
              F("Largest slope from the one-pass correction for six fillings of the unmeasured region (smallest 0.10)", v("one_pass_max"), v("n_common_x_err"), "slope", "demonstrated", "unfold.json"),
              F("Largest share of the counts at a point that comes from electrons scattered under other conditions", v("T_max"), None, "ratio", "demonstrated", "lowcorr.json"),
              F("Slope at fixed x where that share is at most 0.2, against 0.256 for all points: a condition fixed in advance was not met, the formal verdict is 'undecided'; exact scaling in x' gives nearly the same step (0.431 against 0.212)", v("low_n_x"), v("low_n_x_err"), "slope", "indicated", "lowcorr.json"),
              F("Slope of muons (NMC) in the range common with electrons, which give 0.073 +- 0.041; with the shifts between the NMC beam energies undone 0.011 +- 0.038", v("muon_n"), v("muon_err"), "slope", "holds up", "muons.json"),
              F("Points of 1974 (6 degrees, final energy below 5.2 GeV) where our corrected values differ from the published ones by 15% on average; cause not found", v("corner_points"), None, "count", "not reproducible", "corner.json")]), indent=1, ensure_ascii=False))
