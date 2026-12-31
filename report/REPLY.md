# Reply to the review of 30 December 2026 (T006-r1)

No conclusion has changed: the uncorrected spectra still exclude every clearly falling structure function we tested, and the formal verdict stays "undecided". One result changed slightly, through a mistake of ours that the check of finding 5 brought to light: the muon slope is 0.003 +- 0.038 instead of -0.004 +- 0.038, and it lies 1.3 instead of 1.4 standard deviations from the electrons.
The reviewer is right on all five necessary corrections. The opening, the statement about the first paper's extrapolation and the entry on dead time were wrong and are corrected. The allowed range of the slope was repeated with 13 other families of functions and holds for those built on x'.

Section, table and equation numbers refer to the revised paper (17 pages).

## 1. Observable and scope: right, corrected

**Checked** (`code/review1.py`). The two points at 19.5 GeV are in our table with 66,900 and 223 pb/(GeV sr), x = 0.512 and 0.516, Q2 = 3.41 and 13.60. The cross-section falls by a factor of 300, the uncorrected F2 changes by 1.014 (0.94 for R = 0, 1.12 for R = 0.5). The squared elastic form factors fall by 150. The quoted 3.35 was always the slope of these form factors at the Q2 of our points; the draft called it the slope of elastic scattering.

**Changed.**
- Opening, abstract, Section 1: the rate falls steeply; what hardly changes is the rate divided by that of a point charge.
- Section 3: conversion from cross-section to F2 with R (Eq. 1), the pair of points as an example, and the elastic yardstick defined as the slope of the squared form factors, with the remark that elastic scattering has no slope at fixed x below 1.
- "Every law that falls clearly" is now "every law we tried" or "every function we tested", in the opening, abstract, Sections 6 and 10 and conclusion 2.
- Exact scaling was already reported as excluded in x. The opening now says that laws with a slow fall agree, not that laws with hardly any fall agree.

## 2. Family and mean slope not defined: right, corrected, and tested again

**Checked.** The reviewer's formula for a function of x' alone is correct and is now Eq. 3. All definitions existed in the code but not in the paper.

**New computation** (`code/families.py profile`, `results/families.json`). The search for the allowed mean slope was repeated with 13 other families: linear and cubic power, four and six coefficients, two other forms of D, other scales, x instead of x'.

| | limits of the allowed mean slope | cost of slope 0.5 | cost of slope 1 |
|---|---|---|---|
| 11 families built on x' (with the main one) | 0.13-0.14 to 0.28-0.32 | at least 90 | at least 799 |
| 3 families built on x (chi2 146 to 155 instead of 139) | 0.07-0.10 to 0.21-0.27 | at least 129 | at least 860 |

So the range does belong to a family, as the reviewer says. The exclusion of 0.5 and above does not depend on it. With D constant above 1 GeV2, exact scaling costs 200 in x and 12 in x' (194 and 9.3 with D).

**Changed.**
- New Appendix B: all functions, D, the threshold factor, F2 below W = 2 GeV, where coefficients must be positive and where not, the averaging, the regression in bins, and what makes up 141 - 9 = 132.
- Section 3 separates the mean slope of a function from the common slope of measured values. Section 10 explains why chi2 481/128 for one common slope does not contradict 138.8/132.
- Section 6: a paragraph on the families and one on exact scaling. The function behind the step 0.431 is named in Section 8 (p = 0 in x', without D).
- Abstract and conclusion 2 tie 0.14 to 0.32 to functions that vary smoothly with x'.

## 3. Statistical calibration: right, corrected, and partly tested

**Checked** (`code/families.py best`, `one`). 100 simulated sets each with a true mean slope of 0.23 and 0.98: Delta of the true slope is below 3.7 in 95 of 100 sets and never reaches 9 (largest 8.5). Inside one family Delta behaves as expected for one free number. Nothing comparable was done for 25 or for different families.

**Changed.**
- Section 3: 9 and 25 are limits for decisions; "corresponding to five standard deviations" is gone. The simulation is described with what it does not show. The scale is given exactly: Delta = (chi2 - 138.76)/(138.76/132). This gives 2506.8 for the least bad falling function.
- Appendix B: the objective, the 44 quantities with known errors, which of them are common to a spectrum.
- Section 8: the difference is 0.23 +- 0.03 from one covariance matrix; the correlation is 0.47 (the reviewer estimated 0.45). With errors enlarged for the poor common fit, 7.7 becomes 4.0; the condition fails either way.
- Section 9: how the rules use the word "starts", and that counting the fillings would turn the verdict in favour of the objection. Table 1 had it; the text now says it too.

## 4. The first paper, dead time, acceptance: right, corrected

**Checked** in SLAC-PUB-642, p. 5, and on the page images of SLAC-214, pp. 70 and 72, and in its text on pp. 61 and 162-168. All three points are as the reviewer says. Our own `CHAIN.md` already contained the 3%.

**Changed.**
- Section 7: the phrase "unstated size" is gone. The authors' estimate (below 3%), and their statement that points with E' above 7 GeV used no extrapolation, are given. Our fillings are called a stress test with extreme assumptions, not an estimate of their error.
- Table 3: dead time by angle (at times 5 to 7% at 6 and 10 degrees), the solid angle as a simulation adjusted to calibration runs, and a new column that separates the error from the size of each correction. Section 2 names the simulation.

## 5. Muons and shared inputs: right, corrected; the agreement stands

**Checked** in arXiv:hep-ph/9610231v2, Sections 3.2 to 4, Tables 2 and 3. While doing so we found our own mistake: we had treated the errors of the two energies as common to all beam energies; the caption of Table 3 says they are independent. Corrected in `muons.py` and `normal.py`.

**New computation** (`code/nmc_shifts.py`). Only the data at 90 GeV (20 points) and 120 GeV (12 points) enter, with shifts of -2.7% and +1.1%.

| muon values | slope | distance to the electrons |
|---|---|---|
| as printed | 0.003 +- 0.038 | 1.3 |
| shifts undone | 0.011 +- 0.038 | 1.1 |
| shifts undone, height of each energy free | -0.010 +- 0.038 | 1.5 |
| R = 0.18 as for our electrons | 0.002 +- 0.038 | 1.3 |

**Changed.** Section 8 names the version, the bins and cuts, the net change c, the error treatment, the shifts, the use of SLAC data in them, and the origin of R. The comparison is called not fully independent of SLAC. Table 1, Figures 2 and 5, and `paper.json` follow.

## 6. Counts and selection (residual): right, corrected

Appendix B ("Which points are used where") reconciles 156, 146, 141, 140, 139, 138, 115, 58 and 49. The 0.59 comes from equal weights; with the weights of Table 4 it is 0.56, and Section 5 gives both. Table 2 is marked as 20 of 50 settings with a pointer to the file; Section 10 names the five settings not counted among the 45.

## 7. Evidence levels and captions (minor): right, corrected

Section 2 separates counts, calibrated cross-sections and inferred quantities and defines "uncorrected". T is called calculated (Section 4, Figure 1). Captions say what the bars are, that the squares of Figure 2 exist for the left panel only, and that Figure 4 shows four of six starts. The heading of Section 5 says "uncorrected values" instead of "counts".

## 8. Disclosure and references (minor): partly followed

The availability section says what was produced with the model, and prints the beginning of the checksum of `code/CHECKSUMS.txt`, which fixes programs, data, results and working documents. A commit number of the public repository does not exist before publication. DOIs were added for the theses of Mestayer and Whitlow; for the other reports we found none. The version read is named for each work.
The closing note is unchanged: its wording is fixed for all papers of this series. The line under the title follows the same rule.

## Not changed

`METHOD.md`, the rules, their outcomes and the verdict.

DISAGREEMENT: none
