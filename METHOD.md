# METHOD: T006, how much of "scaling" was measured

Written 2026-12-30, phase 1, and frozen. Later changes go to `DISCREPANCIES.md`, never here.

**What was known when this was written.** The sources in `code/sources.csv` had been searched and the passages on
radiative corrections read. So these were known: the published claim of scaling; Mestayer's figure III-7 (corrected over
uncorrected between about 0.2 and 1.35); the printed tables themselves, seen but not evaluated; Bodek's 1974 slopes (a few
per cent per GeV^2 at large x); NMC's F2. The thresholds are therefore not blind. No radiation code existed and no
cross-section had been radiated. Two checks were run (`code/phase1_checks.py`): the kinematic reach, and one row of NMC
to identify a column.

**Prior work.** No paper was found that radiates assumed non-scaling cross-sections and compares them with the uncorrected
SLAC data. Known and to be credited: Taylor (1969, SLAC-PUB-677) says that the corrections predicted before 1968 were very large
*because* the inelastic scattering was assumed to fall like the elastic one; Kendall (Nobel lecture) describes the unfolding as
free of a model if uncorrected data cover the whole region that feeds a point; Whitlow (1990) finds that his corrections depend
on the assumed structure functions by typically 0.2% or less, starting from models already fitted to the data; Badelek et al. (hep-ph/9403238) compare two correction schemes.

## 1. Quantities

- Q2 = 4 E E' sin^2(theta/2), nu = E - E', W^2 = M^2 + 2M nu - Q2, x = Q2/(2M nu), x' = Q2/(Q2 + W^2).
- F2 = nu W2, from the cross-section with R = sigma_L/sigma_T = 0.18 (value used at the time). Variations: 0 and 0.5, the printed range.
- **Scaling slope n** = -d ln F2 / d ln Q2 at fixed x. Scaling is n = 0; a falling structure function has n > 0.
- **Elastic comparison n_el**: the same derivative of the elastic W2 = (G_E^2 + tau G_M^2)/(1 + tau), form factors of SLAC-PUB-1528,
  Appendix I, averaged over the same points. n/n_el is quoted beside n.
- **n_eff** of an assumed cross-section: its n averaged over the data points used, equal weight per point.
  Classes: scaling |n_eff| <= 0.25; intermediate; **clearly non-scaling n_eff >= 1**.
- x is the main variable; every slope is repeated at fixed x'.
- Main region: W >= 2 GeV, Q2 >= 1 GeV^2. Slopes in x bins with edges 0.06, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85; a bin counts if its Q2 range is at least a factor 1.5.
  Main number: one common n for all bins with a free height per bin.

The slow logarithmic change known today corresponds to |n| of order 0.1 to 0.3, depending on x. It is not a finding here.

## 2. Two measures of the correction

- **c = |corrected/uncorrected - 1|**, the published measure.
- **T = share of the uncorrected cross-section that comes from other kinematics**: elastic tail plus inelastic events that radiated a photon above
  0.25 GeV before or after scattering. Variations 0.1 and 0.5 GeV.

T is the main measure. The total factor passes through 1 where events lost and events gained cancel, so a small c does not mean a small
correction. T needs a cross-section; it is computed with the best scaling and the best clearly non-scaling assumption and the larger value is used.

**Limits for the low-correction test:** T <= 0.05, 0.10, 0.20, 0.30, 0.50, all. Decisive: **T <= 0.20**. The same scan in c with 0.05, 0.10, 0.20, 0.30, 0.50, all.

## 3. Uncorrected data

Main set: SLAC-214, Table III-5, hydrogen, RAW DATA, 14 spectra (6 to 20.6 degrees, 6.5 to 19.5 GeV). Second set: SLAC-PUB-1528, Table XIV,
hydrogen, 4 degrees, 13 and 20 GeV. Numbers are transcribed from page images, twice and independently; every difference is settled on the image.
Points with W < 2 GeV are used only as input to radiation, never in a test.

**These are not the data of 1968.** For the first experiment only figures show uncorrected values. The main set was taken in 1974 with the same 20 GeV spectrometer
(6 to 20.6 degrees) and corrected by the procedure that Miller set up. The paper must say so.

Errors per point: printed statistical error; 1.5% independent; elastic tail 3% and radiated inelastic part 10% (Miller's values), each common to a spectrum;
a free height per spectrum with 3%; one free overall height; a trend with E' of 0 +- 0.0042 per GeV, common to all spectra, because Whitlow (page 81) found that size in this very experiment.
The printed systematic error is not added again; using it instead is a variation.

## 4. Radiation code and its gates

Formulas: SLAC-PUB-1528, Appendix I (exact one-photon elastic tail, straggling, multiple soft photons), and Tsai SLAC-PUB-848 / Miller SLAC-129, Appendix A.V, for the inelastic part
(angle peaking, equivalent radiators). Thicknesses: `data/source_tables.json`.

- **G1, elastic tail:** Raw minus Raw-Tails of Stein's Table XIV, 17 hydrogen points. Where the tail is at least 5% of raw, agreement within 5% of the tail (the paper's own error), plus rounding; elsewhere within 0.5% of raw.
- **G2, whole chain:** Mestayer's FINAL data, interpolated and radiated, must return RAW: root mean square difference at most 5%, no point beyond 10%, where final/raw > 0.5.
- **G3:** Miller's three extreme points: total factor 0.54, 0.70, 0.78 within 0.05; elastic tail 18%, 11%, 11% within 2 points.

If G1 or G2 fails, the tests below are not run until the cause is found; a gate missed and explained is reported as missed.
G2 uses corrected data and tests the code only. It is no evidence for scaling.

## 5. Forward test (the decisive one)

An assumed F2 is radiated, the elastic tail added, the sum compared with RAW. For each assumption the x dependence is refitted **to the uncorrected data**, so each gets its best chance.

- **Family A:** F2 = D(Q2) * f * (1 + Q2/0.71)^(-p), p = 0, 0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4, and p free. f = sum of a_i (1 - z)^i, i = 3..7, coefficients free; once with z = x, once with z = x'.
  p = 4 falls exactly like the square of the elastic dipole form factor: the assumption made before 1968.
- **Family B:** F2 = D(Q2) * h(W) * (1 + Q2/0.71)^(-m), m = 0 to 4 in steps of 0.5; h a free smooth function of W (5 coefficients). This is how the excitation of definite states would behave.
  It can imitate scaling when h grows with W; it is therefore classed by n_eff, not by m.
- **Free:** family A with p replaced by b0 + b1 z + b2 z^2.
- D(Q2) = 1 - W2_el(Q2) lets F2 vanish at Q2 = 0; variation Q2/(Q2 + 0.25). Below W = 2 GeV: the same function times 1 - exp[-(W - 1.073)/0.13], times a free factor 1 +- 0.3.

Measure: delta = (chi2 - chi2_best)/s2, chi2_best the lowest of all assumptions, s2 = max(1, chi2_best/degrees of freedom).
**Excluded: delta >= 25 (5 standard deviations). Allowed: delta < 9.** Between: disfavoured.

The test has power only if it can tell. Before looking at the data result, simulated uncorrected data (100 sets each, truth p = 0 and p = 1) must give the right class in at least 95.

## 6. Unfolding

- **Iterated** (Stein, Atwood, Mestayer): starts p = 0, 1, 2, 4, F2 constant, and the uncorrected data themselves; the refit uses the free form of section 5; stop when no point changes by more than 0.2%, at most 30 rounds. Rounds needed are reported.
- **One pass** (Miller, MIT): needs the cross-section below the lowest measured beam energy of each angle. That region (below 7 GeV at 6, 13.3 at 15, 6.5 at 18 degrees) is filled with p = 0 and p = 4 and with 0.5 and 2 times the extrapolation.
  At 10 and 20.6 degrees there is one spectrum each; these are corrected with the fit only.

## 7. Muons

NMC proton, Table 3, against the SLAC values of this work, x 0.07 to 0.5, bins with at least a factor 1.5 in Q2 in both. Same definition of n. Size of the muon correction: measured cross-section over the one-photon cross-section from the printed F2 and R.

## 8. What counts as what

**Supports the standard account (all four):**
- S1: every assumption with n_eff >= 1 is excluded (delta >= 25), and at least one with |n_eff| <= 0.25 is allowed with chi2/dof <= 2.
- S2: all starts of section 6 give the same n within 0.05 and within its error; the corrected values differ by at most 1% in the median and 5% at worst.
- S3: at T <= 0.20 n agrees with n of all points within 2 standard deviations of the difference, and its error is at most 0.25 (otherwise the test has no power).
- S4: n of muons and electrons in the overlap agree within 2 standard deviations.

**Supports the objection (any one):**
- O1: an assumption with n_eff >= 1 is allowed (delta < 9).
- O2: n changes with the start by more than its error.
- O3: at T <= 0.20 n is at least 0.5 and exceeds n of all points by more than 2 standard deviations: scaling would then appear only where the correction is large.

Neither set complete: **undecided**, and the paper names the missing numbers.

**Expected** (from the brief, stated so that it cannot be claimed later): scaling survives in the main range, and there is a corner of low E' where the correction dominates.
That corner is mapped whatever the verdict: all points with T > 0.5.

What is tested is that the cross-section falls slowly with momentum transfer. Whether the proton consists of point-like parts is not tested.
