# From counts to the structure function: what each step uses

Hydrogen, SLAC 20 GeV spectrometer. Main source: Mestayer's thesis SLAC-214 (data of 1974), because it prints the spectra before and after the correction.
The first experiment (SLAC-PUB-642, data of 1968) is given beside it where it differs. Pages are printed page numbers.

**Finding.** Up to the uncorrected cross-section the chain rests on counts, on calibrations made with the same apparatus, and on a simulation of the spectrometer adjusted to them. One small geometric correction
(at most 6%) uses a formula in x'. The result itself enters in one step only, the inelastic radiative correction: it needs the cross-section at lower beam energies and higher scattered
energies, and takes it from the data being corrected. The theses state that the iteration converged. In the passages read, none shows the
convergence or a start from a different assumption, except Whitlow (1990), who gives numbers for the convergence.

| Step | What it uses | Size | Stated error | Source |
|---|---|---|---|---|
| 1. Counts, beam charge | data | | charge 1.6% (1974) | SLAC-214 p. 81-83 |
| 2. Trigger efficiency | data: a second, independent trigger | 0.25%, always below 1% | 0.25% | SLAC-214 p. 72, 73 |
| 3. Track chambers, dead time | data | 4-6%; below 1% at 15 to 20.6 degrees, occasionally 5-7% at 6 and 10 degrees | 1.5%; 0.5% | SLAC-214 p. 70, 72 |
| 4. Pions taken for electrons | data | below 2% for 98% of runs; 5-20% at 6 and 10 degrees near E' = 7 GeV | 1% to 2.5% | SLAC-214 p. 72 |
| 5. Empty target | data: runs with an empty cell | 5% | 1.5% | SLAC-214 p. 72 |
| 6. Electrons from pairs | data: runs with reversed polarity. Assumes as many electrons as positrons from this source | below 1%; above 5% for W > 2.15 + 0.14 E (6 degrees: 2.5 + 0.14 E) | 1.5% | SLAC-214 p. 72, 73 |
| 7a. Accepted solid angle | **simulation** (Monte Carlo): electrons spread at random through a model of magnets and apertures, adjusted to slit runs and to the measured distributions; no inelastic cross-section | 2% (6 degrees) to 6% (20.6 degrees) | 1.5% (p. 72), 2% (p. 168) | SLAC-214 p. 61, 72, 162-168 |
| 7b. Angle and momentum scale | calibration: elastic peak positions, slit runs | varies with E' by 4% and 9% | 1% and 3% | SLAC-214 p. 59, 72 |
| 8. Asymmetric angle limits | **a formula**: 0.0002 / [sin^2(theta) (1 - x')^2] | 0-6%, largest at W = 2 GeV | 1% | SLAC-214 p. 72, 74 |
| 9. Removal of bad runs | judgment: outliers and tolerances, looked at run by run | not stated | | SLAC-214 p. 75 |
| = RAW DATA | | | 5.0% to about 6% per point | SLAC-214 p. 85-90 |
| 10. Elastic tail | **other data and theory**: measured elastic form factors with G_E = G_M/mu; one-photon formula; material in the beam | up to 61% of RAW (calculated here) | 3% of the tail (Miller) | SLAC-214 p. 76; SLAC-129 p. 49-53 |
| 11. Inelastic correction | **the result itself**, at other beam energies of the same angle, plus peaking and equivalent radiators | factor 0.46 to 1.37 (from the printed tables and the calculated tail) | 5% (1974); 10% of the tail (Miller) | SLAC-214 p. 76-79 |
| = FINAL DATA | | FINAL/RAW 0.18 to 1.36 | 7.5% total | SLAC-214 p. 81-83, 90-94 |
| 12. R = sigma_L/sigma_T | first extreme cases 0 and infinity (1969); then 0.18 +- 0.10 from the corrected data at several angles, used as a constant | | | SLAC-PUB-650; SLAC-PUB-815; SLAC-PUB-796 (PDF 9); SLAC-PUB-1528 (PDF 21) |
| 13. F2 = nu W2 | steps 11 and 12 | | | |

Steps 1 to 7 are counts and calibration, 7a with a simulation. Steps 10 and 11 are a calculation. R comes out of corrected cross-sections, so step 12 inherits step 11.

## The first experiment (SLAC-PUB-642)

- Efficiency for electrons 88% at 5 GeV, falling with E'; its error rises from 1.5% above 5 GeV to 4% at 3 GeV. Pair electrons up to 15%, empty target typically 7%. Target density corrected with elastic scattering in a second spectrometer.
- Elastic tail at most 26% (E' = 3.8 GeV, 16 GeV, 6 degrees). For E89b we calculate 27% at the same place.
- Two groups, SLAC and MIT, analysed separately and used different radiative procedures. They differed from their mean typically by less than 1%, nowhere by more than half a standard deviation.
- Errors stated: interpolation below 1%, extrapolation below 3%, theory about 5% or less. The efficiency error and the theory error both grow towards low E'.

## Where did the inelastic correction start?

| Who | Start | Stop |
|---|---|---|
| SLAC-PUB-642 (1969), Miller (1971) | no start: an unfolding that uses cross-sections already corrected (Miller, p. 49-53). Below the lowest beam energy of each angle the cross-section is extrapolated. "The computation involved no specific model" | one pass |
| Stein (1975) | cross-sections corrected by the older method, written as an expression with 30 parameters | "iterated to obtain the final answers"; no number |
| Atwood (SLAC-185) | a model fitted to the data | flow chart with a "check for convergence"; "after a few iterations" |
| Mestayer (SLAC-214) | the data after subtraction of the elastic tail | "until the ratio converges"; "usually, 5 or 6 iterations were sufficient" |
| Whitlow (SLAC-357, 1990) | models already fitted to the data | typically 0.2% for x > 0.1 and Q2 > 1; everywhere better than 1% |

**None of the starts was a cross-section that falls like the elastic one.** That is stated from the passages read, not from every page of the theses. Whether it matters is the question of phase 3.

**The approximation was tested on a cross-section like the one found.** Miller chose his version of the peaking approximation "by a direct comparison with an exact calculation ..., assuming a model which
approximated the experimentally determined inelastic form factors" (SLAC-PUB-815). His thesis (p. 121-124) adds that one must know the inelastic form factors beforehand and that the choice works for "reasonable"
behaviour. We confirm both sides (`results/check_peaking.json`). For a cross-section that scales it is good to 3% on average (worst 6%). For one that falls like the square of the elastic
form factor it is 28% too low on average and at worst gives 14% of the true value. This says nothing yet about which cross-section is right. It says that the usual formula cannot be used to test the other one.

## Our own statement on 1974 data

In 44 of the 146 points with W >= 2 GeV, E' is at least as high as the lowest beam energy of that angle. By the argument of SLAC-PUB-642 only these need no extrapolation in a one-pass solution.
E89b used the iteration instead, and could draw on earlier data; how far it did is not stated on the pages read.
