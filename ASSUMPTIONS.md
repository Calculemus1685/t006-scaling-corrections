# ASSUMPTIONS: T006

Form: question / assumption / reason / consequence if wrong.

Phase 1:

- **A1. Do the uncorrected data suffice for the forward test?** / Yes: 14 hydrogen spectra in SLAC-214 (Table III-5, RAW DATA) and two at 4 degrees in SLAC-PUB-1528 (Table XIV). / Printed as numbers, with errors and target thicknesses; at fixed x Q2 varies by a factor of up to about 5 and more. / If "raw" meant something else, gate G2 would fail.
- **A2. "Raw"** means before the elastic tail is subtracted. / SLAC-214, page 84: "Data is presented both before and after radiative corrections", and the raw spectra contain the elastic peak. The thesis calls data after subtraction of the tail "rare". / The tail would be counted twice; G2 would show it.
- **A3. Data of 1974 stand in for those of 1968.** / The first experiment published uncorrected values only as figures. / Spectrometer and correction procedure are the same line of work, but the statement about 1968 is by analogy. The paper says so.
- **A4. Figures are not digitised in the main analysis.** / Tables are better and sufficient. / Phase 4 may digitise SLAC-PUB-642 Fig. 1 (10 GeV, 6 degrees) as a check on the first data.
- **A5. Main measure of the correction is the share T of events from other kinematics**, not the total factor. / The factor passes through 1 by cancellation. The brief speaks of "the correction"; both scans are reported. / The low-correction set would contain points with large opposite corrections.
- **A6. Photon energy limit 0.25 GeV in T.** / About the spacing of the measured points in W. / Varied 0.1 and 0.5.
- **A7. "Clearly non-scaling" is n_eff >= 1**, a quarter of the asymptotic fall of the squared elastic form factor. / A round number between the known slow change and the elastic fall. / The boundary is reported as a function of n.
- **A8. Each assumption gets a free x (or W) dependence, fitted to the uncorrected data.** / Otherwise an assumption could fail for its shape in x alone. / None known.
- **A9. R = 0.18**, varied 0 to 0.5. / Used at the time. / Slopes at large angle move; reported.
- **A10. Trend with E' of 0 +- 0.0042 per GeV** as common error. / Whitlow (SLAC-357, page 81) found it in this experiment and traces it to an acceptance correction. / Too small an error on n.
- **A11. Muon check with NMC only.** / Openly readable tables with the uncorrected cross-section. BCDMS and EMC tables were not obtained. / One experiment instead of three.
- **A12. Text recognition** of the three MIT theses is good for prose and useless for tables. / Tried. / Numbers are read from page images only.

Phase 2:

- **A13. Which form of the inelastic correction is primary?** / Miller's (SLAC-129, Appendix A.V), with the full angular integral added; Stein's form is the variation. / METHOD names Miller; his form passes more of the gates; the full integral is needed for falling cross-sections (D16). / Calculated RAW in Stein's form against Miller's: 1% lower (median) where final/raw is above 1, 0.7% higher between 0.8 and 1, 5% higher (at most 13%) between 0.5 and 0.8, 7% higher (at most 10%) below 0.5.
- **A14. P multiplies G_E^2.** / Miller's figure and gate G1 (D11). / Elastic tail wrong by several per cent.
- **A15. Equivalent radiator at the Q2 of the measured point.** / Miller, SLAC-PUB-1528. / Small: half that Q2 changes the radiated inelastic cross-section by -0.6 to +1.1% (25 points).
- **A16. Gate G2 is judged at W >= 2 GeV.** / METHOD uses no point below. / Below 2 GeV (286 points with small statistical error) the r.m.s. is 1.6%, so nothing is hidden.
- **A17. No radiation by the proton in the inelastic part.** / The papers include it only in the elastic tail, where the target stays a proton. / Miller quotes about 15% on the elastic tail at the highest momentum transfer; for the inelastic part unknown.
- **A18. Low beam energies without data:** smooth function with D(Q2) = 1 - W2_el and the threshold factor of METHOD section 5, scaled by the nearest spectrum. / Same form as in the later test. / Tested in phase 3 by the variations of METHOD section 6.
- **A19. Second reading of the tables by a program**, trained on the first reading of the other pages, never on the page it reads. / Independent of my reading of that page. 24,990 digits, 99.81% equal, 48 differences, all settled on the image for the first reading. / A misreading made in the same way on all pages would survive; the 5% check of the systematic error covers most of it.
- **A20. T in the map is provisional:** computed with the published corrected data as true cross-section. / METHOD wants the larger of two assumptions, which exist only after phase 3. / Numbers of points per limit will change; do not quote them as final.
- **A21. Radiation lengths of E89b as printed** (0.0126 before, 0.0170 to 0.0269 after). / Page 25. / Varied in phase 4.

Phase 3:

- **A22. Forward test on the main region** (W >= 2, Q2 >= 1 GeV^2; 141 points of SLAC-214). / METHOD section 1 defines it. / All 156 points, and 178 with the 4-degree data, are variations with the same outcome.
- **A23. "Radiated inelastic part", to which the 10% error belongs,** = events with a photon above 0.25 GeV. / Same limit as in T. / Not varied yet (phase 4).
- **A24. Free overall height without any limit,** also where it turns negative. / METHOD says free. It gives the falling assumptions every chance. / With a limit of 3% the verdicts are the same.
- **A25. Family B: h(W) = threshold factor times a polynomial of degree 4 in ln(W/2).** / METHOD fixes only "5 coefficients". / Another form would change chi2, which is several thousand above the best.
- **A26. Values are moved to the mean x of their bin** with the best fit, at fixed Q2, before the slope is taken. / F2 changes strongly with x inside a bin of width 0.1. / The slope would mix with the x dependence.
- **A27. Starts "p" of the unfolding** = family A fitted to (uncorrected minus elastic tail) as if that were the true cross-section. / Nothing corrected enters. / None: the start is forgotten.
- **A28. Region filled in the one-pass unfolding:** beam energies below the lowest measured one, tied to the data there (METHOD). Where a spectrum of lower energy does not reach the W needed, the value of the next higher spectrum is used. / Variation "wide" fills that region too. / Reported side by side.
- **A29. Falling assumption used for T** must be positive: coefficients >= 0, height 1, g = 1; best is p = 1.5, z = x', n_eff 1.48. / The fit of the forward test turns negative and gives T up to 1.49, which has no meaning. / With that fit n at T <= 0.20 is 0.417 instead of 0.490; same verdict on S3 and O3.
- **A30. Muons: Q2 range cut to that of the electrons in each x bin;** the five printed systematic errors each common to all points, 2% height per beam energy. / METHOD says "overlap". / Slope at all Q2 is given too.
- **A31. "Start" in S2 and O2 means the starts of the iteration,** not the fillings of the one-pass method. / METHOD section 6 uses the word only there. / With the other reading S2 fails and O2 is met. Both readings are to be in the paper.

Phase 4:

- **A32. Data of 1968 may be compared through a figure** (A4 allowed it). Three points of SLAC-PUB-642, Fig. 1(a), above W = 2.3, where they stand alone. / Reading error 0.004 against error bars of 0.016. Table I was read once; its kinematics agree in all 56 rows. / None of the tests of METHOD uses them.
- **A33. Thickness of the 1968 target** from Poucher's thesis, Table 2.2 (6 degrees): 0.0054 before, 0.0126 after, half of the liquid on each side. / SLAC-PUB-642 does not print it. / The printed elastic tail at W = 3.5 is met to 4%.
- **A34. "Known errors" and "loosened" variations are kept apart.** Five of the 50 give up knowledge of the errors (heights 10% or free, tails free, everything free, printed errors as independent) and are quoted by name, not in the ranges. / Otherwise the range would mix two questions. / Stated wherever a range is given.
- **A35. Sizes of the variations** (material +-10 and +25%, elastic tail +-10%, radiated part +-20 and +-50%, F2 below Q2 = 0.5 times 0.5 and 2) are chosen by hand, wider than the printed errors. / No source gives a range. / They show sensitivity, not probability.
- **A36. Corrected data of 1968:** printed systematic error 5% above E' = 5 GeV, rising to 10% at 3 GeV, taken as common to all points; 3% per spectrum added. / The paper gives only the size. / Error of the 1968 slope.


Phase 5:

- **A37. Curves in the figure of two spectra** are fitted with every spectrum at its printed height, both tails as calculated and no trend. / With the free heights of the test, a falling function hides its misfit in shifts of up to 48% of single spectra, and the reader would not see it. / The chi-squared values of the text come from the test with free heights, not from these curves. The elastic-like curve has coefficients >= 0, because without that its F2 turns negative.
- **A38. Size of the muon correction in the scan** is c = |one-photon over measured - 1|; T is not known for muons. / NMC prints no share. / The two panels of the scan are not on one scale; the caption says so.
- **A39. No reviewer in the footnote.** / The paper has not been reviewed. The environment of the pipeline sets AGENT_REVIEWER for every task, so `make_draft.py` does not read it. / After a review the name must be entered in `make_draft.py` by hand.


After the first review:

- **A40. Families in the search of D40** were chosen by hand: linear and cubic power, 4 and 6 terms, two other D, two other scales, x as variable. / They change one ingredient each, some two. / Another kind of function could have other limits; the paper ties the range to its family.
- **A41. Truth of the simulated sets:** best function and best function of slope 1, both with the overall height held within 3%. / With a free height the function of slope 1 turns negative and cannot be simulated. / The sets say nothing about truths outside the family.
- **A42. Undoing the NMC shifts:** measured values divided by 1 + shift. Only 90 and 120 GeV occur in the common range. / Section 3.3 of the source says that the shifts "have been applied". / With the opposite sign the slope is -0.004.
- **A39 is superseded:** the paper was reviewed on 30 December 2026; the name stands in `make_draft.py`.
