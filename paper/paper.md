---
title: Did the radiative correction create scaling? A test with uncorrected electron scattering spectra from SLAC
field: particles
further_fields: [methodology]
abstract: >
  The proton structure function \(F_2\) is, up to known factors, the ratio of the
  measured electron scattering cross-section to that of a point charge. At SLAC it was
  found to change little with momentum transfer \(Q^2\) at a fixed ratio \(x\) of
  \(Q^2\) to energy loss. Between the counts and this result stands a radiative
  correction that needs the unknown cross-section as input. We test whether the
  correction produced the result. Fourteen hydrogen spectra of 1974, printed before
  this correction, give 141 points with \(Q^2\ge1\) GeV\(^2\). Up to 80% of the counts
  at a point may come from electrons scattered under other conditions. We radiate
  assumed structure functions and compare them with the uncorrected data. With
  \(n=-\mathrm{d}\ln F_2/\mathrm{d}\ln Q^2\) at fixed \(x\) (the squared elastic form
  factors fall with 3.35), the best assumption has a mean \(n\) of 0.229 and
  \(\chi^2=138.8\) for 132 degrees of freedom; the least bad of those fixed in advance
  with \(n\ge1\) has \(\chi^2=2774\). In our main family of functions, whose power
  varies smoothly with \(x'=Q^2/(Q^2+W^2)\), with \(W\) the mass of the final state, a
  mean \(n\) from about 0.14 to 0.32 is allowed; with the errors as known, none of 14
  families allows 0.5. A structure function falling like the elastic form factors would
  show \(n\) of 1.19 to 2.53 in the uncorrected values; they show \(-0.05\) to 0.29.
  The iterated correction forgets its start to 0.1%. Muons, which radiate little, give
  the same slope within errors. A condition fixed in advance failed: where the
  correction is small, \(n\) is \(0.490\pm0.034\) against \(0.256\pm0.016\) overall. A
  function that scales exactly in \(x'\) gives nearly the same step. The formal verdict
  of our rules is “undecided”; the exclusion of the clearly falling functions we tested
  holds in all 45 variations within or near known errors.
keywords: [deep inelastic scattering, scaling, radiative corrections, structure function, SLAC, electron-proton scattering, elastic radiative tail, unfolding, muon scattering, reanalysis]
licence: CC BY 4.0
language: en
provenance:
  model: Claude Opus 5.6
  tool: Claude Code
  operator: Alexander Unzicker
  method: >
    Assumed structure functions, scaling and falling, are radiated with the published
    formulas and compared with uncorrected cross-sections, so that no corrected value
    enters. Separately the historical correction is run from six starting assumptions,
    the slope is measured where the correction is small, and compared with muons.
    Quantities, limits and conditions for a verdict were written down (METHOD.md) before
    any cross-section was computed, but with knowledge of the published results. Tests
    added later are marked. Automated review by OpenAI GPT-6.3 Astra (Codex) of earlier
    versions, verdict: reject. The paper was amended afterwards; this version has not
    been reviewed again.
  human_review: false
reproducibility:
  data:
    - url: https://www.osti.gov/servlets/purl/6852995
      what: "SLAC-214, Mestayer 1978: 14 hydrogen spectra of 1974 before and after the correction (transcribed)"
    - url: https://inspirehep.net/files/3b475998b3e06e92047bc4d758c8f0be
      what: "SLAC-PUB-1528, Stein et al. 1975: 4 degrees, before and after the correction (transcribed)"
    - url: https://www.slac.stanford.edu/pubs/slacpubs/0500/slac-pub-0642.pdf
      what: "SLAC-PUB-642, Bloom et al. 1969: corrected values of 1968; three uncorrected points read from Fig. 1"
    - url: https://arxiv.org/abs/hep-ph/9610231
      what: "NMC 1996: muon cross-sections and F2 of the proton"
  code:
    - url: https://github.com/Calculemus1685/t006-scaling-corrections
      what: the analysis code that produced every number and figure here
  environment: Python 3.12, numpy, scipy, matplotlib, Pillow; curl, pdftotext, pdftoppm, latexmk; 12 cores, a few minutes in total
  recompute: >
    The commands of README.md from top to bottom; everything except the second reading of
    the tables runs from the published data/ without the sources. code/check_numbers.py
    compares every computed number of the paper with results/; code/make_figures.py and
    code/make_draft.py rebuild the paper.
ethics: true
---

# In plain words

Around 1970, electrons were shot at protons in Stanford. The harder the blow, the fewer electrons bounced off; that would be so even for a single charged point. The surprise was what remained after dividing by the known rate for a point. This remainder, the response of the proton, hardly changed when the blow became more violent. The behaviour, called scaling, became the main evidence for small constituents inside the proton. But the published rates are not the measured ones.
Electrons lose energy by emitting light, and the counts were corrected for this. The correction is large, and calculating it requires the very result one is looking for. We asked whether scaling came out of the data or was put in by the correction. It came out of the data. We took spectra printed before this correction, assumed many different
laws for the response of the proton, calculated what each would have looked like in the detector, and compared. Every law we tried in which the response falls clearly with the violence of the collision disagrees badly with the uncorrected spectra; laws in which it falls slowly agree. The spectra are from 1974, because those of 1968 were printed only as pictures; three points read from such a picture agree. One of our four conditions,
fixed in advance, was not met. We explain why, but by our own rules the formal verdict is therefore “undecided”. We do not test whether the proton contains point-like parts.

The proton structure function \(F_2\) is, up to known factors, the ratio of the measured electron scattering cross-section to that of a point charge. At SLAC it was found to change little with momentum transfer \(Q^2\) at a fixed ratio \(x\) of \(Q^2\) to energy loss. Between the counts and this result stands a radiative correction that needs the unknown cross-section as input. We test whether the correction produced the result. Fourteen hydrogen spectra of 1974, printed before this correction, give 141 points with \(Q^2\ge1\) GeV\(^2\).
Up to 80% of the counts at a point may come from electrons scattered under other conditions. We radiate assumed structure functions and compare them with the uncorrected data. With \(n=-\mathrm{d}\ln F_2/\mathrm{d}\ln Q^2\) at fixed \(x\) (the squared elastic form factors fall with 3.35), the best assumption has a mean \(n\) of 0.229 and \(\chi^2=138.8\) for 132 degrees of freedom; the least bad of those fixed in advance with \(n\ge1\) has \(\chi^2=2774\).
In our main family of functions, whose power varies smoothly with \(x'=Q^2/(Q^2+W^2)\), with \(W\) the mass of the final state, a mean \(n\) from about 0.14 to 0.32 is allowed; with the errors as known, none of 14 families allows 0.5. A structure function falling like the elastic form factors would show \(n\) of 1.19 to 2.53 in the uncorrected values; they show \(-0.05\) to 0.29. The iterated correction forgets its start to 0.1%. Muons, which radiate little, give the same slope within errors.
A condition fixed in advance failed: where the correction is small, \(n\) is \(0.490\pm0.034\) against \(0.256\pm0.016\) overall. A function that scales exactly in \(x'\) gives nearly the same step. The formal verdict of our rules is “undecided”; the exclusion of the clearly falling functions we tested holds in all 45 variations within or near known errors.

# 1. The question

From 1967 on, electrons of up to 20 GeV were scattered from protons at the Stanford Linear Accelerator Center (SLAC). If the proton breaks up, two numbers describe the collision: the momentum transfer \(Q^2\), a measure of how hard the blow is, and the energy \(\nu\) lost by the electron. The measured rate falls steeply with \(Q^2\), as it would for a point charge. Divided by the known rate for a point charge, and by kinematic factors (Eq. 3), it gives the structure function \(F_2\). This turned out to depend almost only on the
ratio \(x=Q^2/(2M\nu)\), with \(M\) the proton mass, and hardly on \(Q^2\) itself [1, 2]. This is *scaling*. For elastic scattering, in which the proton stays whole, the same division leaves the squared form factors, and these do fall steeply with \(Q^2\). The slow fall of \(F_2\) became the experimental basis for point-like constituents [3, 4].

The published rates are not the counted ones. An electron can radiate a photon before, during or after the collision. It then arrives with less energy and is counted in the wrong place. Removing these events is the *radiative correction*. To calculate how many electrons were displaced, one must know the rates at the places they came from, and these are what the experiment is trying to measure. This raises a fair question:
could the slow fall of \(F_2\) be a product of the correction?

#### What was known.

The worry is as old as the experiment. Before the first run the inelastic cross-section was assumed to fall like the elastic one, and the correction was then expected to be so large that, in Bjorken's words, it “threatened to swamp any signal” [5]. He reproduces a figure from the original proposal that shows such a calculation for 20 GeV and 15 degrees: an assumed cross-section with and without radiation. So the idea of calculating forward is that of the planners.
Taylor explained in 1969 that the corrections were smaller than feared because the cross-section had turned out larger than assumed [6]. Riordan reports disagreement in the collaboration about the high rates until the corrections were completed in spring 1968 [3]. Kendall describes how a correction can do without a model if uncorrected data cover the whole region that feeds a point [4].
Whitlow reanalysed the SLAC data in 1990 with better formulas; starting from functions already fitted to the data, he found that the choice matters by typically 0.2% [7]. Badelek et al. compared two correction schemes [8]; Krasny reviewed the methods [9].

#### What this paper adds.

We found no publication that radiates assumed falling structure functions and compares them with the tabulated *uncorrected* data. We also found no test of the iterated correction that starts from a cross-section falling like the elastic one. We did both. The search, made twice and last on 30 December 2026, covered titles, abstracts, web results and the works listed by INSPIRE as citing our main source; it did not cover the full text of everything. We found no erratum to the sources we use.

# 2. From counts to the structure function

Table 3 in the appendix follows the analysis step by step. The result is this: up to the uncorrected cross-section, everything rests on counts, on calibrations with the same apparatus, and on a simulation of the spectrometer. The simulation sends electrons spread at random through a model of the magnets and apertures, which was adjusted to the calibrations; it gives the accepted solid angle, changes the result by 2 to 6%, and does not use the inelastic cross-section. One geometric correction of at most 6% uses a formula in a scaling variable; removing or doubling it changes nothing of substance (Section 10). Then come two calculated steps.

First the *elastic tail* is subtracted: electrons that scattered elastically and radiated. It follows from the separately measured elastic cross-section and does not use the inelastic result. Second comes the *inelastic correction*. It needs the inelastic cross-section at lower beam energies and higher final energies, and takes it from the data being corrected. *Only here does the result enter its own calculation.*

The numbers in this paper are therefore of three kinds. *Counts* are read off the instrument. The *uncorrected cross-section* is calibrated: it contains the corrections in the upper part of Table 3, but none for radiation. This is what “uncorrected” means throughout. Turning it into a structure function adds the ratio \(R\) defined below. *Corrected values, fitted slopes and shares of displaced electrons* are inferred; they depend on the theory of radiation and on an assumed or fitted cross-section.

Two procedures were used. In the first experiment the measured spectra were unfolded in one pass; values below the lowest beam energy were extrapolated [1, 13]. Later a smooth function was fitted, used for the correction, refitted to the corrected values, and so on until nothing changed [12, 15, 10]. In the passages we read, every such iteration began with data or fits that already scaled. None began with a falling cross-section.

# 3. Data and method

#### The data.

Uncorrected cross-sections as numbers exist in two places. Mestayer's thesis [10] prints 14 hydrogen spectra at 6 to 20.6 degrees and 6.5 to 19.5 GeV before and after the correction, with the thickness of all material in the beam. Stein et al. [12] print two spectra at 4 degrees. *These are not the data of 1968.* They were taken in 1974 and 1971 with the same 20 GeV spectrometer,
and corrected by procedures that grew out of the first one. For 1968 the uncorrected values survive, as far as we found, only in figures. The journal article on the 1974 experiment [11] refers to the thesis for the tables. We typed the tables from page images and had a program read them a second time; 99.8% of 24,990 digits agreed, and the 48 differences were settled on the image.

We use only points where the final state has a mass \(W\) of at least 2 GeV, above the main resonances: 156 points, of which 141 have \(Q^2\ge1\) GeV\(^2\). These 141 are the main set.

#### From cross-section to \(F_2\).

For beam energy \(E\), scattered energy \(E'=E-\nu\) and angle \(\theta\), the cross-section \(\sigma=\mathrm{d}^2\sigma/\mathrm{d}\Omega \mathrm{d}E'\) gives

\[ F_2=\frac{\nu\,\sigma}{\sigma_{\mathrm M}}\left[1+\frac{2\tan^2(\theta/2)\,(1+\nu^2/Q^2)}{1+R}\right]^{-1},\qquad
 \sigma_{\mathrm M}=\frac{\alpha^2\cos^2(\theta/2)}{4E^2\sin^4(\theta/2)}, \]

where \(\sigma_{\mathrm M}\) is the cross-section of a point charge and \(\alpha\) the fine-structure constant. \(R\) is the ratio of the absorption of longitudinal and transverse photons. We use 0.18, the value of the time, and vary it from 0 to 0.5. \(F_2\) taken from an uncorrected cross-section in this way is called uncorrected as well.

An example shows what scaling is about. At 19.5 GeV the table of uncorrected values has 66,900 pb/(GeV sr) at 6 degrees, \(W=2.03\) GeV, and 223 at 20.6 degrees, \(W=3.69\) GeV. Both points have \(x\) close to 0.51, but \(Q^2\) is 3.4 and 13.6 GeV\(^2\). The cross-section falls by a factor of 300. The uncorrected \(F_2\) changes by a factor of 1.01, with an error of 0.03 without the common errors, while the squared elastic form factors fall by a factor of 150.\(^\dagger\)

#### The slope.

Scaling is turned into a number,

\[ n=-\frac{\partial\ln F_2}{\partial\ln Q^2}\quad\text{at fixed } x . \]

Exact scaling in \(x\) is \(n=0\). Elastic scattering exists at \(x=1\) only, so it has no slope at fixed \(x\) in our range. As a yardstick we take the same logarithmic derivative of the squared elastic form factors, \(W_2^{\mathrm{el}}=(G_E^2+\tau G_M^2)/(1+\tau)\) with \(\tau=Q^2/4M^2\), at the \(Q^2\) of our points; its average is 3.35. A structure function *falls like the elastic one* if it has about this slope.
What that means: for \(x\) between 0.5 and 0.6 our data span \(Q^2\) from 3.4 to 15.0 GeV\(^2\). Over this range the corrected \(F_2\) falls by a factor of 1.36, and \(W_2^{\mathrm{el}}\) by a factor of 216.

The letter \(n\) appears in two ways. The *mean slope* of an assumed function is Eq. (3) at the \(x\) and \(Q^2\) of each of the 141 points, averaged with equal weights. The *common slope* of measured values is a fit: one \(n\) for all bins of \(x\), with a free height for each bin. We call a function *clearly falling* if its mean slope is at least 1. A slow change with \(n\) of order 0.1, positive at large \(x\), is known today and is no finding here.

All common slopes are also given at fixed \(x'=Q^2/(Q^2+W^2)\), a second variable used at SLAC, which approaches \(x\) at large \(Q^2\). The two differ in an important way. A function \(f(x')\) that scales exactly in \(x'\) has at fixed \(x\) the slope

\[ n=-\frac{\mathrm{d}\ln f}{\mathrm{d}\ln x'}\;\frac{M^2x}{Q^2+M^2x}, \]

which is positive where \(f\) falls with \(x'\). The second factor grows with \(x\) at given \(Q^2\).

#### The forward test.

We do not correct the data. We assume a structure function, calculate the radiation it would produce in the actual target, add the elastic tail, and compare the sum with the uncorrected measurements. The assumed functions are \(F_2 = D f(z) (1+Q^2/0.71)^{-p}\) with \(Q^2\) in GeV\(^2\), \(z=x\) or \(x'\), and nine values of \(p\) from 0 (scaling) to 4 (falls like the square of the elastic dipole form factor, the assumption made before 1968). \(D\) makes \(F_2\) vanish at \(Q^2=0\); in the main set it lies between 0.93 and 1.
A second family depends on \(W\) instead of \(z\). In a third, \(p\) varies with \(z\) as a quadratic function. The function \(f\) has five free coefficients that are fitted *to the uncorrected data*, separately for every assumption, so that each gets its best chance. The coefficients may be negative. That is unphysical but favours the falling functions. Appendix B gives all formulas and the quantity that is minimised.

#### Errors.

Every point has its printed statistical error and 1.5% in addition. The height of each spectrum may shift within 3%, the elastic tail within 3%, the radiated inelastic part within 10%; a trend with the scattered energy, found in this experiment by Whitlow [7], is allowed with its size. The overall height is free. We quote \(\Delta=(\chi^2-\chi^2_{\mathrm{best}})/(\chi^2_{\mathrm{best}}/132)\), the increase of \(\chi^2\) over the best assumption in units of 1.05, because the best \(\chi^2\) is slightly above its expectation.
An assumption is *excluded* if \(\Delta\ge25\) and *allowed* if \(\Delta<9\); between the two we call it disfavoured. These are limits for decisions, fixed in advance, and not probabilities. In simulated data the test identified scaling in 100 of 100 cases and a falling structure function in 100 of 100.

What the smaller limit, 9, means was tested afterwards.\(^\dagger\) We simulated 100 data sets each with a true mean slope of 0.23 and of 0.98, and fitted functions of the third family. The \(\Delta\) of the true slope stayed below 3.7 in 95 of 100 sets and never reached 9 (largest value 8.5). Inside one family \(\Delta\) thus behaves as expected for one free number. This says nothing about how often chance would produce 25, or about a comparison of different families. We therefore attach no number of standard deviations to \(\Delta\).

#### Fixed in advance.

The quantities, limits and conditions for a verdict (Section 9) were written down before any cross-section was calculated. At that time we knew the published results, so the choice was not blind. Tests thought of later are marked with a dagger (\(^\dagger\)).

#### Checks of the calculation.

We use the formulas of the time for the elastic tail and for repeated soft radiation [16, 17, 14, 12]. (i) The elastic tail printed for 17 points at 4 degrees is reproduced within the limit set for all of them. (ii) The published corrected spectra, radiated by our program, return the uncorrected ones to 2.05% (r.m.s., 140 points). One point misses our limit of 10%, by 11.7%; its measured value lies below its neighbours.
(iii) Of three corrections quoted in [14] we meet two; at 26 degrees we find an elastic share of 13.9% where 11% is printed, outside our limit of 2 points. (iv)\(^\dagger\) The inelastic part alone agrees with Stein et al. to 2.4%. By our strict limits (ii) and (iii) count as missed.

One finding of these checks concerns the method. The usual shortcut lets photons fly only along the directions of the two electrons. Its form was chosen in 1971 by comparison with an exact calculation for a cross-section like the one found [13, 14]. For such a cross-section it gives 0.97 of the full radiation on average. For one that falls like the elastic one it gives 0.72 on average and 0.14 at worst. The shortcut is good for the published result but cannot be used to test the alternative.
We therefore add the full angular integral. This departs from our written plan; the exclusions are the same either way.

# 4. How large the correction is

![Figure 1. A small correction exists only at large \(x\). Every uncorrected point is coloured by the calculated share \(T\) of its counts that comes from electrons scattered under other conditions (the larger value of a scaling and a falling assumption). Lines join points of one spectrum. More than half of the counts may be displaced at the low-energy end of most spectra (rings); no point below \(x=0.39\) has a share of a fifth or less (triangles).](figures/plane.png)

The published measure of the correction is the ratio of corrected to uncorrected value. In the tables of the thesis it runs from 0.18 to 1.36. The thesis itself summarises the size as 0.8 to 1.4, but 29 of the 146 values in its tables lie below 0.8.

This ratio hides much of the correction, because electrons lost from a point and electrons gained can cancel. We therefore use the share \(T\) of the counts at a point that come from other conditions: elastic tail, plus inelastic events with a photon above 0.25 GeV. \(T\) is not measured but calculated. As it depends on the assumed cross-section, we take the larger value from a scaling and a falling assumption. Of the 21 points whose published ratio is within 5% of 1, 20 have \(T\) above 0.2.
The median of \(T\) is 0.26, the largest value 0.80. In 25 of 156 points more than half of the counts may come from elsewhere (Figure 1). The question of this paper is therefore justified: the correction is large enough to matter.

# 5. The slow fall is already in the uncorrected values

![Figure 2. Before and after the correction the slope stays far below that of the squared elastic form factors (dotted line). Slope \(n\) in bins of \(x\) (left) and \(x'\) (right). Open circles: values without any correction; filled circles: our corrected values; triangles: muons. Bars: one standard deviation including the common errors, but not the missing correction. Squares, calculated for the left panel only: what would be seen without correction if the true structure function fell like the elastic one; radiation flattens it, but not enough. The points of one bin are drawn side by side for clarity. Numbers in Table 4.](figures/slopes.png)

The simplest test needs no radiative correction.\(^\dagger\) Convert the uncorrected values as they stand into a structure function (Eq. 3) and take the slope. With a common \(n\) for all bins of \(x\) it lies between \(-0.05\) and 0.29, depending on how the points are weighted. The largest slope in any bin is 0.59, with equal weights; with the weights of Table 4 it is 0.56. So the correction did not introduce the slow fall.

This alone does not settle the matter, because radiation could disguise a steep fall: displaced electrons fill up the places where few should arrive. We calculated by how much.\(^\dagger\) A structure function that falls like the elastic one (mean \(n\) between 3.45 and 3.65 for the two variables) would appear in the uncorrected values with \(n\) between 1.19 and 2.53. The disguise is considerable, but it ends far above what is measured. Among all assumptions of this kind with a mean \(n\) of at least 1, the smallest
apparent slope is 0.78. The measured one is at most 0.29.

# 6. The decisive test: assume, radiate, compare

![Figure 3. A clearly falling structure function cannot fit small and large momentum transfer together. Two of the 14 uncorrected spectra, same beam energy, with three assumptions after radiation. Each assumption was fitted to all 141 points, here with every spectrum held at its printed height. Below: measured over calculated. The nearly scaling function stays within 0.90 to 1.06 (left) and 0.92 to 1.25 (right); the largest value is one point near \(W=2\) GeV. Bars, mostly hidden by the symbols: statistical error and 1.5%. The function with \(p=1\) and mean slope near 1 reaches 2.4. The one falling like elastic scattering is wrong in both directions, by factors from 0.13 to 456; its coefficients are restricted to positive values. At 6 degrees, points with \(Q^2\) below 1 GeV\(^2\) (largest \(W\)) are drawn but were not fitted.](figures/spectra.png)

Figure 3 shows the test for two spectra. A structure function that hardly falls describes both. One that falls clearly may be adjusted to one of them and then fails at the other.

For all 141 points the best assumption, with a power that varies with \(x'\), has a mean slope of 0.229 and \(\chi^2=138.8\) for 132 degrees of freedom: a good fit. Every assumption fixed in advance with a mean slope of 1 or more is excluded. The least bad has \(\chi^2=2774\), that is \(\Delta=2507\).
It is fitted badly even though it uses unphysical freedom: its best fit reverses the sign of the elastic tail.
**All clearly falling structure functions that we tested are excluded by the uncorrected data** (confidence label: *holds up*).

The nine fixed powers might be too rigid. We therefore let the power vary with \(x'\) as a quadratic function and prescribed only the mean slope\(^\dagger\) (Figure 4, left). Mean slopes of 0.15 and 0.3 are allowed (\(\Delta=6.0\) and 5.6), 0.1 and 0.35 are disfavoured (17 and 18), 0.5 is excluded (102), and 1 is far out (967). The limit \(\Delta=9\) is crossed near 0.14 and 0.32.

#### Does this range depend on the family?

It could, because a mean slope belongs to a function and not to the data. We repeated the search with 13 other families:\(^\dagger\) a linear or cubic power, four or six coefficients, two other forms of \(D\), another scale than 0.71, and \(x\) instead of \(x'\). Each is judged against its own best fit. In the 11 families built on \(x'\), the main one included, the lower limit lies between 0.13 and 0.14 and the upper one between 0.28 and 0.32.
For the 3 built on \(x\) the limits lie lower, between 0.07 and 0.27, but these families fit worse (\(\chi^2\) of 146 to 155). In all 14 families slope 0.5 has \(\Delta\) of at least 90 and slope 1 at least 799. The range 0.14 to 0.32 is thus a statement about functions that vary smoothly with \(x'\); the exclusion of 0.5 and above does not hinge on the family.

#### Exact scaling is not preferred either.

In \(x\) it is excluded (\(p=0\): \(\Delta=194\)); in \(x'\) it is disfavoured (\(\Delta=9.3\)). With \(D\) held constant above 1 GeV\(^2\), so that nothing but \(f\) remains, the values are 200 and 12.\(^\dagger\) The uncorrected data show a slow fall, not none.

![Figure 4. Left: only a slow fall agrees with the uncorrected data. Loss of agreement \(\Delta\) against the mean slope of the assumed function; line: power quadratic in \(x'\); circles: assumptions with a fixed power, listed in advance. Right: the iterated correction forgets where it started. Four of the six starts are drawn; the other two (a constant and the uncorrected data) end at the same value. Even from a start that falls like the elastic form factors it reaches the same slope, but one round would not have been enough.](figures/price.png)

# 7. Does the correction remember its starting point?

#### The iterated correction does not.

We ran it from six starts: four powers \(p\) from 0 to 4, a constant, and the uncorrected data. All six arrive at the same values within 0.1% at every point, after 4 to 9 rounds (Figure 4, right). **The result does not depend on the assumption at the start** (*demonstrated*, for this procedure and these data).
A single round would not do: from the elastic-like start it leaves an error of 40% in the median. Our final values agree with the published ones to 0.9% (r.m.s.) at 131 of 146 points; Section 11 deals with the other 15.

#### The one-pass correction of the first papers does, to a degree.

It needs cross-sections below the lowest beam energy, which were not measured at the same angle. We filled this region in six ways, from scaling to elastic-like, each also halved and doubled. The common slope then runs from 0.10 to 0.32, with an error of 0.016, and single points move by up to 173%. No filling brings the slope near 1.
For 86 of 115 points no filling matters by more than 5%\(^\dagger\); their slope is 0.241 to 0.242.

The first paper knew this. It says that the computation “involved no specific model” but needed “some extrapolation”; it estimates the uncertainty from extrapolating as less than 3%, and it states that results with a final energy above 7 GeV used no extrapolated data [1]. Our fillings are no estimate of that uncertainty. They are a stress test with deliberately extreme assumptions, made with the data of 1974. They show that the one-pass method can depend on the filling, not that the authors erred.

# 8. Where the correction is small, and with muons

![Figure 5. The slope at fixed \(x\) jumps where only small corrections are admitted, but so does that of a function which scales exactly in \(x'\) (diamonds). Slope against the largest correction admitted. Left: share \(T\) of displaced counts; no point has \(T\) below 0.1, and the points with \(T\le0.2\) all lie at large \(x\). Bars: one standard deviation including common errors, for fixed weights. Right: net change \(c\), the measure used in the literature, with muons; there small \(c\) selects small \(x\), and the slope moves the other way. On the right the electron points at fixed \(x'\) hardly move.](figures/scan.png)

If scaling were a product of the correction, it should disappear where the correction is small. We had fixed the condition: at \(T\le0.2\) the slope must agree with that of all points within two standard deviations.

#### The condition failed.

At \(T\le0.2\) (58 points) the slope is \(0.490\pm0.034\), for all points \(0.256\pm0.016\). The difference is \(0.23\pm0.03\), 7.7 standard deviations. Its error is taken from one covariance matrix for all points, so that shared points and shared errors count once (the two slopes have a correlation of 0.47). It does not contain the poor fit of a single slope to all bins (Section 10). Enlarging the errors by 1.9 to account for that leaves 4.0 standard deviations, and the condition still fails. Taken alone this looks like support for the objection.

#### The reason is the choice of points and variable.

All points with \(T\le0.2\) lie above \(x=0.39\).\(^\dagger\) There the slope at fixed \(x\) is larger, whatever the correction. A function that depends on \(x'\) alone scales exactly in that variable, but at fixed \(x\) it changes with \(Q^2\) (Eq. 3). We take the one fitted with \(p=0\) and leave out \(D\). Put through the same points with the same weights it gives 0.431 and 0.212, a step of 0.22 and thus nearly the same (Figure 5). The data exceed this step by 0.4 standard deviations.
At fixed \(x'\) the two slopes are \(0.132\pm0.046\) and \(0.057\pm0.016\), 1.7 standard deviations apart. We should have chosen \(x'\), or compared equal ranges of \(x\); we saw this only with the result.

What the data cannot say: below \(x=0.39\) there is no uncorrected point with a small correction, so there the test cannot be made with electrons.

#### Muons.

A muon is 207 times heavier than an electron and radiates far less. The NMC experiment at CERN printed its measured cross-sections and the resulting \(F_2\) ([18], Table 3 of version 2 of the preprint). We compare four bins of \(x\) from 0.15 to 0.5. In each we use the muon points inside the \(Q^2\) range of the electrons and the electron points within a factor of 1.3 of the range of the muons.
This leaves 32 muon points, 20 at 90 GeV and 12 at 120 GeV. The net change by the correction, \(|\)one-photon over measured value \(- 1|\), is at most 3.3%. The five printed systematic errors are treated as the table prescribes (those of the two energies independent between beam energies, the others common), with 2% for the height at each beam energy.
Muons give \(n=0.003\pm0.038\) and electrons \(0.073\pm0.041\), 1.3 standard deviations apart; no single bin differs by more than 0.4. **Muons show the same slow fall** (*holds up*, within the limits named next).

The comparison is not fully independent of SLAC. NMC shifted the heights of its data sets relative to each other, by \(-2.7\%\) at 90 and \(+1.1\%\) at 120 GeV, after a joint fit with data of SLAC and BCDMS, and above \(x=0.12\) it used the parametrisation of \(R\) by Whitlow et al. A shift that depends on beam energy can change a slope. We undid the shifts:\(^\dagger\) the muon slope becomes \(0.011\pm0.038\), 1.1 standard deviations from the electrons. With a free height for each beam energy, which makes any such shift irrelevant, it is \(-0.010\pm0.038\) (1.5). With \(R=0.18\) it is 0.002.
The agreement does not rest on the shifts. It covers four bins and one experiment. The muon values lie about 6% lower than ours in height, which does not affect the slopes.

# 9. Verdict by the rules fixed in advance

| condition | outcome |
| --- | --- |
| All clearly falling assumptions excluded, one that scales nearly (\(\|n\|\le0.25\)) allowed | **met** (smallest \(\Delta\) of a falling one: 2507) |
| The correction gives the same slope and values from all starts | **met** for the starts of the iteration; not met if the fillings of the one-pass method count as starts |
| Same slope at \(T\le0.2\) as for all points | **not met** (0.490 against 0.256) |
| Muons agree with electrons | **met** (1.3 standard deviations) |
| A clearly falling assumption is allowed | not met |
| The slope changes with the start by more than its error | not met for the iteration; met if the fillings count as starts |
| At \(T\le0.2\) the slope is at least 0.5 and larger than for all points by two standard deviations | not met, by a margin of 0.01 (0.490) |

**Table 1.** *The conditions written down before the analysis, and what came of them. All four in the upper part were required for a verdict in favour of the standard account, any one in the lower part for the objection.*

Neither list is complete (Table 1). **The formal verdict is “undecided”.** We do not change it afterwards. One word in our rules needs an explanation. They speak of “starts”, and use the word only for the iterated correction; that is how we apply it. Whoever counts the fillings of the one-pass method as starts gets another verdict: the sixth condition is then met, and the rules side with the objection. The verdict is also not stable: in 19 of 49 variations of the calculation the last condition is met, and the rules would then side with the objection.

We think that this condition does not measure what it was meant to. In all of these variations a function that scales exactly in \(x'\) shows a similar step. The data exceed it by at most 1.2 standard deviations and fall short of it by at most 2.0. Readers who prefer the rules to our explanation should take “undecided” as the result. The other findings do not depend on this choice.

# 10. How far the result can be pushed

|  | \(n\) (\(x\)) | \(n\) (\(x'\)) | falling | \(n=1\) | \(n\), \(T\le0.2\) |
| --- | --- | --- | --- | --- | --- |
| main analysis | \(0.26\) | \(0.06\) | 2507 | 966 | \(0.49\) |
| \(R=0\) | \(0.28\) | \(0.08\) | 2383 | 876 | \(0.53\) |
| \(R=0.5\) | \(0.23\) | \(0.03\) | 2540 | 1037 | \(0.43\) |
| formulas of Stein et al. | \(0.22\) | \(0.03\) | 2607 | 994 | \(0.51\) |
| photons along the electrons only | \(0.26\) | \(0.06\) | 2515 | 981 | \(0.48\) |
| material \(+10\%\) | \(0.26\) | \(0.06\) | 2486 | 943 | \(0.53\) |
| radiated inelastic part \(-20\%\) | \(0.24\) | \(0.04\) | 2677 | 1100 | \(0.33\) |
| radiated inelastic part \(+20\%\) | \(0.27\) | \(0.07\) | 2309 | 852 | \(0.54\) |
| elastic tail \(+10\%\) | \(0.25\) | \(0.05\) | 2507 | 966 | \(0.52\) |
| angle formula removed | \(0.24\) | \(0.04\) | 2537 | 986 | \(0.47\) |
| 4-degree data added | \(0.25\) | \(0.06\) | 2686 | 1084 | \(0.50\) |
| without 6 degrees | \(0.30\) | \(0.06\) | 786 | 507 | \(0.46\) |
| final energy above 4 GeV only | \(0.29\) | \(0.07\) | 853 | 673 | \(0.43\) |
| trend with final energy free | \(0.27\) | \(0.07\) | 2405 | 916 | \(0.51\) |
| all that raises \(n\) together\(^{\mathrm a}\) | \(0.36\) | \(0.16\) | 2105 | 759 | \(0.57\) |
| all that lowers \(n\) together\(^{\mathrm b}\) | \(0.16\) | \(-0.04\) | 2682 | 1183 | \(0.25\) |
| heights known to 10% only | \(0.37\) | \(0.09\) | 305 | 191 | \(0.46\) |
| heights free | \(0.66\) | \(0.19\) | 141 | 48 | \(0.81\) |
| both tails free | \(0.35\) | \(-0.06\) | 798 | 159 | \(0.77\) |
| heights, tails and trend free\(^{\mathrm c}\) | \(-0.69\) | \(-0.58\) | 9 | 7 | \(1.22\) |

[3pt]
\parbox{0.93\textwidth}{ \(^{\mathrm a}\) \(R\) falling from 0.5 to 0 with \(Q^2\), radiated part \(+20\%\), elastic tail \(-10\%\), material \(+10\%\), cross-section at low \(Q^2\) doubled, angle formula applied twice. \(^{\mathrm b}\) The opposite of each. \(^{\mathrm c}\) In this case the corrected values have no meaningful slope: the unconstrained trend tilts all spectra.}
**Table 2.** *Variations.\(^\dagger\) A selection of 20 of the 50 settings, chosen to show each kind of change and the extremes; all are in `results/robust.json` of the repository. \(n\): common slope of the corrected values at fixed \(x\) and \(x'\); “falling”: smallest \(\Delta\) of the assumptions fixed in advance with mean slope 1 or more; “\(n=1\)”: \(\Delta\) of the best function with mean slope 1; last column: slope at \(T\le0.2\), fixed \(x\). An assumption is excluded from \(\Delta=25\). The lower part gives up knowledge that the experiment had. The search for “\(n=1\)” was repeated for this table and differs from Section 6 by one unit. Changing the elastic tail alone leaves \(\Delta\) as it is, because the free overall height absorbs the change.*

We repeated the analysis with 50 settings (Table 2). Five of them give up knowledge of the errors: heights known to 10% only, heights free, both tails free, everything free, and the printed systematic errors taken as independent from point to point. We count the other 45 as within or near known errors. In these, the common slope runs from 0.11 to 0.36 at fixed \(x\) and from \(-0.04\) to 0.16 at fixed \(x'\). Every clearly falling assumption fixed in advance stays excluded, with \(\Delta\) of at least 786; the best function with slope 1 costs at least 507, with slope 0.5 at least 42.

#### When does the test lose its power?

If both tails may take any size in every spectrum, slope 1 is still excluded (\(\Delta=159\)) and would need radiated parts 2.2 to 9.1 times the calculated ones. If the heights of all spectra are free, slope 1 still costs 48, and the heights would have to be wrong by \(-61\) to \(+37\%\); but slope 0.5 is then allowed. If heights, tails and trend are all free at once, the test decides nothing (\(\Delta=7\) for slope 1).
The result therefore rests on calibration: the experimenters state that they knew each spectrum to better than 10%.

#### The common slope is not a constant of nature.

Our value of \(0.256\pm0.016\) is an average over bins whose slopes run from \(-0.06\) to 0.58 (Table 4); a single slope describes them badly (\(\chi^2=481\) for 128 degrees of freedom). This is no contradiction to the good fit of Section 6: there the slope may change with \(x'\), and only its mean is quoted. With other weights for the same points it lies between 0.08 and 0.26. The error holds for fixed weights only. The slopes inside the bins are stable, except in the lowest bin, and they are what should be quoted.

# 11. What this does not show

#### It is not a test of the first data.

The numbers we used are from 1974. One link to 1968 exists.\(^\dagger\) The first paper shows an uncorrected spectrum as a figure (10 GeV, 6 degrees) [1]. We read three points from it. The function fitted to the uncorrected data of 1974 predicts them with a ratio of measured to calculated value of 0.92 to 0.95; for the least bad falling assumption the ratio is 0.31 to 0.35.
The remaining 5 to 8% is mostly a difference in height that also separates the corrected values of the two experiments (0.955 at 6 degrees). The paper does not print the thickness of its target; we took it from Poucher's thesis [19]. The corrected values of 1968 have slopes of \(0.041\pm0.032\) at fixed \(x\) and \(-0.034\pm0.033\) at fixed \(x'\). Label: *indicated*.

#### Fifteen points remain unexplained.

At 6 degrees and final energies below 5.2 GeV our corrected values lie above the published ones, by 15% on average and 50% at worst. These are points where most counts are displaced, so that a difference of 6% of the measured value becomes 15% of the corrected one. Making both tails 15% larger would remove most of it but spoil the agreement elsewhere.
We could not find the cause. Only one of the 15 points belongs to the main set, and without all 6-degree data the clearly falling assumptions remain excluded (\(\Delta=786\)). Label: *not reproducible*.

#### One radiation theory.

All calculations use quantum electrodynamics to lowest order with the usual treatment of soft photons. The test with free tails above, and the uncorrected slopes, limit how much an error there could matter.

#### Missing numbers.

Three sets of data would decide what we could not: the uncorrected values of 1968 as numbers; uncorrected points with \(T\le0.2\) below \(x=0.39\); and spectra below the lowest beam energies used at 6, 15 and 18 degrees (7, 13.3 and 6.5 GeV). The tables of two further muon experiments (EMC, BCDMS) were not accessible to our automated search and were not used.

#### Slow fall is not the same as constituents.

We test that the structure function falls slowly with momentum transfer. The step from there to point-like parts of the proton needs theory and further measurements, and is not examined here.

# 12. Conclusion

1. The correction is large. Up to 80% of the counts at a point may come from electrons scattered under other conditions, and the published ratio of corrected to uncorrected value hides part of this (*demonstrated*).
2. Scaling was not created by it. The uncorrected spectra of 1974 exclude every structure function we tested that falls clearly with momentum transfer, by a wide margin and in all 45 variations within or near known errors (*holds up*). For functions that vary smoothly with \(x'\) the allowed mean slope is about 0.14 to 0.32; with the errors as known, none of 14 families allows 0.5. The squared elastic form factors have 3.35.
3. The iterated correction forgets its starting point, even one that falls like the elastic form factors (*demonstrated*). The older one-pass method depends on what is assumed below the lowest beam energy, but not enough to matter for this question (*demonstrated*).
4. One of four conditions fixed in advance failed: the slope at fixed \(x\) is larger where the correction is small. Exact scaling in \(x'\) would give nearly the same step (*indicated*). The formal verdict stays “undecided”.

# Appendix A. The analysis chain

| step | what it uses | size of the correction | its error | page |
| --- | --- | --- | --- | --- |
| trigger | data: a second trigger | 0.25%, at most 1% | 0.25% | 72, 73 |
| track chambers | data | 4–6% | 1.5% | 70, 72 |
| dead time | data: four counters of known dead time | below 1% at 15 to 20.6 degrees; at times 5–7% at 6 and 10 degrees | 0.5% | 70, 72 |
| pions mistaken for electrons | data | below 2% for 98% of runs; 5–20% at 6 and 10 degrees near \(E'=7\) GeV | 1–2.5% | 72 |
| empty target | data: runs with an empty cell | 5% | 1.5% | 72 |
| electrons from photon pairs | data: runs with reversed polarity | below 1% except at low \(E'\) | 1.5% | 72, 73 |
| accepted solid angle | **simulation** (Monte Carlo) of the spectrometer, adjusted to calibration runs | 2% (6 degrees) to 6% (20.6 degrees) | 1.5% | 61, 72, 162–168 |
| angle and momentum scale | calibration: elastic peaks, slits | varies with \(E'\) by 4% and 9% | 1%, 3% | 59, 72 |
| asymmetric angle limits | **a formula in \(x'\)** | 0–6% | 1% | 72, 74 |
| removal of bad runs | judgment, run by run | not stated | not stated | 75 |
| *= uncorrected cross-section, used in this paper; systematic error about 5 to 6%* |  |  |  |  |
| elastic tail | measured elastic form factors, theory, material in the beam | up to 61% of the counts\(^{\mathrm a}\) | 3% of the tail\(^{\mathrm b}\) | 76 |
| inelastic correction | **the result itself** at other energies of the same angle; theory; material | ratio 0.46–1.37\(^{\mathrm a}\) | 5% | 72, 76–79 |
| *= corrected cross-section; systematic error 7.5%* |  |  |  |  |
| ratio \(R\) | corrected data at several angles, used as a constant | 0.18 | 0.10 | [13, 12] |

[3pt]
\parbox{0.93\textwidth}{ \(^{\mathrm a}\) Our calculation of the tail; the ratio follows from it and the printed tables. \(^{\mathrm b}\) From [14]. All other sizes and errors as printed.}
**Table 3.** *From counts to \(F_2\) for the experiment of 1974; pages refer to the thesis [10]. The result enters its own calculation in the inelastic correction only.*

# Appendix B. The assumed functions and the fit

#### Functions.

With \(Q^2\) in GeV\(^2\) and \(W\) in GeV, the first and third family are

\[ F_2=D(Q^2)\,g(W)\,\bigl(1+Q^2/0.71\bigr)^{-p(z)}\sum_{i=3}^{7}a_i\,(1-z)^i,\qquad z=x\ \text{or}\ x'. \]

In the first family \(p\) is a constant: 0, 0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4, or free. In the third, \(p=b_0+b_1z+b_2z^2\). The second family is \(F_2=D g (1+Q^2/0.71)^{-m}\sum_{i=0}^{4}a_i[\ln(W/2)]^i\) with \(m\) from 0 to 4 in steps of 0.5. \(D=1-W_2^{\mathrm{el}}(Q^2)\) lies between 0.93 and 1 in the main set and by itself causes a mean slope of \(-0.02\).
The factor \(g=1-\exp[-(W-1.073)/0.13]\) switches \(F_2\) on above the threshold for one pion. Radiation also needs \(F_2\) below \(W=2\) GeV; there the same function is multiplied by a common factor \(1\pm0.3\). The search of Section 6 over other families replaces the quadratic power by a linear or cubic one, the five terms by four or six, \(D\) by \(Q^2/(Q^2+0.25)\) or by a function that is constant above 1 GeV\(^2\), and 0.71 by 0.2 or 3.

#### Signs.

In the test itself no coefficient is restricted, and the overall height is free as well. We require \(a_i\ge0\) only where \(F_2\) has to be a possible cross-section: for the falling assumption behind \(T\), for the calculation of what radiation can disguise (Section 5), and for the elastic-like curve of Figure 3.

#### Fit.

The calculated value at a point of spectrum \(s\) is

\[ m=H\,\bigl[1+h_s+t\,(E'-\bar E')\bigr]\,\bigl[(1+e_s)\,m_{\mathrm{tail}}+m_{\mathrm{soft}}+(1+r_s)\,m_{\mathrm{hard}}\bigr], \]

with the elastic tail and the inelastic parts with photons below and above 0.25 GeV. We minimise \(\chi^2=\sum(y-m)^2/\sigma^2+\sum(q/\delta_q)^2\). The first sum runs over the points, with \(\sigma\) the statistical error and 1.5% in quadrature. The second runs over the 44 quantities with a known error \(\delta_q\): 3% for each \(h_s\) and \(e_s\), 10% for each \(r_s\), 0.0042 per GeV for \(t\), and 0.3 for the factor below \(W=2\) GeV.
Each of these brings its own term and does not count as free. Free are the five \(a_i\), the height \(H\) and, in the third family, three numbers in \(p\). This gives \(141-9=132\) degrees of freedom for the best assumption, the number used in \(\Delta\) for all.

#### Common slope.

In every bin, values are moved to the mean \(x\) of the bin along the best fitted function at fixed \(Q^2\). Then \(\ln F_2=c_{\mathrm{bin}}-n\ln Q^2\) is fitted by least squares with the full covariance matrix, which contains the common errors listed above. A bin is used if its \(Q^2\) values span at least a factor of 1.5.

#### Which points are used where.

Of the 156 points with \(W\ge2\) GeV, 141 have \(Q^2\ge1\) GeV\(^2\) (main set). Of these, 138 lie in usable bins of \(x\) and 139 in usable bins of \(x'\). One slope and nine heights leave 128 and 129 degrees of freedom. A published corrected value exists for 146 of the 156; the check by re-radiation uses the 140 of these with a ratio of corrected to uncorrected value above 0.5.
The one-pass correction needs several spectra at one angle. This leaves 6, 15 and 18 degrees, with 115 points of the main set. Of the 58 points with \(T\le0.2\), 49 lie in usable bins.

# Appendix C. Slopes in bins

|  | at fixed \(x\) | at fixed \(x'\) |  |  |  |  |  |
| --- | --- | --- | --- | --- | --- | --- | --- |
| bin | \(Q^2\) | corrected | uncorrected | points | corrected | uncorrected | points |
| 0.06–0.1 | 1.0–1.8 | \(0.12\pm0.13\) | \(0.19\pm0.13\) | 4 | \(0.04\pm0.09\) | \(0.30\pm0.09\) | 5 |
| 0.1–0.15 | 1.3–2.2 | \(0.01\pm0.13\) | \(0.03\pm0.13\) | 4 | \(-0.07\pm0.11\) | \(0.07\pm0.11\) | 5 |
| 0.15–0.2 | 1.4–5.5 | \(-0.06\pm0.04\) | \(-0.21\pm0.04\) | 14 | \(-0.06\pm0.03\) | \(-0.25\pm0.03\) | 13 |
| 0.2–0.3 | 1.5–7.9 | \(0.01\pm0.03\) | \(-0.07\pm0.03\) | 15 | \(0.01\pm0.03\) | \(-0.10\pm0.03\) | 20 |
| 0.3–0.4 | 1.6–10.0 | \(0.07\pm0.02\) | \(0.00\pm0.02\) | 20 | \(0.01\pm0.02\) | \(-0.03\pm0.02\) | 24 |
| 0.4–0.5 | 2.3–11.5 | \(0.13\pm0.03\) | \(0.06\pm0.03\) | 15 | \(0.01\pm0.04\) | \(-0.06\pm0.04\) | 13 |
| 0.5–0.6 | 3.4–15.0 | \(0.21\pm0.03\) | \(0.17\pm0.03\) | 15 | \(0.08\pm0.04\) | \(0.03\pm0.04\) | 15 |
| 0.6–0.7 | 5.6–16.3 | \(0.37\pm0.04\) | \(0.36\pm0.04\) | 21 | \(0.08\pm0.05\) | \(0.00\pm0.05\) | 19 |
| 0.7–0.85 | 8.0–18.9 | \(0.58\pm0.05\) | \(0.56\pm0.05\) | 30 | \(0.21\pm0.08\) | \(0.22\pm0.08\) | 25 |

**Table 4.** *Slope \(n\) of electrons in bins of \(x\) and \(x'\), corrected and uncorrected, with errors that include the common ones. For the uncorrected values the same errors are used; they describe the measurement, not the missing correction. The bins hold 138 and 139 of the 141 points; the others lie outside the bins. \(Q^2\) in GeV\(^2\).*

# Data and code availability

All code, the transcribed tables, results and working documents are in the repository https://github.com/Calculemus1685/t006-scaling-corrections. The rules written before the analysis are in `METHOD.md`, departures from them in `DISCREPANCIES.md`, choices in `ASSUMPTIONS.md`, and the commands in `README.md`. Every computed number in this paper is compared with the result files by a program. The version of the analysis is fixed by `code/CHECKSUMS.txt`, which lists the SHA-256 checksums of programs, results and working documents; its own begins with `64c20d29e4b0368d`.
The sources were downloaded on 30 December 2026; addresses and checksums are listed in the repository. All cited works were read, at least in the passages used, in the version that the reference list names or links. Not openly accessible and not read: the journal versions of refs. [16, 1, 2, 13, 12, 11], for which the laboratory preprints were used, and Breidenbach's thesis (MIT, 1970), of which we found no open copy.
The programs, the analysis and the text were produced with Claude Opus 5.6 in Claude Code; the responsible researcher decides on publication. Software: Python 3.12.13, numpy 2.5.2, scipy 1.18.0, matplotlib 3.11.1.

# Closing note

Results in science are never final. The findings reported here depend on the data,
methods and sources available at the date of this paper. Further investigation,
independent repetition and criticism are welcome.

# References

1. E. D. Bloom et al., High-energy inelastic e-p scattering at 6 and 10 degrees, Phys. Rev. Lett. 23, 930 (1969), [doi:10.1103/PhysRevLett.23.930](https://doi.org/10.1103/PhysRevLett.23.930); read as SLAC-PUB-642.
2. M. Breidenbach et al., Observed behavior of highly inelastic electron-proton scattering, Phys. Rev. Lett. 23, 935 (1969), [doi:10.1103/PhysRevLett.23.935](https://doi.org/10.1103/PhysRevLett.23.935); read as SLAC-PUB-650.
3. M. Riordan, The discovery of quarks, Science 256, 1287 (1992), [doi:10.1126/science.256.5061.1287](https://doi.org/10.1126/science.256.5061.1287); read as SLAC-PUB-5724.
4. H. W. Kendall, Deep inelastic scattering: experiments on the proton and the observation of scaling, Rev. Mod. Phys. 63, 597 (1991), [doi:10.1103/RevModPhys.63.597](https://doi.org/10.1103/RevModPhys.63.597); read as the Nobel lecture, nobelprize.org.
5. J. D. Bjorken, Particle physics and the SLAC linac: 1962–1982, FERMILAB-Conf-82/57-THY (1982), p. 13 and Fig. 13, https://inspirehep.net/literature/187814.
6. R. E. Taylor, Inelastic electron-proton scattering in the deep continuum region, SLAC-PUB-677 (1969), https://www.slac.stanford.edu/pubs/slacpubs/0500/slac-pub-0677.pdf.
7. L. W. Whitlow, Deep inelastic structure functions from electron scattering on hydrogen, deuterium, and iron, thesis, SLAC-357 (1990), [doi:10.2172/1454058](https://doi.org/10.2172/1454058).
8. B. Badelek, D. Bardin, K. Kurek and C. Scholz, Radiative correction schemes in deep inelastic muon scattering, Z. Phys. C 66, 591 (1995), [doi:10.1007/BF01579633](https://doi.org/10.1007/BF01579633), arXiv:hep-ph/9403238.
9. M. W. Krasny, Radiative corrections to DIS, Acta Phys. Polon. B 39, 1605 (2008), arXiv:0805.0690.
10. M. D. Mestayer, A measurement of the proton structure functions using inelastic electron scattering, thesis, SLAC-214 (1978), [doi:10.2172/6852995](https://doi.org/10.2172/6852995).
11. M. D. Mestayer et al., The ratio \(\sigma_L/\sigma_T\) from deep-inelastic electron scattering, Phys. Rev. D 27, 285 (1983), [doi:10.1103/PhysRevD.27.285](https://doi.org/10.1103/PhysRevD.27.285); read as SLAC-PUB-2933.
12. S. Stein et al., Electron scattering at 4\(^\circ\) with energies of 4.5–20 GeV, Phys. Rev. D 12, 1884 (1975), [doi:10.1103/PhysRevD.12.1884](https://doi.org/10.1103/PhysRevD.12.1884); read as SLAC-PUB-1528.
13. G. Miller et al., Inelastic electron-proton scattering at large momentum transfers, Phys. Rev. D 5, 528 (1972), [doi:10.1103/PhysRevD.5.528](https://doi.org/10.1103/PhysRevD.5.528); read as SLAC-PUB-815.
14. G. Miller, Inelastic electron scattering at large angles, thesis, SLAC-129 (1971), https://inspirehep.net/literature/67114.
15. W. B. Atwood, Electron scattering off hydrogen and deuterium at 50 and 60 degrees, thesis, SLAC-185 (1975), https://inspirehep.net/literature/100718.
16. L. W. Mo and Y. S. Tsai, Radiative corrections to elastic and inelastic \(ep\) and \(\mu p\) scattering, Rev. Mod. Phys. 41, 205 (1969), [doi:10.1103/RevModPhys.41.205](https://doi.org/10.1103/RevModPhys.41.205); read as SLAC-PUB-380.
17. Y. S. Tsai, Radiative corrections to electron scatterings, SLAC-PUB-848 (1971), https://www.slac.stanford.edu/pubs/slacpubs/0750/slac-pub-0848.pdf.
18. M. Arneodo et al. (New Muon Collaboration), Measurement of the proton and deuteron structure functions, \(F_2^p\) and \(F_2^d\), and of the ratio \(\sigma_L/\sigma_T\), Nucl. Phys. B 483, 3 (1997), [doi:10.1016/S0550-3213(96)00538-X](https://doi.org/10.1016/S0550-3213(96)00538-X), arXiv:hep-ph/9610231v2.
19. J. S. Poucher, Inelastic electron-deuteron scattering at high energies, thesis, MIT (1971), https://hdl.handle.net/1721.1/13333.
