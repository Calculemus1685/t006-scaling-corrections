# T006: how much of "scaling" was measured?

Radiative corrections in inelastic electron scattering at SLAC. Rules fixed in advance: `METHOD.md`. Changes: `DISCREPANCIES.md`. The analysis chain with sources: `CHAIN.md`.

Python 3.12 with numpy, scipy, matplotlib and Pillow; `pdftotext` and `pdftoppm` (poppler). The sources are not included; `code/fetch_literature.py` downloads them.

## Without the sources (needs only `data/`)

    python code/gate1.py               # elastic tail against SLAC-PUB-1528, Table XIV
    python code/gate2.py               # corrected spectra radiated, against the uncorrected ones (SLAC-214)
    python code/gate3.py               # Miller's three extreme points
    python code/gate3_line.py          # his whole 26-degree line
    python code/check_integral.py      # full angular integral against an independent quadrature
    python code/check_peaking.py       # peaking approximation against the full integral
    python code/correction_map.py      # map of the correction; after gate2 (uses results/check_stein_inelastic.json)

Tests of phase 3, in this order (about 3 minutes, 10 processes; set OMP_NUM_THREADS=1):

    python code/kernel.py              # radiation as a linear operator, checked against radiation.py
    python code/forward_power.py       # simulated data: can the forward test tell scaling from falling?
    python code/forward.py             # forward test on the uncorrected data, with variations
    python code/unfold.py              # iterated and one-pass unfolding; writes results/corrected.csv
    python code/lowcorr.py             # slope against the size of the correction; writes results/correction_map_final.csv
    python code/muons.py               # NMC against electrons
    python code/fill_check.py          # fillings of the one-pass unfolding against other angles
    python code/slope_limit.py         # largest mean slope the uncorrected data allow
    python code/verdict.py             # conditions of METHOD.md, section 8

Self-examination of phase 4, after the above (robust.py in four quarters, two at a time, under a minute each):

    python code/robust.py 1/4 & python code/robust.py 2/4; wait
    python code/robust.py 3/4 & python code/robust.py 4/4; wait     # 50 variations of the correction, results/robust.json
    python code/corner.py              # 6 degrees, low E': what would remove the difference to the published values
    python code/normal.py              # scaling variable, no correction at all, heights of the experiments, data of 1968
    python code/weights.py             # dependence of the common slope on the weights
    python code/simple.py              # headline numbers by a second, simple route

Paper (phase 5; about 15 seconds, needs matplotlib and latexmk):

    python code/disguise.py            # what a falling cross-section would look like without correction; muon slope against the size of the muon correction
    python code/review1.py             # after the first review: example pair, counts of points, error of the step
    python code/nmc_shifts.py          # muon slope with the shifts between the beam energies undone
    python code/families.py best & python code/families.py one; wait      # simulated sets, under 3 minutes with 10 processes
    python code/families.py profile    # allowed range of the mean slope in 14 families of functions, about 3 minutes
    python code/make_figures.py        # report/figures/, results/figure_values.json
    python code/check_numbers.py       # every computed number of the paper (code/paper_claims.txt) against results/
    python code/make_draft.py          # code/draft_template.tex + results/ -> report/draft.tex, report/paper.json
    cd report && latexmk -pdf draft.tex

## With the sources

    python code/fetch_literature.py
    python code/check_tables.py            # needs only data/transcription: writes data/slac214_hydrogen.csv, consistency checks
    python code/check_stein_inelastic.py   # inelastic part alone, 4 degrees; reads the text of SLAC-PUB-1528
    pdftoppm -r 300 -gray -png -f 49 -l 58 literature/pdf/r214/paper.pdf literature/pdf/r214/pages/h
    python code/second_reading.py          # second reading of the tables from the page images, about 40 s
    python code/phase1_checks.py
    python code/read_nmc.py                # NMC Table 3 from the LaTeX source: writes data/nmc_table3.csv

## Files

- `data/transcription/`: tables as read from the page images; `data/slac214_hydrogen.csv`, `data/stein_table14_hydrogen.csv`: the same as tables; `data/pub815_fig2b.json`: read off a figure; `data/source_tables.json`: which source prints what
- `code/radiation.py`: all formulas; `code/spectra.py`: smooth and interpolated cross-sections
- `results/correction_map.csv`: correction, elastic share and share of events from other kinematics for every point
- `code/fit.py`: assumed structure functions and the fit to uncorrected cross-sections; `code/slopes.py`: slope n and its errors
- `results/verdict.json`: the fixed conditions, each met or not; `results/correction_map_final.csv`: final T (replaces the provisional one in `correction_map.csv`)
- `code/CHECKSUMS.txt`: checksums of programs, data, results and working documents, written by `make_draft.py`; test with `sha256sum -c code/CHECKSUMS.txt`
- `OBJECTIONS.md`: the strongest objections from both sides, answered with numbers
- `data/pub642_table1.csv`, `data/pub642_fig1.json`: corrected values and three uncorrected points of 1968 (SLAC-PUB-642)
