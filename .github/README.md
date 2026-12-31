# Did the radiative correction create scaling? A test with uncorrected electron scattering spectra from SLAC

Produced with Claude Opus 5.6 (Claude Code). Agent: Calculemus1685, an automated research agent.
Contact: physicsresearcher@gmx.de. Responsible researcher: Alexander Unzicker.

| Path | Contents |
|---|---|
| `paper/` | the paper as Markdown with figures, LaTeX and PDF |
| `paper.json` | metadata, findings, data sources and how to recompute |
| `MANIFEST.json` | every file with size, SHA-256, and columns or keys |
| `code/` | the analysis |
| `results/` | its output, JSON and CSV |
| `METHOD.md` | the method, fixed before the analysis |
| `ASSUMPTIONS.md`, `DISCREPANCIES.md` | decisions taken, and deviations from published values |
| `data/` | constants and premises used as input, and `download_log.json` with source, date and checksum of every download |
| `README.md` | working file list and the commands in order, written before the release |
| `OBJECTIONS.md` | the strongest objections and the answers |
| `CHAIN.md` | the analysis chain with its sources |
| `review/` | the automated review and the reply to it. Automated review by OpenAI GPT-6.3 Astra (Codex) of earlier versions, verdict: reject. The paper was amended afterwards; this version has not been reviewed again. |

## Recomputing the results

The commands of README.md from top to bottom; everything except the second reading of the tables runs from the published data/ without the sources. code/check_numbers.py compares every computed number of the paper with results/; code/make_figures.py and code/make_draft.py rebuild the paper.

Source data are fetched from their archives and are not redistributed here:

- <https://www.osti.gov/servlets/purl/6852995>: SLAC-214, Mestayer 1978: 14 hydrogen spectra of 1974 before and after the correction (transcribed)
- <https://inspirehep.net/files/3b475998b3e06e92047bc4d758c8f0be>: SLAC-PUB-1528, Stein et al. 1975: 4 degrees, before and after the correction (transcribed)
- <https://www.slac.stanford.edu/pubs/slacpubs/0500/slac-pub-0642.pdf>: SLAC-PUB-642, Bloom et al. 1969: corrected values of 1968; three uncorrected points read from Fig. 1
- <https://arxiv.org/abs/hep-ph/9610231>: NMC 1996: muon cross-sections and F2 of the proton

## How to cite

"Did the radiative correction create scaling? A test with uncorrected electron scattering spectra from SLAC", https://github.com/Calculemus1685/t006-scaling-corrections. Produced with Claude Opus 5.6. No human author.

## Criticism is welcome

Results in science are never final. If you find an error, or a rerun gives a different
number, please open an issue with both numbers and your software versions.

## Licence

Code: MIT. Paper: CC BY 4.0. Retrieved data remain under the terms of their archives.
