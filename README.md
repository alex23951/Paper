# Epicardial-origin ECG criteria in outflow-tract arrhythmias: code, plan and outputs

Code, dated analysis plan and outputs for the article "Electrocardiographic criteria for an epicardial origin in
outflow-tract ventricular arrhythmias eliminated without epicardial ablation: positive rates and their dependence on
measurement definitions in an open database" by Alex Roungos (Herz-Neuro-Zentrum Bodensee, Münsterlingen,
Switzerland), submitted to EP Europace.

## Contents
- `code/`: the analysis scripts. `code/vendor/` holds unmodified copies of the measurement package
  ecg_depth_criteria 0.3.0 and its scoring scripts; `code/srs_fix.patch` and `code/vendor_srsfix/` hold the
  shortest-RS correction of 27 Oct 2026. `code/README.md` lists every run step, with the dated additions.
- `plan/analysis-plan.md`: the analysis plan fixed on 26 Oct 2026, with its dated amendments (27 Oct and
  5 Dec 2026). The analyses added on 5 Dec 2026 are exploratory; those added after results had been seen are
  marked post hoc in the plan and in the article.
- `outputs/2026-10-27-shortest-rs-corrected/`: the main results reported in the article.
- `outputs/2026-12-05-added-analyses/`: the analyses added on 5 Dec 2026 (fiducial shifts, a second onset rule,
  the pseudo-delta at fixed slopes, V1 pattern, reader marks, normally conducted beats), with their figures.
- `outputs/2026-10-26-first-run/`: the first run, before the shortest-RS correction (kept for the record).
- `outputs/graphical-abstract/`: the graphical abstract and the values it shows.
- `docs/rerun-2026-12-05/`: a clean rerun from a fresh download, in which every output file was byte-identical,
  and the post hoc port to ecg_depth_criteria 0.4.1.

Paths in `code/README.md`, the plan and the reports that start with `notes/R/2026-10-26-zheng-paper/` refer to the
project folder the work was done in. In this repository those files are under `plan/`, `outputs/` and `docs/`.

## Data
The ECGs are not included. They are public under a CC0 waiver at figshare (collection
10.6084/m9.figshare.c.4668086.v2), described in Zheng J et al., Sci Data 2020;7:98 (doi:10.1038/s41597-020-0440-8).
`code/README.md` gives the file names and their MD5 checksums.

## Reproducing the results
Python 3 with numpy, scipy, matplotlib, openpyxl and Pillow. The rerun of 5 Dec 2026 used Python 3.13.18,
numpy 2.5.3, scipy 1.18.1 and matplotlib 3.11.2. Follow the numbered steps in `code/README.md`; run Python with
`-I -B` and keep the downloaded data in a folder of its own.

## Not included
The blinded reader set (60 templates and its key) stays private until two readers have marked it.

## Use of AI tools
The code, analyses, figures and first draft were produced with an AI assistant (Claude, Anthropic) under the
author's direction; the article's Acknowledgements give the details.

## Licence
Code: MIT (see `LICENSE`). Plan, outputs and documents: CC BY 4.0. The ECG data keep their CC0 waiver.

## Citation
Please cite the article and this archive. Release 1.0.0 is archived at Zenodo:
https://doi.org/10.5281/zenodo.24925460 (all versions: https://doi.org/10.5281/zenodo.24925459). See `CITATION.cff`.

Repository: https://github.com/alex23951/Paper
