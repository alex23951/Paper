# Epicardial-origin ECG criteria in outflow-tract arrhythmias: code, plan and outputs

Code, dated analysis plan and outputs for the article "Electrocardiographic criteria for an epicardial origin in
outflow-tract ventricular arrhythmias eliminated without epicardial ablation: positive rates and their dependence on
measurement definitions in an open database" by Alex Roungos (Herz-Neuro-Zentrum Bodensee, Münsterlingen,
Switzerland), submitted to EP Europace.

## Contents
- `code/`: the analysis scripts. `code/vendor/` holds unmodified copies of the measurement package
  ecg_depth_criteria 0.3.0 and its scoring scripts; `code/srs_fix.patch` and `code/vendor_srsfix/` hold the
  shortest-RS correction of 27 Oct 2026. `code/README.md` lists every run step, with the dated additions.
- `plan/analysis-plan.md`: the analysis plan fixed on 26 Oct 2026, with its dated amendments (27 Oct, 5 Dec,
  7 Dec, 8 Dec and 13 Dec 2026). The analyses added on 5 Dec 2026 are exploratory; those added after results had
  been seen, the checks of 7 and 8 Dec 2026 and the comparison added on 13 Dec 2026 are marked so in the plan and
  in the article.
- `outputs/2026-10-27-shortest-rs-corrected/`: the main results reported in the article.
- `outputs/2026-12-05-added-analyses/`: the analyses added on 5 Dec 2026 (fiducial shifts, a second onset rule,
  the pseudo-delta at fixed slopes, V1 pattern, reader marks, normally conducted beats), with their figures.
- `outputs/2026-12-07-post-hoc/`: the post hoc checks of 7 Dec 2026, made after an outside audit of the draft:
  records by side and sub-site label (P0), the primary-set rates without the records that have a blank sub-site
  label (P1), the two slopes behind the main pseudo-delta rule (P2) and the four QRS-end candidates of 19 Oct 2026
  against the author's marks (P3). Its `figures/` folder holds Figure 1 of the article, which differs from the
  5 Dec file in one label.
- `outputs/2026-12-08-post-hoc/`: the post hoc check of 8 Dec 2026, made after a follow-up of that audit: the order
  of the package's two QRS ends in every analysed record, and the Daniels maximum deflection index recomputed with
  the later of the two (P4). The stored analysis remains the primary one.
- `outputs/2026-12-13-added-comparison/`: the comparison file of the 5 Dec analyses with one more row, added on
  13 Dec 2026 after the final check of the draft: the pseudo-delta ended at a fixed slope of 8 mV/s against the
  lower of the two counts that fit the published specificity of Berruezo et al. (1 of 27). Its README gives the
  row and the rerun. The files of `outputs/2026-12-05-added-analyses/` are kept as they were written on 5 Dec.
- `inputs/reader-marks-2026-10-19/`: the author's blinded marks on 40 templates, which `code/added_controls.py`
  reads for the reader analysis (E6); its README says what the marks were first made for.
- `outputs/2026-10-26-first-run/`: the first run, before the shortest-RS correction (kept for the record).
- `outputs/graphical-abstract/`: the graphical abstract and the values it shows (one sentence of its third panel
  was corrected on 7 Dec 2026).
- `docs/rerun-2026-12-05/`: a clean rerun from a fresh download, in which every output file was byte-identical,
  and the post hoc port to ecg_depth_criteria 0.4.1. Its lists of hashes describe the code and the outputs of
  5 Dec 2026, before the line of 13 Dec 2026 was added to `code/added_controls.py`.

Paths in `code/README.md`, the plan and the reports that start with `notes/R/2026-10-26-zheng-paper/` refer to the
project folder the work was done in. In this repository those files are under `plan/`, `outputs/` and `docs/`
(`amendment-2026-12-07-posthoc/` is `outputs/2026-12-07-post-hoc/`, `amendment-2026-12-08-posthoc/` is
`outputs/2026-12-08-post-hoc/`, and `amendment-2026-12-13-comparison/` is `outputs/2026-12-13-added-comparison/`),
and `notes/A/2026-10-19-qrs-end/calibration/` is `inputs/reader-marks-2026-10-19/`.

## Data
The ECGs are not included. They are public under a CC0 waiver at figshare (collection
10.6084/m9.figshare.c.4668086.v2), described in Zheng J et al., Sci Data 2020;7:98 (doi:10.1038/s41597-020-0440-8).
`code/README.md` gives the file names and their MD5 checksums.

## Reproducing the results
Python 3 with numpy, scipy, matplotlib, openpyxl and Pillow. The rerun of 5 Dec 2026, the checks of 7 and 8 Dec 2026
and the run of 13 Dec 2026 used Python 3.13.18, numpy 2.5.3, scipy 1.18.1 and matplotlib 3.11.2. Follow the numbered
steps in `code/README.md`; run Python with `-I -B` and keep the downloaded data in a folder of its own.
From release 1.0.3 on, `code/added_controls.py` writes `E1_rates_beside_comparators.csv` with 23 rows (as in
`outputs/2026-12-13-added-comparison/`); its other eight files are those of `outputs/2026-12-05-added-analyses/`.

## Not included
The blinded reader set (60 templates and its key) stays private until two readers have marked it.

## Use of AI tools
The code, analyses, figures and first draft were produced with an AI assistant (Claude, Anthropic) under the
author's direction; the article's Acknowledgements give the details.

## Releases
- 1.0.3 (code of 13 Dec 2026, released on 18 Dec 2026): one comparison added to the rates beside published rates
  (Table 4 of the article): the pseudo-delta ended at a fixed slope of 8 mV/s against 1 of 27, the lower of the two
  counts that fit the published specificity of Berruezo et al.; until then only the higher count, 2 of 27, was
  compared for that rule (one added line in `code/added_controls.py`, `outputs/2026-12-13-added-comparison/`, plan
  addendum of 13 Dec 2026). No number of release 1.0.2 changed.
  Archive: https://doi.org/10.5281/zenodo.25376929.
- 1.0.2 (8 Dec 2026): a post hoc check after a follow-up of the outside audit: the order of the package's two QRS
  ends, and the Daniels maximum deflection index with the later of the two (`code/posthoc_qrs_end_order_2026_12_08.py`,
  `outputs/2026-12-08-post-hoc/`, plan addendum of 8 Dec 2026). No number of release 1.0.1 changed.
  Archive: https://doi.org/10.5281/zenodo.24969791.
- 1.0.1 (7 Dec 2026): post hoc checks after an outside audit of the draft (`code/posthoc_2026_12_07.py`,
  `code/posthoc_qrs_end_choice_2026_12_07.py`, `outputs/2026-12-07-post-hoc/`, plan addendum of 7 Dec 2026); the
  author's marks of 19 Oct 2026, which `code/added_controls.py` needs and release 1.0.0 lacked
  (`inputs/reader-marks-2026-10-19/`); one label corrected in Figure 1 (`code/figures_reframed.py`) and one sentence
  in the graphical abstract (`code/graphical_abstract.py`). No number of release 1.0.0 changed.
  Archive: https://doi.org/10.5281/zenodo.24953583.
- 1.0.0 (7 Dec 2026): first release. Archive: https://doi.org/10.5281/zenodo.24925460.

## Licence
Code: MIT (see `LICENSE`). Plan, outputs and documents: CC BY 4.0. The ECG data keep their CC0 waiver.

## Citation
Please cite the article and this archive. Every release is archived at Zenodo; all versions:
https://doi.org/10.5281/zenodo.24925459. Release 1.0.3: https://doi.org/10.5281/zenodo.25376929. Release 1.0.2:
https://doi.org/10.5281/zenodo.24969791. Release 1.0.1: https://doi.org/10.5281/zenodo.24953583. Release 1.0.0:
https://doi.org/10.5281/zenodo.24925460. See `CITATION.cff`.

Repository: https://github.com/alex23951/Paper
