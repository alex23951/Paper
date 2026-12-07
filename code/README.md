# Zheng 2020 criteria paper: analysis code (26 Oct 2026)

Reproduces every number in the paper draft "ECG criteria for an epicardial origin in outflow-tract ventricular
arrhythmias eliminated without epicardial ablation" (titled "Specificity of published epicardial-origin ECG criteria
in idiopathic outflow-tract ventricular arrhythmias" until 5 Dec 2026). Plan: notes/R/2026-10-26-zheng-paper/analysis-plan.md.

`vendor/` holds unmodified copies of ecg_depth_criteria 0.3.0, score_zheng.py and summarise_zheng.py.
Run Python with `-I -B` and keep the downloaded data in its own folder.

1. Download PVCVTRawECGData.zip and Diagnosis.xlsx from figshare collection 10.6084/m9.figshare.c.4668086.v2
   (MD5 27cb0edcb064929a448c13f6bb57a28f and 6c0e80cea5fcee687e437f3bff35d1c0); unzip the CSVs.
2. `python3 -I -B xlsx_to_json.py Diagnosis.xlsx diagnosis.json`
3. Score at three amplitude scales:
   `python3 -I -B run_vendor.py vendor/score_zheng.py RAW_DIR diagnosis.json rerun --fs 2000 --mv-per-unit 1e-4`
   and the same with `--mv-per-unit 5e-5` (rerun_u005) and `2e-4` (rerun_u02).
4. `python3 -I -B capture_inputs.py RAW_DIR rerun/results.json captured`
5. `python3 -I -B analyse.py rerun/results.json rerun_u005/results.json rerun_u02/results.json captured derivation.json out`
6. `python3 -I -B figures.py rerun/results.json captured out figs`

derivation.json holds the derivation-study comparators (Table 1 of the paper), with the source of each.
Outputs of the 26 Oct run: notes/R/2026-10-26-zheng-paper/outputs and figures.

## 27 Oct amendment: shortest RS (proposed; see the plan's amendments)
`vendor_srsfix/` is 0.3.0 with srs_fix.patch applied: the shortest RS ends at the deepest point of the whole
first S wave. Only that block changes. Run steps 3-6 with `--pkg vendor_srsfix` after `run_vendor.py`, and
give `vendor_srsfix` as the last argument of analyse.py. Then
`python3 -I -B compare_srs.py OLD/results.json NEW/results.json PREFIX` at each scale lists the records that
change and checks that nothing else does.
Outputs: notes/R/2026-10-26-zheng-paper/amendment-2026-10-27-srs.

## 5 Dec 2026 amendment: reframing and added controls (all exploratory)
Plan: the section "Amendment of 5 Dec 2026" of notes/R/2026-10-26-zheng-paper/analysis-plan.md (E1-E8, E4b).
A cloud rerun of steps 1-5 on 5 Dec (fresh figshare download, numpy 2.5.3, scipy 1.18.1, Python 3.13) gave all nine
output files byte-identical to amendment-2026-10-27-srs/outputs.
`python3 -I -B added_controls.py RAW_DIR rerun/results.json captured READER_PER_BEAT_CSV OUT_DIR vendor_srsfix`
(READER_PER_BEAT_CSV = notes/A/2026-10-19-qrs-end/calibration/per_beat.csv, the 40 records Alex read on 19 Oct).
It reads the stored main results, re-measures the captured segments with one thing changed at a time, and measures
the narrow beats of each strip as a negative control. It changes nothing in the main analysis.
Outputs: notes/R/2026-10-26-zheng-paper/amendment-2026-12-05-controls (about 30 s).

E6b (post hoc, see the plan's E6b addendum): the reader comparison split by site.
`python3 -I -B e6b_reader_by_site.py OUT_DIR/E6_reader_marks_per_record.csv OUT_DIR/E6b_reader_marks_by_site.csv`

Figures of the reframed draft: Figures 1 and 3 renamed ("Primary set" for "Endocardial"), Figure 4 new (pseudo-delta
>= 34 ms by the rule that ends it, with normally conducted beats and the hand-read published rates). Figure 2 is
still the one from figures.py, which stays as run on 26 Oct.
`python3 -B figures_reframed.py ANALYSIS_DIR ADDED_DIR FIG_DIR`
(ANALYSIS_DIR = amendment-2026-10-27-srs/outputs, ADDED_DIR = amendment-2026-12-05-controls; run with -B, not -I,
because it imports figures.py from its own folder for the style.)
Output: notes/R/2026-10-26-zheng-paper/amendment-2026-12-05-controls/figures.

## 5 Dec 2026: full rerun and port to ecg_depth_criteria 0.4.1
A clean rerun of every step above from a fresh figshare download (driver run_all.sh, kept with the report) gave all
19 output files byte-identical to the stored ones and every figure pixel-identical.
The scripts run unchanged on another package folder: give it to `run_vendor.py --pkg` and as the last argument of
analyse.py and added_controls.py. An absolute path works, for example the repository's own package folder
(`--pkg /path/to/ecg_depth_criteria`). capture_inputs.py always uses vendor/ (it only cuts the
segments and checks MDI, which is the same in both versions).
On 0.4.1 (repository commit 93c91742, 8 Nov 2026) the interval criteria, distributions, added controls and the
draft's figures are identical; only the q-wave criteria change, because 0.4.x reads a lead's first deflection with
the 40 ms window and CSE recognition step. The paper keeps 0.3.0 with srs_fix.patch, as its plan says.
Report, hashes and per-record changes: notes/R/2026-10-26-zheng-paper/rerun-and-port-2026-12-05/REPORT.md.

## 6 Dec 2026: graphical abstract (draft for Europace)
`python3 -B graphical_abstract.py ANALYSIS_DIR ADDED_DIR OUT_DIR` (same folders as figures_reframed.py; run with -B,
not -I, because it imports figures.py for the style). Every count, rate and Wilson CI is read from the stored outputs;
nothing is recomputed. Writes graphical_abstract.png (300 dpi), .pdf, .tiff (500 dpi, LZW) and values_used.csv.
Output: notes/R/2026-10-26-zheng-paper/graphical-abstract.
