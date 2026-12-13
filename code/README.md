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

## 7 Dec 2026: post hoc checks after an outside audit (descriptive; no stored number changes)
Plan: the section "Post hoc addendum, 7 Dec 2026" of notes/R/2026-10-26-zheng-paper/analysis-plan.md (P0-P2).
`python3 -I -B posthoc_2026_12_07.py DIAGNOSIS_JSON rerun/results.json captured ANALYSIS_DIR/per_record.csv OUT_DIR vendor_srsfix`
(DIAGNOSIS_JSON = the output of xlsx_to_json.py; ANALYSIS_DIR = amendment-2026-10-27-srs/outputs.) It writes the
records by side and sub-site label (P0), the primary-set rates without the RVOT records that have a blank sub-site
label (P1), and the two slopes that decide pseudo-delta >= 34 ms under the main rule, per record and by group (P2).
It asserts that the stored pseudo-delta and its call are reproduced for every record. Two runs gave identical files.
Outputs: notes/R/2026-10-26-zheng-paper/amendment-2026-12-07-posthoc (a few seconds).

P3 (same addendum, "Later the same day"): the four QRS-end candidates of 19 Oct 2026 against the author's marks.
`python3 -I -B posthoc_qrs_end_choice_2026_12_07.py READER_PER_BEAT_CSV STORED_SUMMARY_JSON OUT_DIR`
(READER_PER_BEAT_CSV = notes/A/2026-10-19-qrs-end/calibration/per_beat.csv, the same file added_controls.py reads for
E6; STORED_SUMMARY_JSON = summary.json beside it.) It recomputes the difference of each candidate's QRS end from the
reader's, asserts that every statistic equals the stored 19 Oct value, applies the choice rule fixed that day and
writes P3_qrs_end_candidates.csv and summary_qrs_end_choice.json. Two runs gave identical files.

Figures after the audit (7 Dec 2026). `figures_reframed.py` now shows the excluded record that the quality-control
step reports as "origin not labelled" as "left-sided, no sub-site label" in Figure 1; nothing else changed, and
Figures 3 and 4 come out pixel for pixel as on 5 Dec (script sha256 before 475f265a...1f30, after d93c3730...c1e4;
new Figure 1 in notes/R/2026-10-26-zheng-paper/amendment-2026-12-07-posthoc/figures/, the 5 Dec files unchanged in
amendment-2026-12-05-controls/figures/). `graphical_abstract.py` adds to the message of its third panel how many of
the RBBB-pattern records of the primary set come from the aortomitral continuity (13 of 15, read from the E5 output);
hashes in notes/R/2026-10-26-zheng-paper/graphical-abstract/README.md.

## 8 Dec 2026: post hoc check after the audit's follow-up (descriptive; no stored number changes)
Plan: the section "Post hoc addendum, 8 Dec 2026" of notes/R/2026-10-26-zheng-paper/analysis-plan.md (P4). The
result had been seen before the plan was written (reported by the audit's follow-up, reproduced in a scratch run).
`python3 -I -B posthoc_qrs_end_order_2026_12_08.py captured ANALYSIS_DIR/per_record.csv OUT_DIR vendor_srsfix`
(captured = the folder capture_inputs.py writes; ANALYSIS_DIR = amendment-2026-10-27-srs/outputs.) For every analysed
record it reports the package's two QRS ends (eight independent leads; V1-V6) and the Daniels MDI recomputed with the
later of the two, with counts by origin group and the group medians of QRS duration under both ends. It asserts that
the stored QRS durations, the stored Daniels MDI and its stored call are reproduced for every record. Two runs gave
identical files. Outputs: notes/R/2026-10-26-zheng-paper/amendment-2026-12-08-posthoc (a few seconds).
In the public repository from release 1.0.2 (the author kept the check on 8 Dec 2026).

## 13 Dec 2026: one comparison added to E1 (exploratory; no stored number changes)
Plan: the section "Post hoc addendum, 13 Dec 2026" of notes/R/2026-10-26-zheng-paper/analysis-plan.md. E1 of the plan
gives the pseudo-delta count of Berruezo 2004 as 1 of 27 or 2 of 27. `added_controls.py` compared the pseudo-delta
ended at the fixed slope of 8 mV/s (E4) only with 2 of 27. One line was added to its comparator list, so that
E1_rates_beside_comparators.csv has one more row (23 instead of 22): 0 of 144 against 1 of 27, a difference of -3.7
points (95 % interval -18.3 to 0.3). The result was known before the plan section was written.
The run step is the one of 5 Dec above. The other eight files the script writes are byte for byte those of
notes/R/2026-10-26-zheng-paper/amendment-2026-12-05-controls, which stays as it was written on 5 Dec; the new E1 file
is in notes/R/2026-10-26-zheng-paper/amendment-2026-12-13-comparison, with a README. No figure reads the new row.
In the public repository from release 1.0.3 (the author chose to add the comparison on 13 Dec 2026).
