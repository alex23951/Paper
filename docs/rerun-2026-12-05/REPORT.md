# Zheng paper: independent rerun and port to ecg_depth_criteria 0.4.1 (5 Dec 2026)

Run in the cloud on 5 Dec 2026, 21:12-21:16 UTC, by a separate Claude session (thread "Advance the Zheng
real-ECG paper"), asked for by Alex ("both", 21:08 UTC). Nothing was retuned. The paper's numbers stay on the
package its plan names (0.3.0 with the shortest-RS patch, adopted 28 Oct).

## Result in two lines
1. **The rerun reproduces every output.** A fresh figshare download and a fresh copy of the code, run from the
   README steps, gave all 9 main output files and all 10 added-control files byte-identical to the stored ones,
   and all 7 figures pixel-identical (PNG files differ only in compression; PDFs carry dates).
2. **The port runs without code changes, and only the q-wave criteria move.** On 0.4.1 every interval criterion,
   distribution, cut-off, correlation, the cohort, the added controls E1-E8 and Figures 1, 3 and 4 of the draft
   are identical. The secondary q-wave criteria fall: q in lead I in the primary set 43/144 (29.9%) -> 32/144
   (22.2%), Vallès four-step 52/144 (36.1%) -> 45/144 (31.2%), Piers Q-I 42/143 (29.4%) -> 31/143 (21.7%).

## What was run
- Data: PVCVTRawECGData.zip (227,111,286 B, MD5 27cb0edcb064929a448c13f6bb57a28f) and Diagnosis.xlsx
  (17,353 B, MD5 6c0e80cea5fcee687e437f3bff35d1c0), downloaded again from figshare (articles 9249308 and 9248786)
  through its public API; both MD5s match the plan.
- Code: a fresh copy of code/analysis/zheng_paper (hashes in code_sha256.txt), driver run_all.sh (this folder).
  Every README step ran: xlsx_to_json, scoring at 1e-4, 5e-5 and 2e-4 mV per unit, capture_inputs, analyse,
  added_controls, e6b_reader_by_site, figures_reframed and the 26 Oct figures.py. Python 3.13.18, numpy 2.5.3,
  scipy 1.18.1, matplotlib 3.11.2. Exit 0.
- Port: the same steps with the package folder set to a copy of ecg_depth_criteria 0.4.1 from the public GitHub
  repository (alex23951/vt-exit-depth, commit 93c91742, 8 Nov 2026, code/ecg_depth_criteria; file hashes in
  pkg041_source_sha256.txt). Its own tests pass (78 of 78, pytest 9.1.1). The scripts take the package folder as
  an argument (run_vendor.py --pkg, the last argument of analyse.py and added_controls.py), so no script changed.
- Hashes of every output, both comparisons: sha256_outputs.txt.

## The port's differences
- Unchanged: cohort.csv, cutoff_for_95pct_specificity.csv, distributions.csv, spearman_qrs.csv, E1-E8 and
  per_record_added.csv, Figures 1, 3 and 4 of the reframed draft, and the 26 Oct Figures 1-3.
- Changed: per_record.csv (5 q-wave columns), rates_by_group.csv, sensitivity.csv, derivation_comparison.csv
  (q-wave rows only), summary.json and summary_added.json (they record the package and its new settings), and the
  26 Oct forest plot (fig4_forest, not used in the reframed draft; it has q-wave rows).
- Records that change at the main scale (316 QC-passed): q in lead I 26 (25 lose it, 1 gains it), Piers Q-I 26,
  four-step 13 (all lose), no inferior q 1, Piers absence of inferior Q (piers_abs_q_inf) 1. Every record: changed_criteria_by_record.csv
  (all three scales, and the LV summit keys the paper does not evaluate). Every changed rate row, both versions:
  changed_rate_rows.csv.

| Criterion (primary set) | 0.3.0 + shortest-RS patch (paper) | 0.4.1 |
| --- | --- | --- |
| q in lead I (Vallès) | 43/144, 29.9% (23.0-37.8) | 32/144, 22.2% (16.2-29.7) |
| Four-step algorithm (Vallès) | 52/144, 36.1% (28.7-44.2) | 45/144, 31.2% (24.2-39.2) |
| Q-I, inferior axis (Piers) | 42/143, 29.4% (22.5-37.3) | 31/143, 21.7% (15.7-29.1) |
| No inferior q (Vallès) | unchanged | unchanged |

Other groups move the same way (all 312 non-summit records: q in lead I 89 -> 65, four-step 123 -> 110,
Piers Q-I 88 -> 64, no inferior q 308 -> 307).

## Why the q-wave criteria move
The two versions read a lead's first deflection differently. 0.3.0 takes the sign of the lead's first wave of
at least 50 µV, wherever in the QRS it starts. 0.4.x (the "40 ms window, CSE primary" q rule of mid-October,
built for the v5.1 model) first finds the earliest excursion of at least 20 µV (or 5 baseline-noise SDs,
capped at 50 µV) lasting 6 ms; it sets the polarity only if it starts within 40 ms of the visible QRS onset and
grows to 50 µV before reversing, otherwise the lead has neither q nor initial r. Of the 25 records that lose q in
lead I, 13 have a small initial positive excursion first (in 2 it grows into an initial r), and 12 have their first negative wave starting
40.5-72 ms after the visible onset. One record gains a q (a negative wave from 31 ms that 0.3.0 did not take
first).
Both readings are defensible. The papers define a q wave only as an initial negative deflection, sometimes after a
short isoelectric segment; the 40 ms window and the recognition limits are this project's choices (package README,
"Changes in 0.4.0" and the definitions table). So this is one more measurement-definition dependence of the kind
the paper reports. It was not used to choose anything.

## Not done here
- The port is not in the repository: commits are local on the PC and the PC is out of scope for this thread.
  To add it there: copy code/analysis/zheng_paper into the repo (for example analysis/zheng_paper/) and pass the
  repo's package folder as an absolute path (`run_vendor.py --pkg /path/to/ecg_depth_criteria`,
  and the same path as the last argument of analyse.py and added_controls.py). First check that the PC's
  code/ecg_depth_criteria matches pkg041_source_sha256.txt; a later local version may differ from this copy.
- capture_inputs.py always imports the vendored 0.3.0 (it cuts the raw segments and checks MDI). Its output was
  byte-identical in both runs, because MDI does not change between the versions.
- The rerun was done by the AI assistant, not by a person. It used a fresh data download and a fresh copy of the
  code in a clean environment, so it checks reproducibility, not whether the code is right.
