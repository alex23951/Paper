# Added comparison of 13 Dec 2026: fixed slope of 8 mV/s against 1 of 27 (release 1.0.3)

`E1_rates_beside_comparators.csv` is the comparison file as `code/added_controls.py` writes it from release 1.0.3 on
(23 rows). It is the file of 5 Dec 2026 (`outputs/2026-12-05-added-analyses/E1_rates_beside_comparators.csv`, 22 rows,
kept and not changed) with one more row, the sixth:

    "Pseudo-delta >= 34 ms (absolute-slope end, E4)",0,144,0.0,0.0,2.6,"Berruezo 2004, 27 endocardially ablated VTs",1,27,3.7,0.7,18.3,reconstructed from 95 %; lower of two possible counts,-3.7,-18.3,0.3

Why: E1 of the analysis plan gives the pseudo-delta count of Berruezo 2004 as 1 of 27 or 2 of 27, because a
specificity of 95 % fits both. The script compared the main rule with both counts, but the pseudo-delta ended at the
fixed slope of 8 mV/s only with 2 of 27. The final check of the draft found this on 13 Dec 2026, and the author chose
to add the missing comparison. Plan: the section "Post hoc addendum, 13 Dec 2026" of `plan/analysis-plan.md`. The
comparison is exploratory, like all of E1, and its result was known before the plan section was written.

What the row says: 0 of 144 here against 1 of 27 (3.7 %, Wilson 95 % interval 0.7 to 18.3), a difference of -3.7
percentage points (Newcombe 95 % interval -18.3 to 0.3). The stored row for 2 of 27 gives -7.4 (-23.4 to -1.5).

Run of 13 Dec 2026, 21:47 to 21:48 UTC (Python 3.13.18, numpy 2.5.3, scipy 1.18.1; raw data and intermediate files
of the 5 Dec rerun), with the step of `code/README.md`:
`python3 -I -B added_controls.py RAW_DIR rerun/results.json captured READER_PER_BEAT_CSV OUT_DIR vendor_srsfix`
- Eight of the nine files the script writes were byte for byte those of `outputs/2026-12-05-added-analyses/`
  (E2_E3_E8_rates.csv, E4_pseudo_delta_by_rule.csv, E4b_absolute_slope_levels.csv, E5_v1_pattern.csv,
  E6_reader_marks_per_record.csv, E7_narrow_beats_per_record.csv, per_record_added.csv, summary_added.json). They are
  not copied here.
- E1_rates_beside_comparators.csv differed from the 5 Dec file by the one added row and nowhere else.
- A separate recomputation of the Wilson and Newcombe intervals, without this code, gave the same numbers.

Used in the article: Table 4, row "Pseudo-delta >= 34 ms, fixed slope of 8 mV/s", sample of Berruezo ("1 or 2 of 27").
No figure reads this row: Figure 4 reads only the main-rule rows of E1, and the graphical abstract does not read E1.
