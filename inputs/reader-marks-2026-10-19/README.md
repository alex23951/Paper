# Reader marks of 19 Oct 2026 (40 templates)

`per_beat.csv` holds the author's blinded marks of the QRS onset and of the latest QRS end on 40 PVC templates of the
open database, beside the automatic marks. The 40 records were drawn at random (seed 20261019), 20 from records
labelled LVOT and 20 from records labelled RVOT. The file is the READER_PER_BEAT_CSV input of
`code/added_controls.py` (analysis E6 of the plan) and of `code/posthoc_qrs_end_choice_2026_12_07.py` (post hoc
check P3). `summary.json` is the summary computed on 19 Oct 2026. Release 1.0.0 lacked both files.

## What the marks were first made for
The reading of 19 Oct 2026 was made to choose the rule that ends the QRS in the measurement package, among four
candidates fixed before the reading:

- C1, the rule already in use: the QRS ends where the combined slope of the leads falls below 10 % of its peak
  and stays down;
- C2 and C3: the same rule at 5 % and at 2.5 %;
- C4: each lead by its own slope (below 10 % of its own peak slope); the latest lead ends the QRS.

The candidate with the smallest median absolute difference from the reader's QRS end was to be kept, and a tie
within 1 ms went to the earlier candidate. C1 had the smallest difference (5.0 ms, against 12.75 ms for C2,
20.75 ms for C3 and 12.75 ms for C4) and was kept, so no measurement changed. The marks are therefore not an
independent check of the automatic QRS end. No onset rule was chosen on them. The reader saw no origin label and no
automatic mark. `code/posthoc_qrs_end_choice_2026_12_07.py` recomputes these figures from `per_beat.csv` and checks
them against `summary.json`.

## Columns of per_beat.csv
Times are in ms on the time axis of the template that the reading page showed.

- `beat`: number of the template on the reading page; `record`: record ID in the database; `origin`: label of the
  record (LVOT or RVOT), not shown to the reader.
- `C1_any`, `C2_any`, `C3_any`, `C4_any`: QRS end under each candidate, latest in any lead. `C1_pre` to `C4_pre`:
  the same from the precordial leads only. `C4_latest_lead`: the lead that ended the QRS under C4.
- `check_C1_any`, `check_C1_pre`: whether the C1 value computed that day equalled the stored output of the package.
- `pkg_onset`: automatic QRS onset. `unreadable`: template the reader could not mark (none).
- `reader_onset`, `reader_end`: the reader's marks.

The reading page of that day also held material that is not part of this article; it is not included here.
