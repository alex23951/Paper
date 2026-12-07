# Graphical abstract (draft, 6 Dec 2026; third panel's sentence corrected 7 Dec 2026)

Landscape graphical abstract for Europace, made on Alex's "yes" (6 Dec 2026, 01:25 UTC). Europace's author page (read
6 Dec 2026) asks for a landscape graphical abstract that summarises the focus and findings, sent for peer review as a
separate file named like graphical_abstract.tiff, with figures at 300-500 dpi. Authors are encouraged to send rough
drafts; the ESC may have it redrawn by a medical illustrator at its own cost.

## Files
- graphical_abstract.tiff: for submission (500 dpi, 6666 x 3750 px, RGB, LZW).
- graphical_abstract.png: 300 dpi; in the Claude Doc after the "What's New?" box (first placed at doc rev 125;
  replaced by the 7 Dec version with the audit corrections).
- graphical_abstract.pdf: vector copy.
- values_used.csv: every count, rate and Wilson 95% CI drawn, with the output file it came from.

Made by code/analysis/zheng_paper/graphical_abstract.py (run step at the end of the code README):
`python3 -B graphical_abstract.py ANALYSIS_DIR ADDED_DIR OUT_DIR` with ANALYSIS_DIR =
amendment-2026-10-27-srs/outputs and ADDED_DIR = amendment-2026-12-05-controls. Nothing is recomputed: the values come
from E4_pseudo_delta_by_rule.csv, E4b_absolute_slope_levels.csv, E5_v1_pattern.csv and summary_added.json (E7) of the
added controls, and rates_by_group.csv, cohort.csv and summary.json of the main run.

## Content
- Design: open database (Zheng et al. 2020, one centre); 316 records passed quality checks; primary set 144
  (RVOT endocardium 128, aortomitral continuity 16) plus 120 pulmonary-cusp, 48 aortic-cusp and 4 summit origins;
  314 normally conducted beats as negative control; open code; blinded reader check pending.
- Finding 1: pseudo-delta >= 34 ms in the primary set and in normal beats under the 7 rules for its end (20/30/40% of
  the steepest precordial slope; 8/16/24/32 mV/s): 0% to 81.2%, main rule 61.8% vs 1.6% of normal beats.
- Finding 2: Daniels MDI >= 0.55 by site: 12.5% of the primary set, 52.1% of aortic-cusp origins, 4.5% of normal beats.
- Finding 3: IDT >= 85 ms and shortest RS >= 121 ms in the primary set by V1 pattern: 3.3% and 3.9% with an LBBB
  pattern, 8/15 and 7/15 with an RBBB pattern. Since 7 Dec 2026 the panel's sentence adds "(13 of those 15 from the
  aortomitral continuity)", because pattern and site cannot be separated in the primary set (outside audit of
  7 Dec, Alex's "Yes, all recommended"). The two counts are read from E5_v1_pattern.csv and listed in
  values_used.csv. Nothing else in the drawing changed: against the 6 Dec image, pixels differ only inside that
  sentence's last two lines (PNG columns 3006-3855, rows 711-802).
- Take-home: the paper's conclusion (no use without site-specific validation that states its measurement rules;
  sensitivity could not be assessed).

## Style and checks
Palette and font of figures.py: accent blue #2a78d6 (arrhythmias, filled markers), grey #52514e (normally conducted
beats, hollow markers), DejaVu Sans. The dataviz palette validator passes the blue (lightness, contrast); the grey
fails only the chroma floor, as a deliberate de-emphasis series that the hollow markers and the legend also identify.
Rendered and checked by eye (no clipped or overlapping text; value labels placed where they fit).

sha256 of the files as stored here (7 Dec 2026 version): png 9cd981f761846279ccf06969dd6bb42fbba4bdd605f5996f4b9fea92f275e377,
tiff 3f3e27776a8c788ba44a05da70de989b68def710e572054d27c131f50ed9cf96,
values_used.csv e4cc3f7a2d3f408dd36d623a75c126a8e417a0e78271b4a8ecf97d6a476e918f,
script c6b5d09eed514ac0eb34a57e98087edc75503b39883537315923f8275e3a5fb2 (the PDF's hash changes with each run because
it stores its creation date). The project folder adds a signed content-credentials block (C2PA, "Claude provided this
file") to PNG and TIFF files when they are stored, so their hashes differ from a fresh run of the script; the pixels
are identical (checked for both versions on 7 Dec 2026).

6 Dec 2026 version (in release 1.0.0 of the public repository): png ca0e5a1c4ade0e33382a623782dbb0b327c0fd6da415d440669a9b1b6b0e18e3,
tiff 496b88a9dedb7306061a365b7c884366c9fb1c8c5b45998c98e5d525d52c07c6,
values_used.csv e439b7133f7a4e540587154b3cac46fad94badee93a58b8b908af115b9ed12ba,
script ee4795cc35f079a1800aa94631fcd87655890cfe00b62a7dfec056daa8cd8dbf.
