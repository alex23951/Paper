# Analysis plan: epicardial-origin ECG criteria in the Zheng 2020 outflow-tract database (fixed 26 Oct 2026, 11:31 UTC)

Written before any analysis below was run, except those marked **seen**. This plan is not a pre-registration:
descriptive rates were computed on 4 Oct 2026 (notes/R/2026-10-04-zheng-scoring.md) and the Daniels
rapid-onset sweep on 13 Oct (notes/R/2026-10-13-daniels-onset/results.md). The paper says so.

## Data and pipeline (unchanged from 4 Oct)
- Zheng J et al., Sci Data 2020;7:98; figshare collection 10.6084/m9.figshare.c.4668086.v2; raw CSVs
  (md5 27cb0edc…a28f) and Diagnosis.xlsx (md5 6c0e80ce…5d1c0).
- code/analysis/score_zheng.py with ecg_depth_criteria 0.3.0 defaults, 2000 Hz, 0.1 µV per unit
  (inferred), QC rule of 4 Oct: 316 of 334 pass. Rerun on 26 Oct gave byte-identical per_record.csv
  and by_group.csv.

## Reference standard and groups (as 4 Oct)
Site of successful ablation as labelled by the dataset. Endocardial (primary negatives): RVOT anterior
septal, posterior septal, free wall and other or blank sublocation, plus AMC. Pulmonary cusps (LC, RC, AC)
and aortic cusps (LCC, RCC, LCC-RCC commissure) are reported separately; they were ablated from inside the
great arteries, not through the pericardium. LV summit (4 after QC): descriptive only. The single
unlabelled record is excluded.

## Criteria
- Primary (interval criteria; calls barely change with the amplitude unit): Berruezo pseudo-delta ≥ 34 ms,
  intrinsicoid deflection time (IDT) in V2 ≥ 85 ms, shortest RS ≥ 121 ms; Daniels MDI ≥ 0.55; Vallès
  revised MDI ≥ 0.45 and IDT ≥ 90 ms.
- Secondary (depend on wave amplitudes, so on the inferred unit): Vallès q in lead I, no inferior q, 4-step;
  Piers Q-I (inferior-axis beats) and Q-INF (superior-axis beats); Prisco initial rate < 4.5 mV/s and
  average rate < 6.0 mV/s.
- Not evaluated: LV summit criteria (Yamada 2010, Santangeli 2015, Jauregui 2012; they apply only within
  summit arrhythmias, n = 4) and Bazan 2006/2007 region rules (region-specific; Bazan 2006 found no RVOT rule).

## Outcomes and statistics
1. Primary: per criterion, the proportion of endocardial origins called epicardial (false-positive rate,
   1 − specificity), Wilson 95% CI. **Point estimates seen 4 Oct.**
2. Comparison with the derivation study: the derivation false-positive count among its own negatives,
   from the source paper. Two-sided Fisher's exact test when counts are recoverable; otherwise an exact
   binomial test against the published specificity taken as fixed. Holm correction across the 6 primary
   criteria. Report both rates with Wilson CIs.
3. Secondary groups: the same rates in pulmonary cusps, aortic cusps, and all 312 non-summit records.
   **Point estimates for the cusp groups seen 4 Oct.**
4. Distributions of pseudo-delta, IDT, shortest RS, MDI (both) and QRS duration by origin group, with the
   published cut-offs drawn; Kruskal-Wallis across the four non-summit groups.
5. The cut-off each interval or index would need for 95% specificity in endocardial origins (the 95th
   centile; percentile bootstrap 95% CI, 2000 resamples, seed 20261026). Descriptive only: this set has no
   epicardial cases, so no new cut-off is proposed.
6. Within endocardial origins, Spearman correlation of each interval with QRS duration (any lead).

## Sensitivity analyses (each recomputes outcome 1, and 3 for all non-summit)
- S1 Drop the 17 single-beat templates.
- S2 Drop the records whose detected onset sits at the baseline-window end (89).
- S3 Amplitude scale 0.05 and 0.2 µV per unit (full rerun of score_zheng.py). **Agreement counts seen 4 Oct.**
- S4 Daniels MDI with the rapid-deflection onset frozen on 13 Oct (S = 0.008 mV/ms, 4 ms smoothing, 5 ms
  sustain). **RVOT median seen 13 Oct; false-positive rates not computed.**
- S5 IDT to the largest positive wave in V2 (Settings r_peak = "largest").
- S6 Vallès inferior q read as "any inferior lead" (evaluate valles_inferior = "any").
- S7 PVC records only (Type = PVC).
- S8 Pseudo-delta end at 20% and 40% of the steepest precordial slope (default 30%).
S5, S6 and S8 re-measure the captured segments with the same baseline windows; only the named setting changes.

## Planned if readers are available
Two readers blinded to origin and to the automatic marks set QRS onset, end of the pseudo-delta, V2 R peak
and QRS offset on 60 templates (15 per non-summit group, random, seed 20261026). Report automatic-minus-reader
differences (Bland-Altman) and how many criterion calls change with the reader marks.

## Amendments (each made before the analysis it changes was run)
- 26 Oct 2026 13:58 UTC. S6 also scores the stand-alone Vallès "no inferior q" criterion strictly (epicardial only when no
  inferior lead starts with a q; `not inferior_q_any`). Reason: the source check found the paper's wording open to this
  reading. The main analysis keeps the package default.
- 26 Oct 2026 14:02 UTC. Added Figure 1 (flow of records); the old Figures 2-4 keep their numbers.
- Derivation comparators are in code/analysis/zheng_paper/derivation.json with the source of each (Table 1 of the paper).

## Amendments made after a result they change was seen
- 27 Oct 2026, proposed 21:40 UTC. **ADOPTED by Alex 28 Oct 2026 07:47:57 UTC ("Adopt as primary").** Shortest RS ends at the deepest point
  of the whole first S wave.
  - Error: ecg_depth_criteria 0.3.0 ended the shortest RS at the nadir of the first negative *piece* after the
    first R wave. A notch that returns inside ±0.05 mV (the wave threshold) splits an S wave into pieces, so a
    notched S wave was timed at its first lobe. Berruezo 2004 defines the interval as running "to the nadir of
    the first S wave in any precordial lead". The package already treats such pieces as one wave for the S
    amplitude and the V2 R wave.
  - Found by an external code review that Alex uploaded on 27 Oct (21:13 UTC). The audit review thread confirmed
    it and reran the primary scale with the fix before this amendment was written. So, unlike the amendments
    above, this one follows a seen result: at the primary scale 4 of 334 records change, and endocardial
    shortest RS ≥ 121 ms goes from 11/144 to 12/144.
  - Change: the main analysis, S1-S8 and every table and figure use code/analysis/zheng_paper/vendor_srsfix
    (0.3.0 plus srs_fix.patch; only the shortest-RS block changes). vendor/ stays unmodified. The paper reports
    the 0.3.0 values beside the corrected ones (Supplement), so both readings are on record.
  - Checks: both copies were rerun at all three scales. The unmodified rerun is byte-identical to the 26 Oct
    results and outputs. Between the two copies only srs_ms, srs_lead, srs_index and berruezo_srs_ge_121 differ
    (compare_srs.py). The patched copy passes the audit's notched-S test, which the unmodified copy fails, and
    the package's other 63 tests (the version-string test aside).
  - Effect: 4 / 1 / 6 records change at 0.1 / 0.05 / 0.2 µV per unit, and one call changes at the primary scale
    only (953509, RVOT, 112.0 to 122.0 ms). Endocardial 7.6% to 8.3% (95% CI 4.8-14.0), RVOT 2.3% to 3.1%,
    all non-summit 8.3% to 8.7%; Fisher p against Berruezo's 4/27 goes from 0.26 to 0.29 (Holm 0.52 to 0.57).
    S1 and S7 rise by one record; S2, S3 and every other criterion are unchanged.
  - Not changed: two of the four corrected values sit after an initial r only just over the 0.05 mV wave
    threshold (0.056 and 0.058 mV), which decides whether a lead has an RS at all. The threshold stays as it is.
  - Files: notes/R/2026-10-26-zheng-paper/amendment-2026-10-27-srs/ (outputs, figures 3-4, compare/, and a
    plot of the four primary-scale records).

## Amendment of 5 Dec 2026, 17:58 UTC: reframing and added controls (written before any analysis below was run)

Status: every analysis in this section was added after the results of 4 Oct, 26 Oct and 27 Oct were seen, and after
the full audit of 13-16 Nov (area report A9) had recomputed some of them (its shift table, its Fisher tests and its
risk differences). All of it is exploratory and is labelled so in the paper. No criterion cut-off, no measuring
setting of the main analysis and no QC rule changes. Basis: Alex's answer "5 yes" of 16 Nov 2026 (reader check with
one colleague, and reframing without p values against derivation rates; record entry D64) and the audit's step 6.
Before this text was written the stored pipeline was rerun in the cloud on a fresh figshare download (MD5s match):
all nine output files are byte-identical to amendment-2026-10-27-srs/outputs.

### What changes in the reporting
- The paper's question becomes: how often does each published criterion fire in outflow-tract arrhythmias that were
  cured without epicardial or coronary-venous access. "Endocardial origin" is no longer claimed for the 144.
- Outcome 2 of the plan (tests against the derivation rate, Holm) is no longer reported in the paper. The tests
  treat a published percentage as an exact rate, and the comparisons were predictable from the source papers' own
  scope statements. The tests as run stay in the outputs (derivation_comparison.csv) and the paper says so.
- In their place (E1): each rate with its Wilson 95 % interval beside the comparator's rate with its Wilson interval,
  and the risk difference with a Newcombe hybrid-score 95 % interval (Newcombe 1998, method 10). No p values.
- Vallès MDI >= 0.45 stays in the tables but is named for what it is: a revised cut-off that Vallès 2010 examined
  and did not recommend as a stand-alone criterion. It is not counted among "criteria that failed".
- Daniels MDI is printed from both onsets side by side in the main table: the package onset (the plan's primary) and
  the rapid-deflection onset of 13 Oct (S4; Daniels's own wording). The plan's primary is not changed.

### E1 Comparators (counts as printed, or reconstructed from a printed percentage and group size; each marked)
- Derivation: Berruezo 2004, 27 endocardially ablated VTs: pseudo-delta 1/27 or 2/27 (95 %; both given), IDT 2/27 or
  3/27 (90 %; both given), shortest RS 4/27 (85 %). Daniels 2006: 1 false positive at 98.7 %, so 1 of 75 to 79 (1/77
  used). Vallès 2010, 67 endocardial pace maps: MDI >= 0.45 17/67 (75 %), IDT >= 90 ms 14/67 (79 %).
- Vallès 2010's own re-test of the original cut-offs in the same 67 pace maps: pseudo-delta >= 34 ms 25/67 (63 %),
  shortest RS >= 121 ms 29/67 (57 %), IDT >= 85 ms 20/67 (70 %), MDI >= 0.55 7/67 or 8/67 (89 %; both given).
- Human-read spontaneous PVCs: Hamon 2016, 82 endocardial PVCs (Table 2, read from the PDF on 5 Dec): pseudo-delta
  >= 34 ms 10/82 (87.8 %), MDI >= 0.55 8/82 (90.2 %); IDT >= 85 ms 19 % and shortest RS >= 121 ms 2.6 % as printed
  percentages only (their denominators are not given per group). Chang 2020, 102 outflow-tract PVCs ablated away
  from the distal great cardiac vein, read at 25 mm/s: MDI >= 0.55 31/102 (69.6 %).
- Ye 2022 is quoted as means only (no counts at the cut-offs).

### E2 Fiducial shifts (all six primary criteria, re-measured from the captured segments)
Onset 5 ms and 10 ms later than detected; both QRS ends 10 ms later than detected; onset 10 ms later with both ends
10 ms later. Baseline windows unchanged.

### E3 Onset a reader can see (line (a) of record entry D82, which names the 316 real records)
Each of the 12 leads minus its baseline (the package's window), 2 ms moving average. Onset = first sample at or
after the end of the baseline window from which one lead stays at least 50 µV from its baseline for 6 ms. The
search starts at the baseline-window end, not at the segment start, because a PVC template can sit on the preceding
T wave. All six primary criteria are re-measured from this onset (QRS ends as detected).

### E4 Pseudo-delta end at an absolute slope
Berruezo 2004 gives no operational definition of "the earliest fast deflection in any precordial lead". The main
analysis ends the pseudo-delta where a precordial slope first reaches 30 % of the steepest precordial slope of that
beat (S8: 20 % and 40 %). E4 ends it at the first sample, at or after the onset and before the precordial QRS end,
from which the absolute slope of one precordial lead stays at or above 0.008 mV/ms for 5 ms (4 ms moving average).
These are the constants and the code of rapid_onset.py, frozen on 13 Oct for Daniels's "rapid deflection" and not
changed here; only the leads (V1-V6) and the use differ. Reported from the detected onset and from the E3 onset.
No such sample: counted as undefined. Disclosure: the 0.008 mV/ms level was set on 13 Oct on these same records so
that the RVOT MDI fell inside Daniels's interval; it was not set on any pseudo-delta value, and no pseudo-delta
under this rule had been computed when this text was written.

### E5 V1 pattern
The package's own flag `rbbb_like` (net QRS amplitude in V1 above zero; the Piers 2014 rule as coded in 0.3.0).
The six primary criteria by pattern, in the 144 and in all non-summit records. Berruezo's criteria were derived in
RBBB-pattern VTs, so the RBBB-pattern rows are the on-label ones.

### E6 Reader marks that already exist
On 19 Oct Alex marked QRS onset and the latest QRS end on 40 templates (20 LVOT, 20 RVOT; drawn with seed 20261019;
no origin label and no automatic mark shown; protocol notes/A/2026-10-19-qrs-end/PREREG.md, fixed before reading).
Each of the 40 is re-measured with the reader's onset and the reader's end (both QRS ends set to the reader's end).
Reported: paired differences of each interval, and how many of the six calls change, in the 40 and in those of the
40 that belong to the 144. One reader, who is the author, and no mark for the end of the pseudo-delta: this does
not replace the planned two-reader check.

### E7 Negative control on normally conducted beats
For every QC-pass record whose narrowest beat group has at least 2 beats and is not the PVC group, a template of
that group is built and measured exactly as the PVC template (same alignment, rough onset, baseline window, segment
rule and package settings). Kept: templates with a QRS duration (any lead) under 120 ms. Reported: the number kept,
pseudo-delta under the main rule, at 20 % and 40 %, and under E4, with the share at or above 34 ms; the other five
primary criteria as rates. Reading fixed now: a normally conducted beat is activated through the His-Purkinje
system, so a pseudo-delta of 34 ms or more is not expected in it; the share found is a property of the measuring
rule, and it is reported whatever it is.

### E8 Upper QRS bound
Outcome 1 with records whose QRS duration (any lead) exceeds 200 ms dropped (the end of the QRS can run into the T
wave there; 14 Oct audit, F3).

Code: code/analysis/zheng_paper/added_controls.py. Outputs: notes/R/2026-10-26-zheng-paper/amendment-2026-12-05-controls/.

### E4b Addendum, 5 Dec 2026, 18:02 UTC (written after E1-E8 were run and seen, before E4b was run)
E4 gave a pseudo-delta of 34 ms or more in 0 of 144 records, against 89 of 144 under the main rule. The frozen
level of 0.008 mV/ms (8 mV/s, a deflection of about 39 degrees at 100 mm/s and 10 mm/mV) may be lower than what a
reader calls fast. E4b repeats E4 at two, three and four times that level (0.016, 0.024 and 0.032 mV/ms), with the
same smoothing and 5 ms rule, from the detected onset, in the PVC templates and in the normally conducted beats of
E7. All four levels are reported; none is chosen, and none is fitted to a published rate. The reader check decides
which reading of "fast deflection" matches a human reader.

### E6b Addendum, 5 Dec 2026, 18:19 UTC (post hoc: written after E6 was run and seen, and after a first look at the split itself)
The published QRS duration of aortomitral-continuity arrhythmias (169 +/- 19 ms, Yamada 2016, measured from the
earliest onset to the latest offset in any lead, as here) is longer than ours (140 +/- 15 ms). To see whether the
automatic QRS end is early at the aortic root, the per-record reader differences of E6 are split by site: aortic
root (aortic cusps + AMC) against RVOT endocardium + pulmonary cusps (the one LV summit record is in neither).
Reported: the differences of onset and QRS end, the mean QRS duration from either set of marks, and the six
primary calls from either set of marks. This split was not planned and is labelled post hoc wherever it is used.
Code: code/analysis/zheng_paper/e6b_reader_by_site.py. Output: amendment-2026-12-05-controls/E6b_reader_marks_by_site.csv.

### Figures addendum, 5 Dec 2026, 18:46 UTC (written after every result above had been seen)
The 26 Oct plan fixed four figures. Figure 4 there (each criterion's rate in the primary set against the derivation
study's rate, worded as false-positive rates) no longer fits the reporting of this amendment, and Table 4 now gives
those comparisons with every comparator. It is replaced by a figure of pseudo-delta >= 34 ms under the seven rules
for its end (S8, E4, E4b), in the primary set and in the normally conducted beats of E7, beside the hand-read rates
of E1. Figures 1 and 3 change only the group name ("Primary set" for "Endocardial"); Figure 2 is unchanged. No value
is recomputed for the figures. Code: code/analysis/zheng_paper/figures_reframed.py. Output:
amendment-2026-12-05-controls/figures.

## Post hoc addendum, 5 Dec 2026, 22:25 UTC: package version 0.4.1
Added after its result had been seen. The cloud port run of 21:14-21:16 UTC scored every record with
ecg_depth_criteria 0.4.1 (public repository commit 93c91742, 8 Nov 2026) through the unchanged scripts. Only the
q-wave criteria changed. Alex chose to report it ("Add as a post hoc line", decision card, 22:23:57 UTC). It is post
hoc, replaces nothing, and the paper's numbers stay on 0.3.0 with srs_fix.patch. Reported as one short paragraph
under Results, "Other sensitivity analyses", and the last row of Table S2 (labelled post hoc). Report, hashes and
per-record changes: rerun-and-port-2026-12-05/REPORT.md.

## Post hoc addendum, 7 Dec 2026, 18:30 UTC: wording corrections and two descriptive checks after an outside audit
Added after every result had been seen. An outside AI audit of the draft (doc rev 240) and of the public repository
raised points that Alex chose to have applied ("Yes, all recommended", decision card, 18:16:39 UTC). No stored number
changes; the main analysis and E1-E8 are untouched, and nothing below is a new criterion or cut-off.

Wording corrections (no analysis):
- (a) The record excluded as "origin not labelled" is a left-sided record without a sub-site label (ID 1015313). The
  labels hold 77 left-sided and 257 right-sided records; 40 have no sub-site label (39 right, 1 left). Quality control
  therefore removed 9 of the 77 left-sided records (8 of the 76 with a sub-site label) and 9 of the 257 right-sided
  ones. The draft's "8 of the 76 records labelled left-sided" is corrected. Figure 1 is not redrawn; its box "origin
  not labelled: 1" is explained in the legend.
- (b) V1 pattern and site cannot be separated: the 15 RBBB-pattern beats of the primary set are 13 AMC and 2 RVOT
  records, and 32 of the 36 RBBB-pattern non-summit records are AMC or aortic-cusp records, which hold every positive
  IDT and shortest-RS call of that pattern (E5 output). Said in the abstract, Discussion and Conclusions.
- (c) The Discussion sentence "The slow start itself is real" is withdrawn. E7 shows that the main rule rarely fires
  in normally conducted beats; it does not show that the slow start is physiological, and with the reader's onset
  marks 8 of 40 calls changed (4 each way; E6).
- (d) The 40 templates of E6 had first been read on 19 Oct 2026 to choose the package's QRS-end rule among four
  candidates fixed beforehand (notes/A/2026-10-19-qrs-end/PREREG.md and RESULT.md; the rule already in use agreed
  best with the marks and was kept). They are not an independent check of the automatic QRS end; the paper says so.

Descriptive checks (post hoc, labelled so wherever used):
- P0: records by labelled side, with and without a sub-site label, and their quality-control status (behind (a)).
- P1: the primary-set rates recounted from the stored per_record.csv without the 37 analysed RVOT records that have a
  blank sub-site label.
- P2: for each analysed record, the steepest precordial slope in the QRS (the denominator of the main pseudo-delta
  rule) and the largest precordial slope in the first 34 ms after the onset, from the captured segments with the
  unchanged package, with medians by origin group. Under the main rule, pseudo-delta >= 34 ms is the same statement as
  "the early slope stays below 30 % of the steepest slope"; the script asserts this, and the stored pseudo-delta, for
  every record. The audit proposed these two quantities after computing them itself; they are reported as a reading
  of the main rule.
Code: code/analysis/zheng_paper/posthoc_2026_12_07.py. Outputs: amendment-2026-12-07-posthoc/ (P0_records_by_side.csv,
P1_blank_subsite_recount.csv, P2_slopes_per_record.csv, P2_slopes_by_group.csv, summary_posthoc.json).

Later the same day (19:00 UTC), still post hoc and with no stored number changing:
- Figure 1 is redrawn after all, with one label changed: the box line "origin not labelled: 1" now reads "left-sided,
  no sub-site label: 1" (figures_reframed.py, label map only). This replaces the last sentence of (a). The counts are
  the same, the new PNG differs from the 5 Dec one only in that text line, and Figures 3 and 4 come out pixel for
  pixel as on 5 Dec. File: amendment-2026-12-07-posthoc/figures/fig1_flow.png and .pdf; the 5 Dec files stay in
  amendment-2026-12-05-controls/figures/.
- The message of the graphical abstract's third panel now ends "(13 of those 15 from the aortomitral continuity)",
  behind (b). graphical_abstract.py reads both counts from the E5 output; one row is added to values_used.csv.
- P3, behind (d): the four QRS-end candidates of 19 Oct against the author's marks, recomputed from the stored
  per-beat file of that reading (notes/A/2026-10-19-qrs-end/calibration/per_beat.csv) and checked against its stored
  summary. Median absolute difference of the latest QRS end in any lead: 5.0 ms for the rule in use (35 of 40 within
  10 ms), 12.75 ms at 5 %, 20.75 ms at 2.5 % and 12.75 ms for the per-lead rule. The choice rule fixed on 19 Oct
  (smallest median absolute difference; a tie within 1 ms goes to the earlier candidate) gives the rule in use, so no
  measurement changed. Methods S4 of the paper quotes these four values. Code:
  code/analysis/zheng_paper/posthoc_qrs_end_choice_2026_12_07.py; outputs P3_qrs_end_candidates.csv and
  summary_qrs_end_choice.json in amendment-2026-12-07-posthoc/.
- The per-beat file of 19 Oct is the READER_PER_BEAT_CSV input of added_controls.py (E6). It was missing from the
  public repository and goes into it, with its stored summary, with the release that carries these checks.
- In the paper, (b) is carried in the abstract only as "(13 from the aortomitral continuity)", within the 250-word
  limit; Results, Discussion and Conclusions say that pattern and site cannot be separated. For (c), the Discussion
  paragraph quotes the P2 medians of the AMC and RVOT records; all groups are in Results S6 of the Supplement.
Every change to the draft is listed in audit-fixes-2026-12-07/CHANGES.md (doc revision 241 to 279).

## Post hoc addendum, 8 Dec 2026, 05:43 UTC: follow-up of the outside audit
Added after every result had been seen. On 8 Dec the author passed on the audit's follow-up report
(AI_ECG_Followup.pdf, written against doc rev 240; copy in notes/A/2026-12-08-audit-followup/). Its four numbered
changes to the draft are (a) to (d) of the 7 Dec addendum and were already in the draft (doc rev 284), as were P1 and
P2. What it adds is below. No stored number changes; the main analysis and E1-E8 are untouched, and nothing below is
a new criterion or cut-off.

Wording (no analysis):
- (e) Negative control. E7 calls the narrowest beat group of each strip, with a template QRS under 120 ms, "normally
  conducted beats" and states that they are activated through the His-Purkinje system. No step of the pipeline checks
  their rhythm (added_controls.py has no P-wave or regularity test), so the name rests on QRS duration alone. The
  paper says so (Methods, Methods S4, Limitations). The name and every number stay.
- (f) Table 4. Its Wilson and Newcombe intervals assume independent observations. Pace maps or VTs from the same
  patient are not independent (the 67 pace maps of Valles et al. came from 14 patients), and the Daniels group size is
  inferred; the note under the table says so. The intervals stay, as decided for the reframing (5 Dec amendment).
- (g) "False for planning". The sentence "A positive call in this set is false for planning, since no epicardial
  ablation was needed" claims more than the dataset holds: it records where ablation succeeded, not a decision about
  epicardial access. Proposed wording: "a call despite successful ablation at the recorded site, without epicardial
  ablation". This is the author's choice (decision card of 8 Dec).
- (h) "Latest offset in any lead". The package finds two QRS ends by one rule (combined slope below 10 % of its peak,
  staying down): one from the eight independent leads (offset_any_lead_ms; QRS duration and the Daniels MDI use it)
  and one from V1 to V6 (offset_precordial_ms; pseudo-delta and the Valles MDI use it). The paper called the first
  "the latest offset in any lead". It is not the later of the two in every record (P4), because each end is relative
  to the peak of its own combined slope. The description is corrected; no measurement is changed.

Descriptive check (post hoc, labelled so wherever used). Its result had been seen before this was written: the
follow-up reported it for the primary set (eight-lead end before the precordial end in 22 of 144; one Daniels MDI
from 0.415 to 0.625; 18 to 19 of 144) and a scratch run here at about 05:32 UTC reproduced that.
- P4: for every analysed record, both QRS ends from the captured segments with the unchanged package, and the Daniels
  MDI recomputed by its unchanged rule with the later of the two ends as the QRS end (the largest deflection of each
  precordial lead is searched again up to that end). Reported: how often the eight-lead end falls before the
  precordial end and by how much, by origin group; the Daniels MDI >= 0.55 rate under both ends; the records whose
  call changes; the group medians of QRS duration under both ends. The script asserts, for every record, that the
  stored QRS durations, the stored Daniels MDI and its stored call are reproduced before anything is recomputed.
  The stored analysis stays the primary one; the Valles MDI, which is defined on the precordial end, is not
  recomputed. This is the author's choice as well (same card); if the author declines, P4 leaves the paper and (h) stays.
Code: code/analysis/zheng_paper/posthoc_qrs_end_order_2026_12_08.py. Outputs: amendment-2026-12-08-posthoc/
(P4_qrs_end_order_per_record.csv, P4_qrs_end_order_by_group.csv, summary_qrs_end_order.json).

Run at 05:43 UTC, twice, with identical output. The eight-lead end fell before the precordial end in 39 of 316
analysed records (22 of the 144 of the primary set, all RVOT; 16 pulmonary-cusp, 1 aortic-cusp), by a median 0.5 ms
and at most 17.5 ms (primary set 0.75 and 9.0 ms). With the later end, Daniels MDI >= 0.55 was positive in 19
instead of 18 of 144 and in 66 of 316 as before; two calls changed (record 831663, RVOT without a sub-site label,
0.4151 to 0.6254; record 924959, pulmonary cusp, 0.5513 to 0.5492). In 831663 the shortest lead under the stored end
is V3, a transition lead whose R wave is smaller than the J-point level at the later end (seen on a plot, 8 Dec).
Every change to the draft is listed in audit-followup-2026-12-08/CHANGES.md (doc revision 284 to 304).
Alex chose "Keep both" on that card at 08:49:38 UTC on 8 Dec 2026: the wording of (g) and the check P4 stay in the
paper. P4 goes into the public repository with release 1.0.2.

## Post hoc addendum, 13 Dec 2026, 21:47 UTC: one comparison that E1 names and the code left out
Added after every result had been seen. The final check of the draft before submission (13 Dec 2026; record in
presubmission-check-2026-12-13/CHECK.md) found one line missing in the comparator list of added_controls.py. E1 of
the 5 Dec amendment gives the pseudo-delta count of Berruezo 2004 as "1/27 or 2/27 (95 %; both given)". The script
compares the main rule with both counts, but the pseudo-delta ended at the fixed slope of 8 mV/s (E4) only with
2 of 27, and Table 4 of the paper printed that one comparison. The missing comparison is added: the same line with
1 of 27, marked "lower of two possible counts". Nothing else in the script changes. No criterion, cut-off, measuring
setting or stored number changes, and the comparison is exploratory like all of E1.

Its result had been seen before this was written (scratch run of the patched script in the cloud, 13 Dec, about
12:50 UTC): 0 of 144 against 1 of 27 (3.7 %; Wilson 95 % interval 0.7 to 18.3), a difference of -3.7 percentage
points (Newcombe 95 % interval -18.3 to 0.3). Against 2 of 27 the stored difference is -7.4 (-23.4 to -1.5): with the
higher count the interval excludes zero, with the lower count it does not. Table 4 prints both, and the clause its
note carried since the final check ("only the higher count ... is compared") goes.

Checked in that scratch run: the unpatched script gave all nine files of amendment-2026-12-05-controls that it writes
byte for byte; the patched script gave eight of them byte for byte, and E1_rates_beside_comparators.csv gained this
one row and changed nowhere else; Figures 1, 3 and 4, redrawn from the patched outputs, were pixel for pixel the
stored ones (Figure 4 reads only the main-rule rows of E1; the graphical abstract does not read E1).
The author chose to add the comparison ("Yes, add it (release 1.0.3)", decision card, 13 Dec 2026, 21:42:36 UTC).
Code: code/analysis/zheng_paper/added_controls.py (one added line). Output: amendment-2026-12-13-comparison/
E1_rates_beside_comparators.csv, the whole file as the script now writes it (23 rows); the file of 5 Dec with 22 rows
stays where it is and is not changed. In the public repository from release 1.0.3.
Run at 21:47 UTC on 13 Dec 2026 with the script as changed (README step, inputs of the 5 Dec rerun): the same
result. Eight files byte for byte, E1 with the one added row (sha256 a156d17d...bf97), and a separate recomputation
of the two intervals without the project code gave the same numbers.
