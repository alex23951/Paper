"""Recount of the QRS-end rule choice of 19 Oct 2026 (post hoc record, written 7 Dec 2026).

Plan: notes/R/2026-10-26-zheng-paper/analysis-plan.md, section "Post hoc addendum of 7 Dec 2026", item P3.
On 19 Oct 2026 the author marked the QRS onset and the latest QRS end on 40 templates, blinded to the origin and to
the automatic marks, to choose the QRS-end rule among four candidates fixed before the reading:
  C1  combined slope (spatial velocity) below 10 % of its peak: the rule in use
  C2  the same at 5 %
  C3  the same at 2.5 %
  C4  each lead's own slope below 10 % of its own peak; the latest lead ends the QRS
The choice rule, also fixed beforehand: smallest median absolute difference between the candidate's latest QRS end in
any lead and the reader's end; a tie within 1 ms goes to the earlier candidate. C1 won and was kept, so no
measurement changed. The same 40 marks were re-used on 5 Dec 2026 for analysis E6 (added_controls.py), which is why
the paper says that they are not an independent check of the automatic QRS end.

This script computes nothing new. It reads the per-beat file stored on 19 Oct (candidate ends and reader marks, in ms
on the template's time axis), recomputes the comparison, checks every figure against the summary stored that day,
and writes one table.

Usage: python3 -I -B posthoc_qrs_end_choice_2026_12_07.py READER_PER_BEAT_CSV STORED_SUMMARY_JSON OUT_DIR
"""
from __future__ import annotations

import csv
import json
import os
import sys

import numpy as np

CANDIDATES = [("C1", "combined slope below 10 % of its peak (rule in use)"),
              ("C2", "combined slope below 5 % of its peak"),
              ("C3", "combined slope below 2.5 % of its peak"),
              ("C4", "each lead's own slope below 10 % of its own peak, latest lead")]
STATS = ("median_abs", "median", "q25", "q75", "mean", "sd", "within_10ms", "min", "max")


def stats(d):
    d = np.asarray(d, float)
    return {"median_abs": float(np.median(np.abs(d))), "median": float(np.median(d)),
            "q25": float(np.percentile(d, 25)), "q75": float(np.percentile(d, 75)),
            "mean": float(d.mean()), "sd": float(d.std(ddof=1)),
            "within_10ms": int(np.sum(np.abs(d) <= 10)), "min": float(d.min()), "max": float(d.max())}


def main():
    per_beat, stored_json, out_dir = sys.argv[1:4]
    with open(per_beat, newline="") as fh:
        rows = list(csv.DictReader(fh))
    with open(stored_json) as fh:
        stored = json.load(fh)
    used = [r for r in rows if r["unreadable"] != "True" and r["reader_end"] != ""]
    assert len(rows) == stored["n_real"] and len(used) == stored["n_used"], (len(rows), len(used))
    assert all(r["check_C1_any"] == "True" and r["check_C1_pre"] == "True" for r in rows), \
        "C1 in the per-beat file is not the stored automatic QRS end"

    out, table = {}, []
    for cid, text in CANDIDATES:
        row = {"candidate": cid, "rule": text, "templates": len(used)}
        for col, name in (("any", "latest_end_any_lead"), ("pre", "precordial_end")):
            s = stats([float(r[f"{cid}_{col}"]) - float(r["reader_end"]) for r in used])
            for k in STATS:  # every figure equals the one stored on 19 Oct
                assert abs(s[k] - stored["candidates"][f"{cid}_{col}"][k]) < 1e-9, (cid, col, k)
            out[f"{cid}_{col}"] = s
            row.update({f"{name}_minus_reader_{k}": (s[k] if k == "within_10ms" else round(s[k], 3)) for k in STATS})
        table.append(row)

    best = None  # the choice rule fixed before the reading
    for cid, _ in CANDIDATES:
        v = out[f"{cid}_any"]["median_abs"]
        if best is None or v < out[f"{best}_any"]["median_abs"] - 1.0:
            best = cid
    assert best == stored["winner"] == "C1", best
    for row in table:
        row["chosen"] = row["candidate"] == best

    onset = [float(r["pkg_onset"]) - float(r["reader_onset"]) for r in used if r["reader_onset"] != ""]
    on = {"median": float(np.median(onset)), "q25": float(np.percentile(onset, 25)),
          "q75": float(np.percentile(onset, 75)), "median_abs": float(np.median(np.abs(onset)))}
    for k, v in on.items():
        assert abs(v - stored["onset_pkg_minus_reader"][k]) < 1e-9, k

    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "P3_qrs_end_candidates.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(table[0]))
        wr.writeheader()
        wr.writerows(table)
    with open(os.path.join(out_dir, "summary_qrs_end_choice.json"), "w") as fh:
        json.dump({"note": "recount of the 19 Oct 2026 choice, written 7 Dec 2026; no stored number changes",
                   "templates_read": len(rows), "templates_used": len(used), "chosen": best,
                   "candidates": out, "onset_automatic_minus_reader_ms": on}, fh, indent=1)
    for row in table:
        print(f"{row['candidate']}  median |difference| {row['latest_end_any_lead_minus_reader_median_abs']:6.2f} ms"
              f"  within 10 ms {row['latest_end_any_lead_minus_reader_within_10ms']:2d}/{len(used)}"
              f"  {'chosen' if row['chosen'] else ''}")
    print("all figures equal the summary stored on 19 Oct 2026; written to", out_dir)


if __name__ == "__main__":
    main()
