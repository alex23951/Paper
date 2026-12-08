"""Post hoc check of 8 Dec 2026 (after the follow-up to the outside audit of the draft; the result had been seen).

Plan: notes/R/2026-10-26-zheng-paper/analysis-plan.md, section "Post hoc addendum, 8 Dec 2026".
Nothing here changes a stored number. The stored analysis stays the primary one.

P4  The package finds two QRS ends: the offset of the combined slope of the eight independent leads
    (offset_any_lead_ms, called "the latest offset in any lead"; QRS duration and the Daniels MDI use it) and the
    offset of the combined slope of V1 to V6 (offset_precordial_ms; the pseudo-delta and the Vallès MDI use it).
    Nothing forces the first to be the later of the two. For every analysed record the script reports both ends and
    the Daniels MDI recomputed with the later of the two as the QRS end, by the unchanged rule (onset to the largest
    deflection in each precordial lead, shortest lead, divided by the QRS duration), with counts by origin group and
    the group medians of QRS duration under both ends.
    It asserts that the stored QRS durations, the stored Daniels MDI and its stored call are reproduced for every
    record before anything is recomputed.

Usage: python3 -I -B posthoc_qrs_end_order_2026_12_08.py CAPTURED_DIR MAIN_PER_RECORD_CSV OUT_DIR [PKG_DIR]
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import warnings

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
PKG = sys.argv[4] if len(sys.argv) > 4 else "vendor_srsfix"
sys.path.insert(0, os.path.join(here, "vendor"))
sys.path.insert(0, os.path.join(here, PKG))
sys.path.insert(0, here)
from ecg_depth_criteria import measure_beat  # noqa: E402
from ecg_depth_criteria.fiducials import Settings  # noqa: E402
from ecg_depth_criteria.leads import LEADS, PRECORDIAL  # noqa: E402
import summarise_zheng as su  # noqa: E402

FS = 2000.0
CUT = 0.55
PRIMARY_GROUPS = ("RVOT endocardium", "AMC")
GROUPS = {"All analysed records": None, "Primary set (RVOT endocardium + AMC)": PRIMARY_GROUPS,
          "RVOT endocardium": ("RVOT endocardium",), "AMC": ("AMC",), "Pulmonary cusps": ("Pulmonary cusps",),
          "Aortic cusps": ("Aortic cusps",), "LV summit": ("LV summit",)}


def idx(t_ms):
    return int(round(t_ms * FS / 1000.0))


def ms(i):
    return i * 1000.0 / FS


def call(v):
    """Stored call: True, False, or None when the criterion could not be scored."""
    s = str(v).strip().lower()
    return True if s == "true" else False if s == "false" else None


def rate(calls):
    n = sum(c is not None for c in calls)
    k = sum(c is True for c in calls)
    lo, hi = su.wilson(k, n)
    return {"k": k, "n": n, "pct": round(100.0 * k / n, 1) if n else math.nan,
            "lo": round(100 * lo, 1), "hi": round(100 * hi, 1)}


def mdi(x, on, off):
    """As in measure_beat: onset to the largest deflection in each precordial lead, over the QRS; shortest lead."""
    best, best_lead = math.nan, None
    for k in PRECORDIAL:
        t = int(np.argmax(np.abs(x[LEADS.index(k), on: off + 1])))
        value = t / (off - on)
        if math.isnan(best) or value < best:
            best, best_lead = value, k
    return best, best_lead


def wcsv(path, rows_):
    keys = []
    for r in rows_:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        w.writerows(rows_)


def main():
    cap_dir, per_record_csv, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    per = list(csv.DictReader(open(per_record_csv, encoding="utf-8")))
    assert len(per) == 316, len(per)
    assert sum(r["group"] in PRIMARY_GROUPS for r in per) == 144
    cfg = Settings()
    rows_ = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for r in sorted(per, key=lambda r: r["id"]):
            z = np.load(os.path.join(cap_dir, f"{r['id']}.npz"))
            ecg, win = np.asarray(z["ecg"], float), tuple(float(w) for w in z["win"])
            m = measure_beat(ecg, FS, baseline_window_ms=win, settings=cfg)
            b0, b1 = idx(win[0]), idx(win[1])
            x = ecg - np.median(ecg[:, slice(b0, max(b1, b0 + 1))], axis=1, keepdims=True)  # as in measure_beat
            on, off_any, off_pre = idx(m["onset_ms"]), idx(m["offset_any_lead_ms"]), idx(m["offset_precordial_ms"])
            # the stored run is reproduced before anything is recomputed
            assert abs(ms(off_any - on) - float(r["qrs_duration_any_lead_ms"])) < 1e-9, r["id"]
            assert abs(ms(off_pre - on) - float(r["qrs_duration_ms"])) < 1e-9, r["id"]
            v0, lead0 = mdi(x, on, off_any)
            assert abs(v0 - m["mdi_daniels"]) < 1e-12 and abs(v0 - float(r["mdi_daniels"])) < 1e-12, r["id"]
            assert (v0 >= CUT) == call(r["daniels_mdi_ge_055"]), r["id"]
            v1, lead1 = mdi(x, on, max(off_any, off_pre))
            rows_.append({"id": r["id"], "group": r["group"], "sublocation": r["sublocation"],
                          "qrs_end_eight_leads_ms_after_onset": ms(off_any - on),
                          "qrs_end_precordial_ms_after_onset": ms(off_pre - on),
                          "precordial_minus_eight_lead_end_ms": ms(off_pre - off_any),
                          "mdi_daniels_stored": round(v0, 4), "mdi_lead_stored": lead0,
                          "mdi_daniels_later_end": round(v1, 4), "mdi_lead_later_end": lead1,
                          "daniels_mdi_ge_055_stored": v0 >= CUT, "daniels_mdi_ge_055_later_end": v1 >= CUT,
                          "value_changed": abs(v1 - v0) > 1e-12})
    wcsv(os.path.join(out_dir, "P4_qrs_end_order_per_record.csv"), rows_)

    by = []
    for g, members in GROUPS.items():
        sel = [r for r in rows_ if members is None or r["group"] in members]
        gap = [r["precordial_minus_eight_lead_end_ms"] for r in sel]
        early = sorted(x for x in gap if x > 0)
        s0, s1 = rate([r["daniels_mdi_ge_055_stored"] for r in sel]), rate([r["daniels_mdi_ge_055_later_end"] for r in sel])
        by.append({"group": g, "records": len(sel),
                   "eight_lead_end_before_precordial_end": len(early),
                   "ends_equal": sum(x == 0 for x in gap),
                   "eight_lead_end_after_precordial_end": sum(x < 0 for x in gap),
                   "gap_when_before_median_ms": float(np.median(early)) if early else "",
                   "gap_when_before_max_ms": max(early) if early else "",
                   "qrs_duration_stored_median_ms": float(np.median([r["qrs_end_eight_leads_ms_after_onset"] for r in sel])),
                   "qrs_duration_later_end_median_ms": float(np.median(
                       [max(r["qrs_end_eight_leads_ms_after_onset"], r["qrs_end_precordial_ms_after_onset"]) for r in sel])),
                   "mdi_ge_055_stored_k": s0["k"], "mdi_ge_055_stored_n": s0["n"], "mdi_ge_055_stored_pct": s0["pct"],
                   "mdi_ge_055_stored_lo": s0["lo"], "mdi_ge_055_stored_hi": s0["hi"],
                   "mdi_ge_055_later_end_k": s1["k"], "mdi_ge_055_later_end_n": s1["n"],
                   "mdi_ge_055_later_end_pct": s1["pct"], "mdi_ge_055_later_end_lo": s1["lo"],
                   "mdi_ge_055_later_end_hi": s1["hi"],
                   "mdi_values_changed": sum(r["value_changed"] for r in sel),
                   "calls_to_positive": sum(r["daniels_mdi_ge_055_later_end"] and not r["daniels_mdi_ge_055_stored"] for r in sel),
                   "calls_to_negative": sum(r["daniels_mdi_ge_055_stored"] and not r["daniels_mdi_ge_055_later_end"] for r in sel)})
    wcsv(os.path.join(out_dir, "P4_qrs_end_order_by_group.csv"), by)

    changed = [r for r in rows_ if r["daniels_mdi_ge_055_stored"] != r["daniels_mdi_ge_055_later_end"]]
    json.dump({"note": "post hoc, 8 Dec 2026; no stored number changes; the stored analysis stays the primary one",
               "package": PKG, "by_group": by, "records_whose_call_changed": changed},
              open(os.path.join(out_dir, "summary_qrs_end_order.json"), "w"), indent=1)
    print(len(rows_), "records; P4 written to", out_dir)


if __name__ == "__main__":
    main()
