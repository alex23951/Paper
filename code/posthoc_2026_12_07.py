"""Post hoc checks of 7 Dec 2026 (after an outside audit of the draft; every result had been seen).

Plan: notes/R/2026-10-26-zheng-paper/analysis-plan.md, section "Post hoc addendum of 7 Dec 2026".
Nothing here changes a stored number. The script reads the stored results and the captured segments and writes
three descriptive tables:

P0  records by labelled side, with and without a sub-site label, and their quality-control status
    (the one record excluded as "origin not labelled" is a left-sided record without a sub-site label);
P1  the primary-set rates recounted without the RVOT records that have a blank sub-site label;
P2  for each analysed record, the steepest precordial slope in the QRS (the denominator of the main pseudo-delta
    rule) and the largest precordial slope reached in the first 34 ms after the onset (pseudo-delta >= 34 ms is
    the same statement as: that early slope stays below 30 % of the steepest slope), with medians by origin group.

Usage: python3 -I -B posthoc_2026_12_07.py DIAGNOSIS_JSON MAIN_RESULTS_JSON CAPTURED_DIR MAIN_PER_RECORD_CSV OUT_DIR [PKG_DIR]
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
PKG = sys.argv[6] if len(sys.argv) > 6 else "vendor_srsfix"
sys.path.insert(0, os.path.join(here, "vendor"))
sys.path.insert(0, os.path.join(here, PKG))
sys.path.insert(0, here)
from ecg_depth_criteria import measure_beat  # noqa: E402
from ecg_depth_criteria.fiducials import Settings, slopes  # noqa: E402
from ecg_depth_criteria.leads import PRECORDIAL, rows  # noqa: E402
import summarise_zheng as su  # noqa: E402

FS = 2000.0
CUT_MS = 34.0
PRIMARY_GROUPS = ("RVOT endocardium", "AMC")
GROUPS = {"Primary set (RVOT endocardium + AMC)": PRIMARY_GROUPS, "RVOT endocardium": ("RVOT endocardium",),
          "AMC": ("AMC",), "Pulmonary cusps": ("Pulmonary cusps",), "Aortic cusps": ("Aortic cusps",),
          "LV summit": ("LV summit",)}
CRITERIA = ("berruezo_pdw_ge_34", "berruezo_idt_ge_85", "berruezo_srs_ge_121", "daniels_mdi_ge_055")


def idx(t_ms):
    return int(round(t_ms * FS / 1000.0))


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


def quart(v):
    a = np.asarray([x for x in v if np.isfinite(x)], float)
    q1, med, q3 = np.percentile(a, [25, 50, 75])
    return {"n": int(a.size), "median": round(float(med), 1), "q1": round(float(q1), 1), "q3": round(float(q3), 1)}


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
    diag_json, main_json, cap_dir, per_record_csv, out_dir = sys.argv[1:6]
    os.makedirs(out_dir, exist_ok=True)
    res = json.load(open(main_json))
    assert len(res) == 334, len(res)
    ids = sorted(k for k, v in res.items() if not su.qc(v))
    assert len(ids) == 316, len(ids)
    grp = {k: su.group_of(res[k]["label"]) for k in ids}

    # ---- P0: records by labelled side and sub-site label, with quality-control status
    diag = json.load(open(diag_json))
    head, body = diag[0], diag[1:]
    col = {v: k for k, v in head.items()}
    assert len(body) == 334, len(body)
    p0, cells = [], {}
    for r in body:
        rid = str(r[col["HospitalID"]])
        side = (r.get(col["LeftRight"]) or "").strip()
        sub = (r.get(col["Sublocation"]) or "").strip()
        reason = su.qc(res[rid]) or "analysed"
        key = (side, "sub-site labelled" if sub else "no sub-site label")
        cells.setdefault(key, {}).setdefault(reason, 0)
        cells[key][reason] += 1
    reasons = sorted({x for c in cells.values() for x in c if x != "analysed"})
    for (side, lab), c in sorted(cells.items()):
        row = {"side": side, "sub_site": lab, "records": sum(c.values())}
        for x in reasons:
            row["excluded: " + x] = c.get(x, 0)
        row["excluded"] = sum(v for k, v in c.items() if k != "analysed")
        row["analysed"] = c.get("analysed", 0)
        p0.append(row)
    for side in sorted({k[0] for k in cells}):
        sel = [r for r in p0 if r["side"] == side]
        tot = {"side": side, "sub_site": "all", "records": sum(r["records"] for r in sel)}
        for x in reasons:
            tot["excluded: " + x] = sum(r["excluded: " + x] for r in sel)
        tot["excluded"] = sum(r["excluded"] for r in sel)
        tot["analysed"] = sum(r["analysed"] for r in sel)
        p0.append(tot)
    wcsv(os.path.join(out_dir, "P0_records_by_side.csv"), p0)

    # ---- P1: primary-set rates without the RVOT records that have a blank sub-site label
    per = list(csv.DictReader(open(per_record_csv, encoding="utf-8")))
    assert len(per) == 316 and sorted(r["id"] for r in per) == ids
    prim = [r for r in per if r["group"] in PRIMARY_GROUPS]
    blank = [r for r in prim if r["group"] == "RVOT endocardium" and not r["sublocation"].strip()]
    labelled = [r for r in prim if r not in blank]
    assert len(prim) == 144, len(prim)
    p1 = []
    for lab, sel in (("Primary set (144)", prim), ("RVOT records with a blank sub-site label", blank),
                     ("Primary set without them", labelled),
                     ("RVOT endocardium, sub-site labelled", [r for r in labelled if r["group"] == "RVOT endocardium"]),
                     ("AMC", [r for r in prim if r["group"] == "AMC"])):
        for c in CRITERIA:
            p1.append({"set": lab, "records": len(sel), "criterion": c, **rate([call(r[c]) for r in sel])})
    wcsv(os.path.join(out_dir, "P1_blank_subsite_recount.csv"), p1)

    # ---- P2: the two slopes that decide pseudo-delta >= 34 ms under the main rule
    stored = {r["id"]: r for r in per}
    cfg = Settings()
    p2 = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in ids:
            z = np.load(os.path.join(cap_dir, f"{k}.npz"))
            ecg, win = np.asarray(z["ecg"], float), tuple(float(w) for w in z["win"])
            m = measure_beat(ecg, FS, baseline_window_ms=win, settings=cfg)
            on, off_pre = idx(m["onset_ms"]), idx(m["offset_precordial_ms"])
            dp = np.abs(slopes(ecg, FS, cfg.smooth_ms)[rows(PRECORDIAL), on: off_pre + 1])  # mV/ms, as in measure_beat
            steepest = float(dp.max())
            hits = np.argwhere(dp >= cfg.fast_frac * steepest)
            pdw = int(hits[:, 1].min()) * 1000.0 / FS
            assert abs(pdw - m["pseudo_delta_ms"]) < 1e-9, (k, pdw, m["pseudo_delta_ms"])
            assert abs(pdw - float(stored[k]["pseudo_delta_ms"])) < 1e-9, (k, pdw, stored[k]["pseudo_delta_ms"])
            n_early = min(idx(CUT_MS), dp.shape[1])
            early = float(dp[:, :n_early].max())
            positive = early < cfg.fast_frac * steepest
            assert positive == (pdw >= CUT_MS) == call(stored[k]["berruezo_pdw_ge_34"]), k
            p2.append({"id": k, "group": grp[k], "steepest_precordial_slope_mV_s": round(1000 * steepest, 2),
                       "largest_precordial_slope_first_34ms_mV_s": round(1000 * early, 2),
                       "threshold_30pct_mV_s": round(1000 * cfg.fast_frac * steepest, 2),
                       "early_over_steepest": round(early / steepest, 4),
                       "pseudo_delta_ms": pdw, "berruezo_pdw_ge_34": positive})
    wcsv(os.path.join(out_dir, "P2_slopes_per_record.csv"), p2)
    p2g = []
    for g, members in GROUPS.items():
        sel = [r for r in p2 if r["group"] in members]
        row = {"group": g, "records": len(sel), **rate([r["berruezo_pdw_ge_34"] for r in sel])}
        for name, key in (("steepest", "steepest_precordial_slope_mV_s"),
                          ("early34", "largest_precordial_slope_first_34ms_mV_s"),
                          ("threshold30", "threshold_30pct_mV_s"), ("ratio", "early_over_steepest")):
            q = quart([r[key] for r in sel])
            if name == "ratio":
                a = np.asarray([r[key] for r in sel], float)
                q = {"median": round(float(np.median(a)), 3), "q1": round(float(np.percentile(a, 25)), 3),
                     "q3": round(float(np.percentile(a, 75)), 3)}
            row.update({f"{name}_median": q["median"], f"{name}_q1": q["q1"], f"{name}_q3": q["q3"]})
        p2g.append(row)
    wcsv(os.path.join(out_dir, "P2_slopes_by_group.csv"), p2g)

    json.dump({"note": "post hoc, 7 Dec 2026; no stored number changes", "package": PKG,
               "P0": p0, "P1": p1, "P2_by_group": p2g}, open(os.path.join(out_dir, "summary_posthoc.json"), "w"),
              indent=1)
    print(len(p2), "records; P0, P1, P2 written to", out_dir)


if __name__ == "__main__":
    main()
