"""Summarise score_zheng.py results by origin group.

Usage: python3 summarise_zheng.py MAIN_RESULTS_JSON OUT_DIR [SENS_JSON:label ...]
Writes per_record.csv, by_group.csv and summary.json to OUT_DIR.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys

import numpy as np

# Origin groups. Zheng 2020 labels RVOT sub-sites AC, LC, RC as the pulmonary
# anterior, left and right cusps (Fig. 3); "Right" with no sub-site is the
# paper's RVOTOther (Table 2 counts 45 = 6 + 39).
GROUPS = {
    "RVOT endocardium": {("Right", "AnteriorSeptal"), ("Right", "PosteriorSeptal"), ("Right", "FreeWall"),
                         ("Right", "RVOTOther"), ("Right", None)},
    "Pulmonary cusps": {("Right", "LC"), ("Right", "AC"), ("Right", "RC")},
    "Aortic cusps": {("Left", "LCC"), ("Left", "RCC"), ("Left", "LCC-RCC Ommisure")},
    "AMC": {("Left", "AMC")},
    "LV summit": {("Left", "Summit")},
}
ENDO = ("RVOT endocardium", "AMC")  # endocardial origins: every epicardial call is false

DEPTH = ["berruezo_pdw_ge_34", "berruezo_idt_ge_85", "berruezo_srs_ge_121", "daniels_mdi_ge_055",
         "valles_mdi_ge_045", "valles_idt_ge_90", "valles_q_lead_I", "valles_no_inferior_q", "valles_4step",
         "piers_q_I", "piers_abs_q_inf", "piers_q_inf", "prisco2024_initial_lt_4_5", "prisco2024_average_lt_6_0"]
SUMMIT = ["yamada2010_avl_avr_gt_1_1", "yamada2010_iii_ii_gt_1_25", "yamada2010_avl_avr_gt_1_75",
          "yamada2010_iii_ii_gt_1_25_and_avl_avr_gt_1_75", "santangeli2015_avl_avr_gt_1_85",
          "santangeli2015_rs_v1_gt_2", "santangeli2015_no_q_v1", "santangeli2015_2_of_3",
          "jauregui2012_avl_avr_lt_1_45", "jauregui2012_iii_ii_lt_1_13"]
MEASURES = ["qrs_duration_ms", "qrs_duration_any_lead_ms", "pseudo_delta_ms", "idt_v2_ms", "srs_ms",
            "mdi_daniels", "mdi_valles", "q_ratio_avl_avr", "r_ratio_iii_ii", "rs_ratio_v1",
            "prisco_initial_mv_s", "prisco_average_mv_s"]
MIN_QRS_MS = 100.0


def group_of(label):
    key = (label.get("LeftRight"), label.get("Sublocation"))
    for g, keys in GROUPS.items():
        if key in keys:
            return g
    return None


def qc(v):
    """Reason the record fails QC, or '' (rule fixed before any criterion was tabulated)."""
    if v.get("status") != "ok":
        return v.get("status", "not scored")
    if group_of(v["label"]) is None:
        return "origin not labelled"
    if "no group clearly wider than the narrowest" in v.get("flags", []):
        return "no PVC group distinct from the narrowest beats"
    if v["measures"]["qrs_duration_any_lead_ms"] < MIN_QRS_MS:
        return f"template QRS < {MIN_QRS_MS:.0f} ms (beat picking or fiducial failure)"
    return ""


def wilson(k, n, z=1.96):
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def num(x):
    if x is None:
        return math.nan
    if x == "inf":
        return math.inf
    return float(x)


def tabulate(res, ids, keys):
    rows = []
    for g in list(GROUPS) + ["All endocardial"]:
        members = [k for k in ids if (group_of(res[k]["label"]) in (ENDO if g == "All endocardial" else (g,)))]
        for c in keys:
            vals = [res[k]["criteria"][c] for k in members]
            n = sum(v is not None for v in vals)
            t = sum(v is True for v in vals)
            lo, hi = wilson(t, n)
            rows.append({"group": g, "criterion": c, "n_records": len(members), "n_scorable": n, "n_true": t,
                         "pct_true": round(100 * t / n, 1) if n else None,
                         "ci95_lo": round(100 * lo, 1) if n else None, "ci95_hi": round(100 * hi, 1) if n else None})
    return rows


def main():
    main_json, out_dir = sys.argv[1], sys.argv[2]
    sens = [a.split(":") for a in sys.argv[3:]]
    os.makedirs(out_dir, exist_ok=True)
    res = json.load(open(main_json))
    fails = {k: qc(v) for k, v in res.items()}
    ids = sorted(k for k, f in fails.items() if not f)

    with open(os.path.join(out_dir, "per_record.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["hospital_id", "type", "left_right", "sublocation", "group", "qc_fail", "flags", "n_pvc_beats"]
                   + MEASURES + DEPTH + SUMMIT)
        for k in sorted(res):
            v = res[k]
            lab, m, c = v["label"], v.get("measures", {}), v.get("criteria", {})
            w.writerow([k, lab.get("Type"), lab.get("LeftRight"), lab.get("Sublocation"), group_of(lab), fails[k],
                        ";".join(v.get("flags", [])), v.get("n_pvc_beats")]
                       + [("" if m.get(x) is None else (round(num(m[x]), 4) if m.get(x) != "inf" else "inf")) for x in MEASURES]
                       + ["" if c.get(x) is None else c.get(x) for x in DEPTH + SUMMIT])

    rows = tabulate(res, ids, DEPTH + SUMMIT)
    single = [k for k in ids if "single-beat template" not in res[k].get("flags", [])]
    rows_multi = tabulate(res, single, DEPTH)
    with open(os.path.join(out_dir, "by_group.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) + ["analysis"])
        w.writeheader()
        for r in rows:
            w.writerow({**r, "analysis": "main (QC pass)"})
        for r in rows_multi:
            w.writerow({**r, "analysis": "QC pass, multi-beat templates only"})

    med = {}
    for g in GROUPS:
        members = [k for k in ids if group_of(res[k]["label"]) == g]
        med[g] = {"n": len(members)}
        for x in MEASURES:
            a = np.array([num(res[k]["measures"].get(x)) for k in members])
            a = a[np.isfinite(a)]
            med[g][x] = [round(float(q), 3) for q in np.percentile(a, [25, 50, 75])] if len(a) else None

    unit = {}
    for path, label in sens:
        r2 = json.load(open(path))
        unit[label] = {}
        for c in DEPTH + SUMMIT:
            same = sum(r2[k]["criteria"][c] == res[k]["criteria"][c] for k in ids if r2[k].get("status") == "ok")
            unit[label][c] = {"agree_with_main": same, "of": len(ids)}

    summary = {
        "n_records": len(res),
        "qc_fail_counts": {f: sum(1 for x in fails.values() if x == f) for f in sorted(set(fails.values())) if f},
        "qc_fail_ids": {k: f for k, f in fails.items() if f},
        "n_qc_pass": len(ids),
        "n_single_beat_in_pass": len(ids) - len(single),
        "n_by_group_pass": {g: sum(group_of(res[k]["label"]) == g for k in ids) for g in GROUPS},
        "measure_iqr_by_group": med,
        "unit_sensitivity": unit,
    }
    json.dump(summary, open(os.path.join(out_dir, "summary.json"), "w"), indent=1)
    print(json.dumps({k: summary[k] for k in ["n_qc_pass", "qc_fail_counts", "n_single_beat_in_pass", "n_by_group_pass"]}, indent=1))


if __name__ == "__main__":
    main()
