"""Analyses for the Zheng 2020 criteria paper.

Plan: notes/R/2026-10-26-zheng-paper/analysis-plan.md (fixed 26 Oct 2026, 11:31 UTC).
Reads score_zheng.py results (main run and the two unit reruns), the segments captured by
capture_inputs.py, and the derivation counts in derivation.json; writes tables as CSV/JSON.

Usage: python3 -I -B analyse.py MAIN_JSON U005_JSON U02_JSON CAPTURED_DIR DERIVATION_JSON OUT_DIR [PKG_DIR]
PKG_DIR is the package folder the results were scored with: vendor (default) or vendor_srsfix.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import warnings

import numpy as np
from scipy import stats

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "vendor"))  # summarise_zheng.py
sys.path.insert(0, os.path.join(here, sys.argv[7] if len(sys.argv) > 7 else "vendor"))  # ecg_depth_criteria
sys.path.insert(0, here)
from ecg_depth_criteria import evaluate, measure_beat  # noqa: E402
from ecg_depth_criteria.fiducials import Settings  # noqa: E402
import summarise_zheng as su  # noqa: E402
from rapid_onset import rapid_onset_mdi  # noqa: E402

FS = 2000.0
SEED = 20261026
PRIMARY = ["berruezo_pdw_ge_34", "berruezo_idt_ge_85", "berruezo_srs_ge_121", "daniels_mdi_ge_055",
           "valles_mdi_ge_045", "valles_idt_ge_90"]
SECONDARY = ["valles_q_lead_I", "valles_no_inferior_q", "valles_4step", "piers_q_I", "piers_abs_q_inf",
             "piers_q_inf", "prisco2024_initial_lt_4_5", "prisco2024_average_lt_6_0"]
CRITERIA = PRIMARY + SECONDARY
# Interval or index behind each primary criterion, with its cut-off (all ">=").
INTERVAL = {"berruezo_pdw_ge_34": ("pseudo_delta_ms", 34), "berruezo_idt_ge_85": ("idt_v2_ms", 85),
            "berruezo_srs_ge_121": ("srs_ms", 121), "daniels_mdi_ge_055": ("mdi_daniels", 0.55),
            "valles_mdi_ge_045": ("mdi_valles", 0.45), "valles_idt_ge_90": ("idt_v2_ms", 90)}
MEASURES = ["qrs_duration_any_lead_ms", "qrs_duration_ms", "pseudo_delta_ms", "idt_v2_ms", "srs_ms",
            "mdi_daniels", "mdi_valles"]
NONSUMMIT = ("RVOT endocardium", "AMC", "Pulmonary cusps", "Aortic cusps")
REPORT_GROUPS = {
    "Endocardial": ("RVOT endocardium", "AMC"),
    "RVOT endocardium": ("RVOT endocardium",),
    "AMC": ("AMC",),
    "Pulmonary cusps": ("Pulmonary cusps",),
    "Aortic cusps": ("Aortic cusps",),
    "All non-summit": NONSUMMIT,
    "LV summit": ("LV summit",),
}


def load(path):
    return json.load(open(path))


def rate(calls):
    """calls: list of True/False/None. Returns n scorable, n True, %, Wilson CI in %."""
    n = sum(c is not None for c in calls)
    k = sum(c is True for c in calls)
    lo, hi = su.wilson(k, n)
    pct = 100.0 * k / n if n else math.nan
    return {"n": n, "k": k, "pct": round(pct, 1), "lo": round(100 * lo, 1), "hi": round(100 * hi, 1)}


def holm(ps):
    """Holm step-down adjusted p-values, same order as ps (NaN kept)."""
    idx = [i for i, p in enumerate(ps) if not math.isnan(p)]
    order = sorted(idx, key=lambda i: ps[i])
    out, run = [math.nan] * len(ps), 0.0
    for r, i in enumerate(order):
        run = max(run, min(1.0, (len(order) - r) * ps[i]))
        out[i] = run
    return out


def num(x):
    return su.num(x)


def main():
    main_json, u005_json, u02_json, cap_dir, deriv_json, out_dir = sys.argv[1:7]
    os.makedirs(out_dir, exist_ok=True)
    res, r005, r02 = load(main_json), load(u005_json), load(u02_json)
    ids = sorted(k for k, v in res.items() if not su.qc(v))
    grp = {k: su.group_of(res[k]["label"]) for k in ids}
    assert len(ids) == 316, len(ids)

    def members(gname, pool=None):
        pool = ids if pool is None else pool
        return [k for k in pool if grp[k] in REPORT_GROUPS[gname]]

    # ---- cohort table
    cohort = []
    for g in REPORT_GROUPS:
        m = members(g)
        q = [res[k]["measures"]["qrs_duration_any_lead_ms"] for k in m]
        cohort.append({"group": g, "n": len(m),
                       "female": sum(res[k]["label"].get("Gender") == "female" for k in m),
                       "vt": sum(res[k]["label"].get("Type") == "VT" for k in m),
                       "single_beat": sum("single-beat template" in res[k]["flags"] for k in m),
                       "onset_at_window_end": sum("onset at the baseline window end" in res[k]["flags"] for k in m),
                       "n_pvc_beats_median": float(np.median([res[k]["n_pvc_beats"] for k in m])) if m else None,
                       "qrs_median": float(np.median(q)) if m else None,
                       "qrs_q1": float(np.percentile(q, 25)) if m else None,
                       "qrs_q3": float(np.percentile(q, 75)) if m else None})
    sub = {}
    for k in ids:
        lab = res[k]["label"]
        s = (grp[k], lab.get("Sublocation") or "Other (blank)")
        sub[s] = sub.get(s, 0) + 1
    all_labels = {}
    for k, v in res.items():
        s = (v["label"].get("LeftRight"), v["label"].get("Sublocation") or "blank")
        all_labels.setdefault(s, [0, 0])
        all_labels[s][0] += 1
        all_labels[s][1] += int(k in ids)
    qc_fail = {k: su.qc(v) for k, v in res.items() if su.qc(v)}

    # ---- primary and secondary rates by group
    rates = []
    for g in REPORT_GROUPS:
        m = members(g)
        for c in CRITERIA:
            r = rate([res[k]["criteria"][c] for k in m])
            rates.append({"group": g, "criterion": c, "tier": "primary" if c in PRIMARY else "secondary", **r})

    # ---- comparison with derivation data
    deriv = load(deriv_json)
    comp = []
    endo = members("Endocardial")
    for c in CRITERIA:
        d = deriv.get(c)
        r = rate([res[k]["criteria"][c] for k in endo])
        row = {"criterion": c, "tier": "primary" if c in PRIMARY else "secondary", "zheng_fp_k": r["k"], "zheng_n": r["n"],
               "zheng_fp_pct": r["pct"], "zheng_lo": r["lo"], "zheng_hi": r["hi"]}
        if d is None:
            row.update(test="none", p=math.nan)
        elif d.get("fp") is not None:
            lo, hi = su.wilson(d["fp"], d["n"])
            _, p = stats.fisher_exact([[r["k"], r["n"] - r["k"]], [d["fp"], d["n"] - d["fp"]]])
            row.update(deriv_fp_k=d["fp"], deriv_n=d["n"], deriv_fp_pct=round(100 * d["fp"] / d["n"], 1),
                       deriv_lo=round(100 * lo, 1), deriv_hi=round(100 * hi, 1), test="Fisher exact", p=p)
        else:
            p0 = 1.0 - d["spec"]
            p = stats.binomtest(r["k"], r["n"], p0).pvalue
            row.update(deriv_fp_pct=round(100 * p0, 1), test="exact binomial vs published specificity", p=p)
        row.update({k2: v2 for k2, v2 in (d or {}).items() if k2 in ("unit", "source", "negatives", "note")})
        comp.append(row)
    prim_p = [row["p"] for row in comp if row["tier"] == "primary"]
    adj = holm(prim_p)
    j = 0
    for row in comp:
        if row["tier"] == "primary":
            row["p_holm"] = adj[j]
            j += 1

    # ---- distributions by group, Kruskal-Wallis across non-summit groups
    dist = []
    kw = {}
    for meas in MEASURES:
        samples = []
        for g in list(REPORT_GROUPS):
            vals = np.array([num(res[k]["measures"][meas]) for k in members(g)], float)
            vals = vals[np.isfinite(vals)]
            if g in NONSUMMIT:
                samples.append(vals)
            if len(vals):
                q1, md, q3 = np.percentile(vals, [25, 50, 75])
                dist.append({"measure": meas, "group": g, "n": len(vals), "median": round(md, 3),
                             "q1": round(q1, 3), "q3": round(q3, 3), "min": round(vals.min(), 3), "max": round(vals.max(), 3)})
        h, p = stats.kruskal(*samples)
        kw[meas] = {"H": h, "p": p, "df": len(samples) - 1}

    # ---- 95th centile in endocardial origins (cut-off for 95% specificity), bootstrap CI
    rng = np.random.default_rng(SEED)
    cut95 = []
    for c in PRIMARY:
        meas, cut = INTERVAL[c]
        vals = np.array([num(res[k]["measures"][meas]) for k in endo], float)
        vals = vals[np.isfinite(vals)]
        est = float(np.percentile(vals, 95))
        boot = [np.percentile(rng.choice(vals, len(vals), replace=True), 95) for _ in range(2000)]
        cut95.append({"criterion": c, "measure": meas, "published_cutoff": cut, "n": len(vals),
                      "p95": round(est, 3), "lo": round(float(np.percentile(boot, 2.5)), 3),
                      "hi": round(float(np.percentile(boot, 97.5)), 3)})

    # ---- Spearman with QRS duration in endocardial origins
    spear = []
    for meas in ["pseudo_delta_ms", "idt_v2_ms", "srs_ms", "mdi_daniels", "mdi_valles"]:
        x = np.array([num(res[k]["measures"]["qrs_duration_any_lead_ms"]) for k in endo])
        y = np.array([num(res[k]["measures"][meas]) for k in endo])
        ok = np.isfinite(x) & np.isfinite(y)
        rho, p = stats.spearmanr(x[ok], y[ok])
        spear.append({"measure": meas, "n": int(ok.sum()), "rho": round(float(rho), 3), "p": p})

    # ---- sensitivity analyses
    sens = []

    def add(label, calls_by_id, crits, pool=None):
        pool = ids if pool is None else pool
        for g in ("Endocardial", "All non-summit"):
            m = members(g, pool)
            for c in crits:
                r = rate([calls_by_id[k][c] for k in m])
                sens.append({"analysis": label, "group": g, "criterion": c, **r})

    base_calls = {k: res[k]["criteria"] for k in ids}
    add("Main", base_calls, CRITERIA)
    add("S1 single-beat templates dropped", base_calls, CRITERIA,
        [k for k in ids if "single-beat template" not in res[k]["flags"]])
    add("S2 onset-at-window-end records dropped", base_calls, CRITERIA,
        [k for k in ids if "onset at the baseline window end" not in res[k]["flags"]])
    for lab, rr in (("S3 0.05 uV per unit", r005), ("S3 0.2 uV per unit", r02)):
        ok = [k for k in ids if not su.qc(rr[k])]
        add(lab + f" (QC pass {len(ok)} of 316)", {k: rr[k]["criteria"] for k in ok}, CRITERIA, ok)
    add("S7 PVC records only", base_calls, CRITERIA, [k for k in ids if res[k]["label"].get("Type") == "PVC"])

    # Re-measured from captured segments (same baseline windows)
    remeasured = {"default": {}, "r_largest": {}, "fast20": {}, "fast40": {}}
    rapid = {}
    mismatch = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in ids:
            z = np.load(os.path.join(cap_dir, f"{k}.npz"))
            ecg, win = z["ecg"], tuple(float(w) for w in z["win"])
            for lab, st in (("default", Settings()), ("r_largest", Settings(r_peak="largest")),
                            ("fast20", Settings(fast_frac=0.20)), ("fast40", Settings(fast_frac=0.40))):
                remeasured[lab][k] = measure_beat(ecg, FS, baseline_window_ms=win, settings=st)
            m0 = remeasured["default"][k]
            if abs(m0["pseudo_delta_ms"] - res[k]["measures"]["pseudo_delta_ms"]) > 1e-9 or \
               abs(m0["mdi_daniels"] - res[k]["measures"]["mdi_daniels"]) > 1e-9:
                mismatch += 1
            i = lambda t: int(round(t * FS / 1000))
            rapid[k] = rapid_onset_mdi(ecg, FS, i(m0["onset_ms"]), i(m0["offset_any_lead_ms"]),
                                       baseline=(i(win[0]), i(win[1])))
    assert mismatch == 0, f"{mismatch} captured segments do not reproduce the saved measures"
    s4 = {k: {"daniels_mdi_ge_055": bool(rapid[k]["mdi"] >= 0.55)} for k in ids}
    add("S4 Daniels MDI with rapid-deflection onset", s4, ["daniels_mdi_ge_055"])
    s5 = {k: evaluate(remeasured["r_largest"][k]) for k in ids}
    add("S5 IDT to the largest V2 R wave", s5, ["berruezo_idt_ge_85", "valles_idt_ge_90", "valles_4step"])
    # Strict reading of Valles "no inferior q": epicardial only when no inferior lead starts with a q.
    s6 = {}
    for k in ids:
        m0 = remeasured["default"][k]
        s6[k] = evaluate(m0, valles_inferior="any")
        s6[k]["valles_no_inferior_q"] = not bool(m0["inferior_q_any"])
    add("S6 Valles inferior q in any inferior lead", s6, ["valles_no_inferior_q", "valles_4step"])
    for lab, key in (("S8 pseudo-delta end at 20% of steepest slope", "fast20"),
                     ("S8 pseudo-delta end at 40% of steepest slope", "fast40")):
        add(lab, {k: evaluate(remeasured[key][k]) for k in ids}, ["berruezo_pdw_ge_34", "valles_4step"])
    rapid_summary = {
        "found": sum(rapid[k]["found"] for k in ids),
        "shift_ms_median_endo": float(np.median([rapid[k]["shift_ms"] for k in endo])),
        "mdi_median_endo": float(np.median([rapid[k]["mdi"] for k in endo])),
    }
    pd = {lab: float(np.median([remeasured[lab][k]["pseudo_delta_ms"] for k in endo])) for lab in ("default", "fast20", "fast40")}

    # ---- write
    def wcsv(name, rows):
        keys = []
        for r in rows:
            keys += [k for k in r if k not in keys]
        with open(os.path.join(out_dir, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)

    wcsv("cohort.csv", cohort)
    wcsv("rates_by_group.csv", rates)
    wcsv("derivation_comparison.csv", comp)
    wcsv("distributions.csv", dist)
    wcsv("cutoff_for_95pct_specificity.csv", cut95)
    wcsv("spearman_qrs.csv", spear)
    wcsv("sensitivity.csv", sens)
    json.dump({"n_qc_pass": len(ids), "qc_fail": qc_fail,
               "sublocations_qc_pass": {f"{a} | {b}": n for (a, b), n in sorted(sub.items())},
               "labels_all": {f"{a} | {b}": v for (a, b), v in sorted(all_labels.items(), key=lambda x: str(x))},
               "kruskal_wallis": kw, "rapid_onset": rapid_summary, "pseudo_delta_median_endo_by_fast_frac": pd,
               "settings_main": res[ids[0]]["measures"]["settings"]},
              open(os.path.join(out_dir, "summary.json"), "w"), indent=1, default=str)
    # Per-record table for figures
    rows = []
    for k in ids:
        m = res[k]["measures"]
        rows.append({"id": k, "group": grp[k], "sublocation": res[k]["label"].get("Sublocation") or "",
                     "type": res[k]["label"].get("Type"), "sex": res[k]["label"].get("Gender"),
                     "single_beat": "single-beat template" in res[k]["flags"],
                     "onset_at_window_end": "onset at the baseline window end" in res[k]["flags"],
                     **{x: m[x] for x in MEASURES}, "mdi_daniels_rapid": rapid[k]["mdi"],
                     "rapid_shift_ms": rapid[k]["shift_ms"],
                     **{c: res[k]["criteria"][c] for c in CRITERIA}})
    wcsv("per_record.csv", rows)
    print("done", out_dir)


if __name__ == "__main__":
    main()
