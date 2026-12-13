"""Added analyses E1-E8 of the plan amendment of 5 Dec 2026 (all exploratory, added after results were seen).

Plan: notes/R/2026-10-26-zheng-paper/analysis-plan.md, section "Amendment of 5 Dec 2026".
Nothing here changes the main analysis: the stored results are read, the captured segments are
re-measured with one thing changed at a time, and the narrow (normally conducted) beats of each
strip are measured with the same pipeline as a negative control.

Usage: python3 -I -B added_controls.py RAW_DIR MAIN_RESULTS_JSON CAPTURED_DIR READER_PER_BEAT_CSV OUT_DIR [PKG_DIR]
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import warnings

import numpy as np
from scipy import signal

here = os.path.dirname(os.path.abspath(__file__))
PKG = sys.argv[6] if len(sys.argv) > 6 else "vendor_srsfix"
sys.path.insert(0, os.path.join(here, "vendor"))
sys.path.insert(0, os.path.join(here, PKG))
sys.path.insert(0, here)
import ecg_depth_criteria.measure as M  # noqa: E402
from ecg_depth_criteria import evaluate, from_leads, measure_beat  # noqa: E402
from ecg_depth_criteria.fiducials import Settings, smooth  # noqa: E402
import rapid_onset as ro  # noqa: E402
import score_zheng as sz  # noqa: E402
import summarise_zheng as su  # noqa: E402

FS, MV = 2000.0, 1e-4
PRIMARY = ["berruezo_pdw_ge_34", "berruezo_idt_ge_85", "berruezo_srs_ge_121", "daniels_mdi_ge_055",
           "valles_mdi_ge_045", "valles_idt_ge_90"]
NONSUMMIT = ("RVOT endocardium", "AMC", "Pulmonary cusps", "Aortic cusps")
GROUPS = {"No epicardial access (RVOT endocardium + AMC)": ("RVOT endocardium", "AMC"),
          "RVOT endocardium": ("RVOT endocardium",), "AMC": ("AMC",),
          "Pulmonary cusps": ("Pulmonary cusps",), "Aortic cusps": ("Aortic cusps",),
          "All non-summit": NONSUMMIT}
MAIN_GROUP = "No epicardial access (RVOT endocardium + AMC)"
E4B_MULT = (2, 3, 4)  # E4b: multiples of the frozen absolute-slope level


def idx(t_ms):
    return int(round(t_ms * FS / 1000.0))


def rate(calls):
    n = sum(c is not None for c in calls)
    k = sum(c is True for c in calls)
    lo, hi = su.wilson(k, n)
    return {"k": k, "n": n, "pct": round(100.0 * k / n, 1) if n else math.nan,
            "lo": round(100 * lo, 1), "hi": round(100 * hi, 1)}


def newcombe(k1, n1, k2, n2):
    """Risk difference p1 - p2 in points with the Newcombe hybrid-score 95 % interval (method 10)."""
    p1, p2 = k1 / n1, k2 / n2
    l1, u1 = su.wilson(k1, n1)
    l2, u2 = su.wilson(k2, n2)
    d = p1 - p2
    lo = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return round(100 * d, 1), round(100 * lo, 1), round(100 * hi, 1)


def onset50(ecg, win, end_idx):
    """E3: first sample at or after the baseline-window end from which one of the 12 leads stays
    at least 50 uV from its baseline for 6 ms (2 ms moving average). None when not found."""
    b0, b1 = idx(win[0]), idx(win[1])
    x = ecg - np.median(ecg[:, slice(b0, max(b1, b0 + 1))], axis=1, keepdims=True)
    ok = np.abs(smooth(x, FS, 2.0)) >= 0.05
    n = idx(6.0) + 1
    c = np.pad(ok, [(0, 0), (1, 0)]).astype(np.int64).cumsum(axis=1)
    run = (c[:, n:] - c[:, :-n]) == n
    hits = np.flatnonzero(run[:, b1:end_idx].any(axis=0))
    return b1 + int(hits[0]) if hits.size else None


def pdw_abs(ecg, on, off_pre, level=None):
    """E4: ms from `on` to the first sample from which one precordial lead's absolute slope stays at or
    above `level` (default rapid_onset.S_FROZEN) for SUSTAIN_MS (SMOOTH_MS moving average). NaN when
    there is none. E4b passes 2, 3 and 4 times the frozen level."""
    level = ro.S_FROZEN if level is None else level
    slope = np.abs(np.gradient(ro._smooth(np.asarray(ecg, float), FS, ro.SMOOTH_MS), axis=1)) * FS / 1000.0
    n = int(round(ro.SUSTAIN_MS * FS / 1000.0)) + 1
    ok = np.pad(slope[ro.PRECORDIAL] >= level, [(0, 0), (1, 0)]).astype(np.int64).cumsum(axis=1)
    run = (ok[:, n:] - ok[:, :-n]) == n
    hits = np.flatnonzero(run[:, on:min(off_pre + 1, run.shape[1])].any(axis=0))
    return hits[0] * 1000.0 / FS if hits.size else math.nan


class shifted_offsets:
    """E2: every QRS end found by the package is moved n samples later (capped at the segment end)."""

    def __init__(self, n):
        self.n = n

    def __enter__(self):
        self.orig = M.qrs_offset
        n, orig = self.n, self.orig
        M.qrs_offset = lambda sv, fs, base, s: min(len(sv) - 1, orig(sv, fs, base, s) + n)

    def __exit__(self, *a):
        M.qrs_offset = self.orig


def narrow_template(path):
    """E7: the narrowest beat group of a strip, as a template segment built exactly as score_zheng.process()
    builds the PVC template. Returns (ecg, win, n_beats) or None when that group is the PVC group or has
    fewer than 2 beats."""
    raw = np.loadtxt(path, delimiter=",", skiprows=1)
    y = sz.preprocess(raw * MV, FS)
    y_det = signal.sosfiltfilt(signal.butter(4, sz.DET_LP_HZ, fs=FS, output="sos"), y, axis=0)
    sv = sz.spatial_slope(y_det, FS)
    pk = sz.find_beats(sv, FS)
    if len(pk) == 0:
        return None
    groups = sz.group_beats(y_det, pk, FS)
    noise = 3.0 * float(np.median(sv))
    widths = [float(np.median([sz.beat_width_ms(sv, pk[i], FS, noise) for i in g])) for g in groups]
    valid = [k for k in range(len(groups)) if widths[k] >= sz.MIN_QRS_MS] or list(range(len(groups)))
    multi = [k for k in valid if len(groups[k]) >= 2] or valid
    narrow = min(multi, key=lambda k: widths[k])
    wide_multi = [k for k in multi if widths[k] >= widths[narrow] + sz.WIDE_MS]
    wide_single = [k for k in valid if widths[k] >= widths[narrow] + sz.WIDE_MS]
    if wide_multi:
        pvc = max(wide_multi, key=lambda k: widths[k])
    elif wide_single:
        pvc = max(wide_single, key=lambda k: widths[k])
    else:
        pvc = max(multi, key=lambda k: len(groups[k]))
    if narrow == pvc or len(groups[narrow]) < 2:
        return None
    beats = sz.align(y, sv, [int(pk[i]) for i in groups[narrow]], FS)
    a, b = int(sz.PRE_MS * FS / 1000), int(sz.POST_MS * FS / 1000)
    tmpl = np.median(np.stack([y[p - a: p + b] for p in beats]), axis=0)
    tmpl_det = signal.sosfiltfilt(signal.butter(4, sz.DET_LP_HZ, fs=FS, output="sos"), tmpl, axis=0)
    sv_t = sz.spatial_slope(tmpl_det, FS)
    on0, _ = sz.rough_onset(sv_t, a, FS)
    s0 = max(0, on0 - int(sz.SEG_PRE_MS * FS / 1000))
    s1 = min(len(tmpl), on0 + int(sz.SEG_POST_MS * FS / 1000))
    nxt = [int(pk[j + 1]) - int(pk[j]) for j in groups[narrow] if j + 1 < len(pk)]
    if nxt:
        s1 = min(s1, a + min(nxt) - int(0.08 * FS))
    seg = tmpl[s0:s1]
    ecg = from_leads({k: seg[:, sz.FILE_LEADS.index(k)] for k in sz.FILE_LEADS})
    on0_ms = (on0 - s0) * 1000.0 / FS
    win = (on0_ms - sz.BASE_GAP_MS - sz.BASE_LEN_MS, on0_ms - sz.BASE_GAP_MS)
    return ecg, win, len(beats)


def wcsv(path, rows):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def quart(v):
    v = np.array([x for x in v if x is not None and np.isfinite(x)], float)
    if not len(v):
        return {"n": 0}
    q1, md, q3 = np.percentile(v, [25, 50, 75])
    return {"n": int(len(v)), "median": round(float(md), 2), "q1": round(float(q1), 2), "q3": round(float(q3), 2),
            "mean": round(float(v.mean()), 2), "sd": round(float(v.std(ddof=1)), 2) if len(v) > 1 else math.nan}


def main():
    raw_dir, main_json, cap_dir, reader_csv, out_dir = sys.argv[1:6]
    os.makedirs(out_dir, exist_ok=True)
    res = json.load(open(main_json))
    ids = sorted(k for k, v in res.items() if not su.qc(v))
    assert len(ids) == 316, len(ids)
    grp = {k: su.group_of(res[k]["label"]) for k in ids}

    def members(g, pool=None):
        return [k for k in (ids if pool is None else pool) if grp[k] in GROUPS[g]]

    seg = {}
    for k in ids:
        z = np.load(os.path.join(cap_dir, f"{k}.npz"))
        seg[k] = (z["ecg"], tuple(float(w) for w in z["win"]))

    # ---- re-measurements (one change at a time)
    variants = {}  # label -> {id: measures}
    per = {}       # per-record extras
    undefined50 = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for lab in ("default", "fast20", "fast40", "on+5", "on+10", "off+10", "on+10 off+10", "onset50"):
            variants[lab] = {}
        for k in ids:
            ecg, win = seg[k]
            m0 = measure_beat(ecg, FS, baseline_window_ms=win, settings=Settings())
            sv = res[k]["measures"]
            assert abs(m0["pseudo_delta_ms"] - sv["pseudo_delta_ms"]) < 1e-9 and \
                abs(m0["mdi_daniels"] - sv["mdi_daniels"]) < 1e-9 and abs(m0["onset_ms"] - sv["onset_ms"]) < 1e-9, k
            variants["default"][k] = m0
            variants["fast20"][k] = measure_beat(ecg, FS, baseline_window_ms=win, settings=Settings(fast_frac=0.20))
            variants["fast40"][k] = measure_beat(ecg, FS, baseline_window_ms=win, settings=Settings(fast_frac=0.40))
            on = m0["onset_ms"]
            variants["on+5"][k] = measure_beat(ecg, FS, baseline_window_ms=win, onset_ms=on + 5.0)
            variants["on+10"][k] = measure_beat(ecg, FS, baseline_window_ms=win, onset_ms=on + 10.0)
            with shifted_offsets(idx(10.0)):
                variants["off+10"][k] = measure_beat(ecg, FS, baseline_window_ms=win)
                variants["on+10 off+10"][k] = measure_beat(ecg, FS, baseline_window_ms=win, onset_ms=on + 10.0)
            end_i = idx(min(m0["offset_precordial_ms"], m0["offset_any_lead_ms"]))
            o50 = onset50(ecg, win, end_i)
            if o50 is None:
                undefined50 += 1
                o50 = idx(on)
            m50 = measure_beat(ecg, FS, baseline_window_ms=win, onset_ms=o50 * 1000.0 / FS)
            variants["onset50"][k] = m50
            off_pre = idx(m0["offset_precordial_ms"])
            per[k] = {
                "id": k, "group": grp[k], "rbbb_like": bool(m0["rbbb_like"]),
                "onset_at_window_end": "onset at the baseline window end" in res[k]["flags"],
                "qrs_any_ms": m0["qrs_duration_any_lead_ms"],
                "onset50_minus_detected_ms": o50 * 1000.0 / FS - on,
                "pdw_main_ms": m0["pseudo_delta_ms"],
                "pdw_fast20_ms": variants["fast20"][k]["pseudo_delta_ms"],
                "pdw_fast40_ms": variants["fast40"][k]["pseudo_delta_ms"],
                "pdw_main_from_onset50_ms": m50["pseudo_delta_ms"],
                "pdw_abs_ms": pdw_abs(ecg, idx(on), off_pre),
                "pdw_abs_from_onset50_ms": pdw_abs(ecg, o50, off_pre),
                "mdi_daniels": m0["mdi_daniels"], "mdi_daniels_onset50": m50["mdi_daniels"],
            }
            for mult in E4B_MULT:
                per[k][f"pdw_abs_x{mult}_ms"] = pdw_abs(ecg, idx(on), off_pre, mult * ro.S_FROZEN)
    calls = {lab: {k: evaluate(m) for k, m in d.items()} for lab, d in variants.items()}
    base = calls["default"]
    for k in ids:
        assert all(base[k][c] == res[k]["criteria"][c] for c in PRIMARY), k

    def ge34(v):
        return None if (v is None or not np.isfinite(v)) else bool(v >= 34.0)

    # ---- E2, E3, E8 and S8 in one table: primary rates under each variant
    shift_rows = []

    def add(label, cb, pool=None, crits=PRIMARY):
        for g in (MAIN_GROUP, "All non-summit"):
            m = members(g, pool)
            for c in crits:
                shift_rows.append({"analysis": label, "group": g, "criterion": c, **rate([cb[k][c] for k in m])})

    add("Main", base)
    add("E2 onset 5 ms later", calls["on+5"])
    add("E2 onset 10 ms later", calls["on+10"])
    add("E2 both QRS ends 10 ms later", calls["off+10"])
    add("E2 onset 10 ms later and both QRS ends 10 ms later", calls["on+10 off+10"])
    add("E3 onset at 50 uV for 6 ms in any lead", calls["onset50"])
    add("E8 QRS (any lead) above 200 ms dropped", base, [k for k in ids if per[k]["qrs_any_ms"] <= 200.0])
    wcsv(os.path.join(out_dir, "E2_E3_E8_rates.csv"), shift_rows)

    # ---- E4: pseudo-delta under each end rule and onset
    pdw_rules = {"main rule (30 % of steepest precordial slope)": "pdw_main_ms",
                 "20 % of steepest slope (S8)": "pdw_fast20_ms", "40 % of steepest slope (S8)": "pdw_fast40_ms",
                 "main rule from the 50 uV onset (E3)": "pdw_main_from_onset50_ms",
                 "absolute slope 0.008 mV/ms (E4), detected onset": "pdw_abs_ms",
                 "absolute slope 0.008 mV/ms (E4), 50 uV onset": "pdw_abs_from_onset50_ms"}
    e4 = []
    for g in GROUPS:
        m = members(g)
        for lab, col in pdw_rules.items():
            v = [per[k][col] for k in m]
            r = rate([ge34(x) for x in v])
            e4.append({"group": g, "pseudo_delta_end_rule": lab, **{"pdw_" + a: b for a, b in quart(v).items()},
                       "undefined": sum(1 for x in v if not np.isfinite(x)),
                       "ge34_k": r["k"], "ge34_n": r["n"], "ge34_pct": r["pct"], "ge34_lo": r["lo"], "ge34_hi": r["hi"]})
    wcsv(os.path.join(out_dir, "E4_pseudo_delta_by_rule.csv"), e4)

    # ---- E5: V1 pattern
    e5 = []
    for g in (MAIN_GROUP, "RVOT endocardium", "AMC", "Pulmonary cusps", "Aortic cusps", "All non-summit"):
        for pat, flag in (("RBBB-like (net V1 > 0)", True), ("LBBB-like (net V1 <= 0)", False)):
            m = [k for k in members(g) if per[k]["rbbb_like"] is flag]
            for c in PRIMARY:
                e5.append({"group": g, "v1_pattern": pat, "n_records": len(m), "criterion": c,
                           **rate([base[k][c] for k in m])})
            r = rate([ge34(per[k]["pdw_abs_ms"]) for k in m])
            e5.append({"group": g, "v1_pattern": pat, "n_records": len(m),
                       "criterion": "pseudo-delta >= 34 ms, absolute-slope end (E4)", **r})
    wcsv(os.path.join(out_dir, "E5_v1_pattern.csv"), e5)

    # ---- E1: rates beside comparators, risk differences with Newcombe intervals (no tests)
    main_ids = members(MAIN_GROUP)

    def kn(c, cb=base):
        r = rate([cb[k][c] for k in main_ids])
        return r["k"], r["n"]

    rapid = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in ids:
            ecg, win = seg[k]
            m0 = variants["default"][k]
            rapid[k] = ro.rapid_onset_mdi(ecg, FS, idx(m0["onset_ms"]), idx(m0["offset_any_lead_ms"]),
                                          baseline=(idx(win[0]), idx(win[1])))["mdi"]
    k_rapid = sum(rapid[k] >= 0.55 for k in main_ids)
    r_abs = rate([ge34(per[k]["pdw_abs_ms"]) for k in main_ids])
    here_counts = {
        "Pseudo-delta >= 34 ms (main rule)": kn("berruezo_pdw_ge_34"),
        "Pseudo-delta >= 34 ms (absolute-slope end, E4)": (r_abs["k"], r_abs["n"]),
        "IDT >= 85 ms": kn("berruezo_idt_ge_85"),
        "Shortest RS >= 121 ms": kn("berruezo_srs_ge_121"),
        "Daniels MDI >= 0.55 (package onset)": kn("daniels_mdi_ge_055"),
        "Daniels MDI >= 0.55 (rapid-deflection onset, S4)": (k_rapid, len(main_ids)),
        "Valles MDI >= 0.45": kn("valles_mdi_ge_045"),
        "Valles IDT >= 90 ms": kn("valles_idt_ge_90"),
    }
    comparators = [  # (criterion here, comparator, k, n, how the count is known)
        ("Pseudo-delta >= 34 ms (main rule)", "Berruezo 2004, 27 endocardially ablated VTs", 1, 27, "reconstructed from 95 %; lower of two possible counts"),
        ("Pseudo-delta >= 34 ms (main rule)", "Berruezo 2004, 27 endocardially ablated VTs", 2, 27, "reconstructed from 95 %; higher of two possible counts"),
        ("Pseudo-delta >= 34 ms (main rule)", "Valles 2010 re-test, 67 endocardial pace maps", 25, 67, "reconstructed from 63 %"),
        ("Pseudo-delta >= 34 ms (main rule)", "Hamon 2016, 82 endocardial PVCs, two readers", 10, 82, "reconstructed from 87.8 %"),
        ("Pseudo-delta >= 34 ms (absolute-slope end, E4)", "Berruezo 2004, 27 endocardially ablated VTs", 1, 27, "reconstructed from 95 %; lower of two possible counts"),
        ("Pseudo-delta >= 34 ms (absolute-slope end, E4)", "Berruezo 2004, 27 endocardially ablated VTs", 2, 27, "reconstructed from 95 %; higher of two possible counts"),
        ("Pseudo-delta >= 34 ms (absolute-slope end, E4)", "Valles 2010 re-test, 67 endocardial pace maps", 25, 67, "reconstructed from 63 %"),
        ("Pseudo-delta >= 34 ms (absolute-slope end, E4)", "Hamon 2016, 82 endocardial PVCs, two readers", 10, 82, "reconstructed from 87.8 %"),
        ("IDT >= 85 ms", "Berruezo 2004, 27 endocardially ablated VTs", 2, 27, "reconstructed from 90 %; lower of two possible counts"),
        ("IDT >= 85 ms", "Berruezo 2004, 27 endocardially ablated VTs", 3, 27, "reconstructed from 90 %; higher of two possible counts"),
        ("IDT >= 85 ms", "Valles 2010 re-test, 67 endocardial pace maps", 20, 67, "reconstructed from 70 %"),
        ("Shortest RS >= 121 ms", "Berruezo 2004, 27 endocardially ablated VTs", 4, 27, "reconstructed from 85 %"),
        ("Shortest RS >= 121 ms", "Valles 2010 re-test, 67 endocardial pace maps", 29, 67, "reconstructed from 57 %"),
        ("Daniels MDI >= 0.55 (package onset)", "Daniels 2006, non-epicardial idiopathic VAs", 1, 77, "1 false positive at 98.7 %; group size 75 to 79, 77 used"),
        ("Daniels MDI >= 0.55 (package onset)", "Valles 2010 re-test, 67 endocardial pace maps", 7, 67, "reconstructed from 89 %; lower of two possible counts"),
        ("Daniels MDI >= 0.55 (package onset)", "Valles 2010 re-test, 67 endocardial pace maps", 8, 67, "reconstructed from 89 %; higher of two possible counts"),
        ("Daniels MDI >= 0.55 (package onset)", "Hamon 2016, 82 endocardial PVCs, two readers", 8, 82, "reconstructed from 90.2 %"),
        ("Daniels MDI >= 0.55 (package onset)", "Chang 2020, 102 outflow PVCs ablated away from the distal GCV, read at 25 mm/s", 31, 102, "reconstructed from 69.6 %"),
        ("Daniels MDI >= 0.55 (rapid-deflection onset, S4)", "Daniels 2006, non-epicardial idiopathic VAs", 1, 77, "1 false positive at 98.7 %; group size 75 to 79, 77 used"),
        ("Daniels MDI >= 0.55 (rapid-deflection onset, S4)", "Hamon 2016, 82 endocardial PVCs, two readers", 8, 82, "reconstructed from 90.2 %"),
        ("Daniels MDI >= 0.55 (rapid-deflection onset, S4)", "Chang 2020, 102 outflow PVCs ablated away from the distal GCV, read at 25 mm/s", 31, 102, "reconstructed from 69.6 %"),
        ("Valles MDI >= 0.45", "Valles 2010, 67 endocardial pace maps", 17, 67, "reconstructed from 75 %"),
        ("Valles IDT >= 90 ms", "Valles 2010, 67 endocardial pace maps", 14, 67, "reconstructed from 79 %"),
    ]
    e1 = []
    for crit, comp, k2, n2, how in comparators:
        k1, n1 = here_counts[crit]
        l1, u1 = su.wilson(k1, n1)
        l2, u2 = su.wilson(k2, n2)
        d, dl, dh = newcombe(k1, n1, k2, n2)
        e1.append({"criterion": crit, "here_k": k1, "here_n": n1, "here_pct": round(100 * k1 / n1, 1),
                   "here_lo": round(100 * l1, 1), "here_hi": round(100 * u1, 1), "comparator": comp,
                   "comp_k": k2, "comp_n": n2, "comp_pct": round(100 * k2 / n2, 1), "comp_lo": round(100 * l2, 1),
                   "comp_hi": round(100 * u2, 1), "count_source": how,
                   "difference_points": d, "diff_lo": dl, "diff_hi": dh})
    wcsv(os.path.join(out_dir, "E1_rates_beside_comparators.csv"), e1)

    # ---- E6: the 40 records read on 19 Oct (reader onset and reader end)
    e6_rows, e6 = [], {}
    readers = list(csv.DictReader(open(reader_csv)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for r in readers:
            k = r["record"]
            if k not in seg or r["unreadable"] == "True":
                e6_rows.append({"record": k, "used": False})
                continue
            ecg, win = seg[k]
            s0_ms = res[k]["segment_start_in_template"] * 1000.0 / FS
            m0 = variants["default"][k]
            assert abs(float(r["pkg_onset"]) - (s0_ms + m0["onset_ms"])) < 1e-6, k
            on_r, off_r = float(r["reader_onset"]) - s0_ms, float(r["reader_end"]) - s0_ms
            mr = measure_beat(ecg, FS, baseline_window_ms=win, onset_ms=on_r, offset_ms=off_r)
            mr20 = measure_beat(ecg, FS, baseline_window_ms=win, onset_ms=on_r, offset_ms=off_r, settings=Settings(fast_frac=0.20))
            mr40 = measure_beat(ecg, FS, baseline_window_ms=win, onset_ms=on_r, offset_ms=off_r, settings=Settings(fast_frac=0.40))
            cr = evaluate(mr)
            pa = pdw_abs(ecg, idx(on_r), idx(off_r))
            row = {"record": k, "used": True, "group": grp[k], "in_main_group": grp[k] in GROUPS[MAIN_GROUP],
                   "onset_auto_minus_reader_ms": m0["onset_ms"] - on_r,
                   "end_any_auto_minus_reader_ms": m0["offset_any_lead_ms"] - off_r,
                   "end_precordial_auto_minus_reader_ms": m0["offset_precordial_ms"] - off_r}
            for key in ("qrs_duration_any_lead_ms", "pseudo_delta_ms", "idt_v2_ms", "srs_ms", "mdi_daniels", "mdi_valles"):
                row[key + "_auto"] = m0[key]
                row[key + "_reader"] = mr[key]
            row.update(pdw_fast20_reader=mr20["pseudo_delta_ms"], pdw_fast40_reader=mr40["pseudo_delta_ms"],
                       pdw_fast20_auto=variants["fast20"][k]["pseudo_delta_ms"],
                       pdw_fast40_auto=variants["fast40"][k]["pseudo_delta_ms"],
                       pdw_abs_auto=per[k]["pdw_abs_ms"], pdw_abs_reader=pa)
            for c in PRIMARY:
                row[c + "_auto"] = base[k][c]
                row[c + "_reader"] = cr[c]
            e6_rows.append(row)
    used = [r for r in e6_rows if r.get("used")]
    for name, pool in (("all read records", used), ("read records in the main group", [r for r in used if r["in_main_group"]])):
        s = {"n": len(pool)}
        for key in ("onset_auto_minus_reader_ms", "end_any_auto_minus_reader_ms", "end_precordial_auto_minus_reader_ms"):
            s[key] = quart([r[key] for r in pool])
        for key in ("qrs_duration_any_lead_ms", "pseudo_delta_ms", "idt_v2_ms", "srs_ms", "mdi_daniels", "mdi_valles"):
            d = [r[key + "_auto"] - r[key + "_reader"] for r in pool
                 if r[key + "_auto"] is not None and r[key + "_reader"] is not None
                 and np.isfinite(r[key + "_auto"]) and np.isfinite(r[key + "_reader"])]
            s[key + "_auto_minus_reader"] = quart(d)
        s["calls"] = {}
        for c in PRIMARY:
            a = [r[c + "_auto"] for r in pool]
            b = [r[c + "_reader"] for r in pool]
            both = [(x, y) for x, y in zip(a, b) if x is not None and y is not None]
            s["calls"][c] = {"auto_positive": sum(x for x, _ in both), "reader_marks_positive": sum(y for _, y in both),
                             "n": len(both), "changed": sum(x != y for x, y in both),
                             "positive_to_negative": sum(x and not y for x, y in both),
                             "negative_to_positive": sum(y and not x for x, y in both)}
        for lab, ka, kr in (("pdw_fast20", "pdw_fast20_auto", "pdw_fast20_reader"), ("pdw_fast40", "pdw_fast40_auto", "pdw_fast40_reader"),
                            ("pdw_abs", "pdw_abs_auto", "pdw_abs_reader")):
            s[lab + "_ge34"] = {"auto_marks": sum(1 for r in pool if ge34(r[ka])), "reader_marks": sum(1 for r in pool if ge34(r[kr])),
                                "n": len(pool)}
        e6[name] = s
    wcsv(os.path.join(out_dir, "E6_reader_marks_per_record.csv"), e6_rows)

    # ---- E7: negative control on the narrow (normally conducted) beats of the same strips
    e7_rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in ids:
            try:
                t = narrow_template(os.path.join(raw_dir, f"{k}.csv"))
            except Exception as e:  # recorded, not hidden
                e7_rows.append({"id": k, "group": grp[k], "status": f"error: {type(e).__name__}: {e}"})
                continue
            if t is None:
                e7_rows.append({"id": k, "group": grp[k], "status": "no separate narrow group of 2+ beats"})
                continue
            ecg, win, nb = t
            try:
                m = measure_beat(ecg, FS, baseline_window_ms=win, settings=Settings())
                m20 = measure_beat(ecg, FS, baseline_window_ms=win, settings=Settings(fast_frac=0.20))
                m40 = measure_beat(ecg, FS, baseline_window_ms=win, settings=Settings(fast_frac=0.40))
            except Exception as e:
                e7_rows.append({"id": k, "group": grp[k], "status": f"error: {type(e).__name__}: {e}", "n_beats": nb})
                continue
            c = evaluate(m)
            end_i = idx(min(m["offset_precordial_ms"], m["offset_any_lead_ms"]))
            o50 = onset50(ecg, win, end_i)
            row = {"id": k, "group": grp[k], "status": "ok", "n_beats": nb,
                   "onset_at_window_end": bool(m["onset_ms"] - win[1] < 0.6),
                   "qrs_any_ms": m["qrs_duration_any_lead_ms"], "pdw_main_ms": m["pseudo_delta_ms"],
                   "pdw_fast20_ms": m20["pseudo_delta_ms"], "pdw_fast40_ms": m40["pseudo_delta_ms"],
                   "pdw_abs_ms": pdw_abs(ecg, idx(m["onset_ms"]), idx(m["offset_precordial_ms"])),
                   "pdw_abs_from_onset50_ms": pdw_abs(ecg, o50, idx(m["offset_precordial_ms"])) if o50 is not None else math.nan,
                   "onset50_minus_detected_ms": (o50 * 1000.0 / FS - m["onset_ms"]) if o50 is not None else math.nan,
                   "idt_v2_ms": m["idt_v2_ms"], "srs_ms": m["srs_ms"], "mdi_daniels": m["mdi_daniels"],
                   "mdi_valles": m["mdi_valles"], "rbbb_like": bool(m["rbbb_like"])}
            row.update({c_: c[c_] for c_ in PRIMARY})
            for mult in E4B_MULT:
                row[f"pdw_abs_x{mult}_ms"] = pdw_abs(ecg, idx(m["onset_ms"]), idx(m["offset_precordial_ms"]), mult * ro.S_FROZEN)
            e7_rows.append(row)
    wcsv(os.path.join(out_dir, "E7_narrow_beats_per_record.csv"), e7_rows)
    ok7 = [r for r in e7_rows if r["status"] == "ok"]
    kept = [r for r in ok7 if r["qrs_any_ms"] < 120.0]
    e7 = {"qc_pass_records": len(ids), "with_separate_narrow_group": len(ok7),
          "errors_or_no_group": len(e7_rows) - len(ok7), "kept_qrs_under_120": len(kept),
          "dropped_qrs_120_or_more": len(ok7) - len(kept),
          "qrs_any_ms": quart([r["qrs_any_ms"] for r in kept]),
          "n_beats_median": float(np.median([r["n_beats"] for r in kept])) if kept else None,
          "onset_at_window_end": sum(r["onset_at_window_end"] for r in kept), "pseudo_delta": {}, "criteria": {}}
    for lab, col in (("main rule (30 %)", "pdw_main_ms"), ("20 %", "pdw_fast20_ms"), ("40 %", "pdw_fast40_ms"),
                     ("absolute slope (E4), detected onset", "pdw_abs_ms"),
                     ("absolute slope (E4), 50 uV onset", "pdw_abs_from_onset50_ms")):
        v = [r[col] for r in kept]
        e7["pseudo_delta"][lab] = {**quart(v), "undefined": sum(1 for x in v if not np.isfinite(x)),
                                   "ge34": rate([ge34(x) for x in v])}
    for c_ in PRIMARY:
        e7["criteria"][c_] = rate([r[c_] for r in kept])
    for col in ("idt_v2_ms", "srs_ms", "mdi_daniels", "mdi_valles"):
        e7[col] = quart([r[col] for r in kept])

    # ---- E4b: absolute-slope level swept at 1x to 4x the frozen value (PVC templates and narrow beats)
    e4b = []
    for mult in (1,) + E4B_MULT:
        col = "pdw_abs_ms" if mult == 1 else f"pdw_abs_x{mult}_ms"
        pools = [(g, [per[k][col] for k in members(g)]) for g in GROUPS]
        pools.append(("Normally conducted beats (E7, QRS under 120 ms)", [r[col] for r in kept]))
        for g, v in pools:
            r = rate([ge34(x) for x in v])
            e4b.append({"level_mV_per_ms": round(mult * ro.S_FROZEN, 3), "group": g,
                        **{"pdw_" + a: b for a, b in quart(v).items()},
                        "undefined": sum(1 for x in v if not np.isfinite(x)),
                        "ge34_k": r["k"], "ge34_n": r["n"], "ge34_pct": r["pct"], "ge34_lo": r["lo"], "ge34_hi": r["hi"]})
    wcsv(os.path.join(out_dir, "E4b_absolute_slope_levels.csv"), e4b)

    # ---- per-record extras and summary
    wcsv(os.path.join(out_dir, "per_record_added.csv"), [per[k] for k in ids])
    summary = {
        "package": PKG, "n_qc_pass": len(ids), "n_main_group": len(main_ids),
        "E3": {"onset50_not_found": undefined50,
               "onset50_minus_detected_ms_main_group": quart([per[k]["onset50_minus_detected_ms"] for k in main_ids]),
               "onset50_minus_detected_ms_all_non_summit": quart([per[k]["onset50_minus_detected_ms"] for k in members("All non-summit")]),
               "onset50_before_detected": sum(per[k]["onset50_minus_detected_ms"] < 0 for k in ids)},
        "E5": {"rbbb_like_by_group": {g: {"rbbb_like": sum(per[k]["rbbb_like"] for k in members(g)), "n": len(members(g))} for g in GROUPS}},
        "E6": e6, "E7": e7,
        "E8": {"dropped_qrs_above_200": [k for k in ids if per[k]["qrs_any_ms"] > 200.0],
               "dropped_in_main_group": sum(1 for k in main_ids if per[k]["qrs_any_ms"] > 200.0)},
        "S4_rapid_onset_mdi_ge_055_main_group": {"k": int(k_rapid), "n": len(main_ids)},
        "rapid_onset_constants": {"S_mV_per_ms": ro.S_FROZEN, "smooth_ms": ro.SMOOTH_MS, "sustain_ms": ro.SUSTAIN_MS},
    }
    json.dump(summary, open(os.path.join(out_dir, "summary_added.json"), "w"), indent=1, default=str)
    print("done", out_dir)


if __name__ == "__main__":
    main()
