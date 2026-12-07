"""Score the Zheng 2020 outflow-tract PVC ECGs with ecg_depth_criteria 0.3.0.

Per record: filter, find beats, group them by morphology, take the widest
group as the PVC, median-average its aligned beats, then measure the template
with measure_beat (detected onset, baseline window just before the QRS) and
score it with evaluate().

Usage: python3 score_zheng.py DATA_DIR DIAGNOSIS_JSON OUT_DIR --fs HZ --mv-per-unit X
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import warnings

import numpy as np
from scipy import signal

from ecg_depth_criteria import evaluate, from_leads, measure_beat
from ecg_depth_criteria.fiducials import Settings
from ecg_depth_criteria.leads import INDEPENDENT, LEADS

FILE_LEADS = "aVF,aVL,aVR,I,II,III,V1,V2,V3,V4,V5,V6".split(",")

# Preprocessing (this script's choices, not from the papers).
HP_HZ, LP_HZ, NOTCH_HZ = 0.5, 150.0, 50.0
CORR_MIN = 0.85          # beats join a group when their QRS correlation is at least this
PRE_MS, POST_MS = 250, 450  # template span around the beat's slope peak
SEG_PRE_MS, SEG_POST_MS = 120, 330  # segment passed to measure_beat, around the rough onset
BASE_LEN_MS, BASE_GAP_MS = 40, 10
DET_LP_HZ = 40.0         # low-pass for beat finding and grouping only
MIN_QRS_MS = 50.0        # narrower beat groups are treated as artefact
ONSET_FRAC = 0.05        # rough onset: slope below this fraction of its peak
GAP_MS = 10.0            # dips in the slope shorter than this stay inside the QRS
WIDE_MS = 20.0           # a PVC group is at least this much wider than the narrowest group   # baseline window: 40 ms ending 10 ms before the rough onset


def preprocess(x: np.ndarray, fs: float) -> np.ndarray:
    sos = signal.butter(2, [HP_HZ, LP_HZ], btype="bandpass", fs=fs, output="sos")
    y = signal.sosfiltfilt(sos, x, axis=0)
    b, a = signal.iirnotch(NOTCH_HZ, 30.0, fs=fs)
    return signal.filtfilt(b, a, y, axis=0)


def spatial_slope(y: np.ndarray, fs: float) -> np.ndarray:
    """Combined absolute slope of the 8 independent leads, 10 ms smoothing."""
    cols = [FILE_LEADS.index(k) for k in INDEPENDENT]
    d = np.diff(y[:, cols], axis=0, prepend=y[:1, cols]) * fs / 1000.0  # units per ms
    sv = np.sqrt((d ** 2).sum(axis=1))
    w = max(1, int(round(0.010 * fs)))
    return np.convolve(sv, np.ones(w) / w, mode="same")


def find_beats(sv: np.ndarray, fs: float) -> np.ndarray:
    thr = 0.35 * np.percentile(sv, 99.5)
    pk, _ = signal.find_peaks(sv, height=thr, distance=int(0.25 * fs))
    lo, hi = int(PRE_MS * fs / 1000), int(POST_MS * fs / 1000)
    return pk[(pk >= lo) & (pk < len(sv) - hi)]


def walk(sv: np.ndarray, i: int, thr: float, gap: int, step: int, stop: int) -> int:
    """From i, step until sv has stayed at or below thr for gap samples (or stop).
    The gap keeps dips inside the QRS, such as the apex of a monophasic wave
    where every lead's slope is near zero, from ending the walk early."""
    last = i
    while (i - stop) * step < 0:
        i += step
        if sv[i] > thr:
            last = i
        elif abs(i - last) >= gap:
            break
    return last


def beat_width_ms(sv: np.ndarray, p: int, fs: float, noise: float = 0.0) -> float:
    """Rough QRS width. The core runs from the first to the last sample within
    200 ms of the peak where the slope reaches 30% of it; it is then extended
    outward while the slope stays above 10% of the peak (dips under GAP_MS kept)."""
    w = int(0.20 * fs)
    lo, hi = max(0, p - w), min(len(sv) - 1, p + w)
    core = np.flatnonzero(sv[lo : hi + 1] >= 0.30 * sv[p]) + lo
    thr, gap = max(0.10 * sv[p], noise), int(GAP_MS * fs / 1000)
    a = walk(sv, int(core[0]), thr, gap, -1, lo)
    b = walk(sv, int(core[-1]), thr, gap, +1, hi)
    return (b - a) * 1000.0 / fs


def group_beats(y: np.ndarray, pk: np.ndarray, fs: float) -> list:
    cols = [FILE_LEADS.index(k) for k in INDEPENDENT]
    a, b = int(0.08 * fs), int(0.16 * fs)
    feats = []
    for p in pk:
        f = y[p - a : p + b, cols].T.ravel()
        f = f - f.mean()
        feats.append(f / (np.linalg.norm(f) + 1e-12))
    feats = np.array(feats)
    groups: list[list[int]] = []
    for i in range(len(pk)):
        for g in groups:
            if float(feats[i] @ feats[g[0]]) >= CORR_MIN:
                g.append(i)
                break
        else:
            groups.append([i])
    return groups


def align(y: np.ndarray, sv: np.ndarray, beats: list, fs: float) -> list:
    """Shift each beat (within 10 ms) to best match the first beat's slope trace."""
    a, b, m = int(0.08 * fs), int(0.16 * fs), int(0.010 * fs)
    ref = sv[beats[0] - a : beats[0] + b]
    out = []
    for p in beats:
        best, sh = -np.inf, 0
        for s in range(-m, m + 1):
            seg = sv[p + s - a : p + s + b]
            if len(seg) != len(ref):
                continue
            c = float(np.dot(seg - seg.mean(), ref - ref.mean()))
            if c > best:
                best, sh = c, s
        out.append(p + sh)
    return out


def rough_onset(sv_t: np.ndarray, centre: int, fs: float) -> tuple:
    """Start of the QRS in a template. The first sample within 150 ms before to
    80 ms after the centre where the slope reaches 30% of its peak there is the
    first upstroke; from it, walk back until the slope has stayed below
    ONSET_FRAC of the peak (or 3x the noise, if higher) for GAP_MS, never more
    than 200 ms. Noise = mean slope of the flattest 40 ms in the 400 ms before."""
    lo, hi = max(0, centre - int(0.15 * fs)), centre + int(0.08 * fs)
    pk = float(sv_t[lo:hi].max())
    first = lo + int(np.flatnonzero(sv_t[lo:hi] >= 0.30 * pk)[0])
    L = int(0.040 * fs)
    pre = sv_t[max(0, first - int(0.40 * fs)) : first]
    noise = min(float(pre[e - L : e].mean()) for e in range(L, len(pre) + 1)) if len(pre) >= L else 0.0
    thr = max(ONSET_FRAC * pk, 3.0 * noise)
    stop = max(0, first - int(0.20 * fs))
    i = walk(sv_t, first, thr, int(GAP_MS * fs / 1000), -1, stop)
    return i, i <= stop + int(GAP_MS * fs / 1000)


def process(path: str, fs: float, mv_per_unit: float) -> dict:
    raw = np.loadtxt(path, delimiter=",", skiprows=1)
    y = preprocess(raw * mv_per_unit, fs)
    # Beat finding, grouping and widths use a 40 Hz low-passed copy, which damps
    # pacing spikes and other sharp artefacts; templates use y.
    y_det = signal.sosfiltfilt(signal.butter(4, DET_LP_HZ, fs=fs, output="sos"), y, axis=0)
    sv = spatial_slope(y_det, fs)
    pk = find_beats(sv, fs)
    out = {"n_samples": int(len(raw)), "duration_s": len(raw) / fs, "n_beats": int(len(pk))}
    if len(pk) == 0:
        out["status"] = "no beats found"
        return out
    groups = group_beats(y_det, pk, fs)
    noise = 3.0 * float(np.median(sv))  # slope noise floor of the whole strip
    widths = [float(np.median([beat_width_ms(sv, pk[i], fs, noise) for i in g])) for g in groups]
    # PVC = the widest group of 2+ beats that is at least WIDE_MS wider than the
    # narrowest group of 2+ beats; failing that the widest single beat that is;
    # failing that (VT, or no sinus beat in the strip) the largest group, flagged.
    # Groups narrower than MIN_QRS_MS are spikes or artefact, not QRS complexes.
    valid = [k for k in range(len(groups)) if widths[k] >= MIN_QRS_MS] or list(range(len(groups)))
    multi = [k for k in valid if len(groups[k]) >= 2] or valid
    narrow = min(multi, key=lambda k: widths[k])
    flags = []
    wide_multi = [k for k in multi if widths[k] >= widths[narrow] + WIDE_MS]
    wide_single = [k for k in valid if widths[k] >= widths[narrow] + WIDE_MS]
    if wide_multi:
        pvc = max(wide_multi, key=lambda k: widths[k])
    elif wide_single:
        pvc = max(wide_single, key=lambda k: widths[k])
    else:
        pvc = max(multi, key=lambda k: len(groups[k]))
        flags.append("no group clearly wider than the narrowest")
    if len(groups[pvc]) == 1:
        flags.append("single-beat template")
    beats = align(y, sv, [int(pk[i]) for i in groups[pvc]], fs)
    rr = np.diff(pk) * 1000.0 / fs
    out.update(
        n_groups=len(groups),
        group_sizes=[len(g) for g in groups],
        group_widths_ms=[round(w, 1) for w in widths],
        pvc_group=pvc,
        n_pvc_beats=len(beats),
        pvc_width_ms=round(widths[pvc], 1),
        narrowest_width_ms=round(widths[narrow], 1),
        median_rr_ms=round(float(np.median(rr)), 1) if len(rr) else None,
    )
    a, b = int(PRE_MS * fs / 1000), int(POST_MS * fs / 1000)
    if narrow != pvc:
        # Sinus (narrowest group) amplitudes in mV for the unit check: S in V1, R in V5,
        # from a baseline 40 ms wide ending 60 ms before the slope peak.
        sb = align(y, sv, [int(pk[i]) for i in groups[narrow]], fs)
        st = np.median(np.stack([y[p - a : p + b] for p in sb]), axis=0)
        z = st - np.median(st[a - int(0.10 * fs) : a - int(0.06 * fs)], axis=0)
        q = z[a - int(0.06 * fs) : a + int(0.08 * fs)]
        sv1 = -float(q[:, FILE_LEADS.index("V1")].min())
        rv5 = float(q[:, FILE_LEADS.index("V5")].max())
        out["sinus"] = {"n_beats": len(sb), "s_v1_mv": sv1, "r_v5_mv": rv5, "sokolow_mv": sv1 + rv5,
                        "r_ii_mv": float(q[:, FILE_LEADS.index("II")].max())}
    stack = np.stack([y[p - a : p + b] for p in beats])
    tmpl = np.median(stack, axis=0)  # (n, 12) in file lead order
    # Localise the QRS on a 40 Hz copy of the template (spikes and noise damped).
    tmpl_det = signal.sosfiltfilt(signal.butter(4, DET_LP_HZ, fs=fs, output="sos"), tmpl, axis=0)
    sv_t = spatial_slope(tmpl_det, fs)
    on0, capped = rough_onset(sv_t, a, fs)
    if capped:
        flags.append("rough onset capped at 200 ms before the slope peak")
    s0 = max(0, on0 - int(SEG_PRE_MS * fs / 1000))
    s1 = min(len(tmpl), on0 + int(SEG_POST_MS * fs / 1000))
    # Stop the segment 80 ms before the earliest following beat, so the next QRS
    # never enters the offset search.
    nxt = [int(pk[j + 1]) - int(pk[j]) for j in groups[pvc] if j + 1 < len(pk)]
    if nxt:
        s1 = min(s1, a + min(nxt) - int(0.08 * fs))
    out["flags"] = flags
    seg = tmpl[s0:s1]
    ecg = from_leads({k: seg[:, FILE_LEADS.index(k)] for k in FILE_LEADS})
    # Baseline window: 40 ms ending 10 ms before the rough (slope) onset. A PVC
    # often lands on the preceding T wave, so a window further back lets the
    # package's magnitude-based onset walk back into the T wave.
    on0_ms = (on0 - s0) * 1000.0 / fs
    win = (on0_ms - BASE_GAP_MS - BASE_LEN_MS, on0_ms - BASE_GAP_MS)
    out["baseline_window_ms"] = [round(win[0], 1), round(win[1], 1)]
    out["segment_start_in_template"] = int(s0)
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        m = measure_beat(ecg, fs, baseline_window_ms=win, settings=Settings())
    out["warnings"] = [str(w.message) for w in wlist]
    if m["onset_ms"] - win[1] < 0.6:
        flags.append("onset at the baseline window end")
    out["measures"] = m
    out["criteria"] = evaluate(m)
    out["status"] = "ok"
    np.save(path_template(path), tmpl.astype(np.float32))
    return out


TEMPLATE_DIR = None


def path_template(path: str) -> str:
    rid = os.path.splitext(os.path.basename(path))[0]
    return os.path.join(TEMPLATE_DIR, f"{rid}.npy")


def jsonable(v):
    if isinstance(v, dict):
        return {k: jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [jsonable(x) for x in v]
    if isinstance(v, (np.floating, float)):
        v = float(v)
        if math.isnan(v):
            return None
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        return v
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    if hasattr(v, "__dict__") and not isinstance(v, type):
        return jsonable(vars(v))
    return v


def main() -> None:
    global TEMPLATE_DIR
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    ap.add_argument("diagnosis_json")
    ap.add_argument("out_dir")
    ap.add_argument("--fs", type=float, required=True)
    ap.add_argument("--mv-per-unit", type=float, required=True)
    ap.add_argument("--ids", nargs="*")
    args = ap.parse_args()
    TEMPLATE_DIR = os.path.join(args.out_dir, "templates")
    os.makedirs(TEMPLATE_DIR, exist_ok=True)
    rows = json.load(open(args.diagnosis_json))
    hdr, rows = rows[0], rows[1:]
    labels = {r["A"]: {hdr[c]: r.get(c) for c in hdr} for r in rows}
    ids = args.ids or sorted(labels)
    results = {}
    for rid in ids:
        try:
            res = process(os.path.join(args.data_dir, f"{rid}.csv"), args.fs, args.mv_per_unit)
        except Exception as e:  # recorded, not hidden
            res = {"status": f"error: {type(e).__name__}: {e}"}
        res["label"] = labels.get(rid)
        results[rid] = res
        print(rid, res["status"], res.get("pvc_width_ms"), res.get("n_pvc_beats"), file=sys.stderr)
    with open(os.path.join(args.out_dir, "results.json"), "w") as f:
        json.dump(jsonable(results), f)


if __name__ == "__main__":
    main()
