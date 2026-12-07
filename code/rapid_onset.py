"""Daniels-style "earliest rapid deflection" QRS onset and precordial MDI.

SENSITIVITY measure only; the main analysis keeps ecg_depth_criteria's baseline-departure onset.
Daniels 2006 (Circulation 113:1659, Methods "ECG Analysis", p. 1660): QRS from "the earliest rapid
deflection of the ventricular complex in any of the 12 simultaneous leads to the latest offset in any lead".
Threshold S calibrated on real ECGs only (Zheng 2020 outflow-tract PVC templates, 2000 Hz), then frozen.
See notes/R/2026-10-13-daniels-onset/results.md.

Input assumptions (match the calibration):
  x      (12, n) array in mV, rows I, II, III, aVR, aVL, aVF, V1..V6 (ecg_depth_criteria LEADS order),
         each lead's isoelectric level already subtracted (measure_beat subtracts the median of its
         baseline window; pass `baseline=(b0, b1)` to do the same here).
         Real templates were zero-phase 2nd-order Butterworth 0.5-150 Hz (+50 Hz notch); give model
         ECGs at most 150 Hz bandwidth too (e.g. a zero-phase 150 Hz low-pass) and fs >= 1000 Hz.
  onset  sample index of the package's baseline-rule onset (measure_beat "onset_ms" * fs / 1000).
  offset sample index of the package's latest offset in any lead ("offset_any_lead_ms" * fs / 1000).
         At S -> 0 the result equals measure_beat's "mdi_daniels" exactly.
Usage with ecg_depth_criteria (ecg: (12, n) mV; win: the baseline window in ms given to measure_beat):
  m = measure_beat(ecg, fs, baseline_window_ms=win); i = lambda t: int(round(t * fs / 1000))
  r = rapid_onset_mdi(ecg, fs, i(m["onset_ms"]), i(m["offset_any_lead_ms"]), baseline=(i(win[0]), i(win[1])))
  print(r["onset"], r["shift_ms"], r["qrs_ms"], r["mdi"], r["found"])
"""
import numpy as np

S_FROZEN = 0.008      # mV/ms (= 8 mV/s); per-lead |slope| threshold, frozen 2026-10-13
SMOOTH_MS = 4.0       # centred moving average applied to each lead before the slope
SUSTAIN_MS = 5.0      # slope must stay >= S over [i, i + SUSTAIN_MS] in the same lead
PRECORDIAL = slice(6, 12)


def _smooth(x, fs, width_ms):
    """Centred moving average along time, edges padded with edge values (as ecg_depth_criteria)."""
    n = int(round(width_ms * fs / 1000.0))
    if n < 2:
        return x
    left = n // 2
    xp = np.pad(x, [(0, 0), (left, n - 1 - left)], mode="edge")
    k = np.ones(n) / n
    return np.array([np.convolve(r, k, mode="valid") for r in xp])


def rapid_onset_mdi(x, fs, onset, offset, S=S_FROZEN, smooth_ms=SMOOTH_MS,
                    sustain_ms=SUSTAIN_MS, baseline=None):
    """Return dict: onset (rapid-deflection onset index), found (False -> fell back to the
    baseline-rule onset), shift_ms, qrs_ms, mdi (precordial, Daniels), mdi_lead, t_max (per V1-V6)."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or x.shape[0] != 12:
        raise ValueError("x must be (12, n) in I, II, III, aVR, aVL, aVF, V1..V6 order")
    if baseline is not None:
        x = x - np.median(x[:, baseline[0]:baseline[1]], axis=1, keepdims=True)
    onset, offset = int(onset), int(offset)
    if not 0 <= onset < offset < x.shape[1]:
        raise ValueError("need 0 <= onset < offset < n")
    # Time of the largest |deflection| in each precordial lead between baseline onset and offset
    # (unchanged from the package: the onset shift moves only the start of the interval).
    t_max = onset + np.argmax(np.abs(x[PRECORDIAL, onset:offset + 1]), axis=1)
    t_first = int(t_max.min())
    # Per-lead absolute slope, mV/ms, after the moving average.
    slope = np.abs(np.gradient(_smooth(x, fs, smooth_ms), axis=1)) * fs / 1000.0
    n = int(round(sustain_ms * fs / 1000.0)) + 1          # samples spanning sustain_ms
    ok = np.pad(slope >= S, [(0, 0), (1, 0)]).astype(np.int64).cumsum(axis=1)
    run = (ok[:, n:] - ok[:, :-n]) == n                   # run[l, i]: slope >= S on i..i+n-1
    # Earliest start in any of the 12 leads, searched forward from the baseline onset and
    # strictly before the earliest precordial maximum deflection.
    hits = np.flatnonzero(run[:, onset:min(t_first, run.shape[1])].any(axis=0))
    found = hits.size > 0
    on_r = onset + int(hits[0]) if found else onset
    mdi_all = (t_max - on_r) / (offset - on_r)
    return {"onset": on_r, "found": found, "shift_ms": (on_r - onset) * 1000.0 / fs,
            "qrs_ms": (offset - on_r) * 1000.0 / fs, "mdi": float(mdi_all.min()),
            "mdi_lead": "V%d" % (int(np.argmin(mdi_all)) + 1), "t_max": t_max}


if __name__ == "__main__":  # usage example on a synthetic beat (fs 2000 Hz)
    fs = 2000; t = np.arange(800) / fs; x = np.zeros((12, 800)); x[6:] = -1.5 * np.exp(-((t - 0.2) / 0.02) ** 2)
    r = rapid_onset_mdi(x, fs, onset=300, offset=500)   # indices from measure_beat (ms * fs / 1000)
    print(r["onset"], round(r["shift_ms"], 1), round(r["qrs_ms"], 1), round(r["mdi"], 3), r["mdi_lead"])
