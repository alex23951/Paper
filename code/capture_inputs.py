"""Re-run score_zheng.process() on the QC-passing records and capture, for each,
the exact 12-lead segment and baseline window passed to measure_beat (float64),
plus the package's measures. Output: one .npz per record + index.json."""
import json, os, sys
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "vendor"))
import score_zheng as sz  # vendored, unmodified copy
import summarise_zheng as su

data_dir, results_json, out_dir = sys.argv[1:4]
os.makedirs(out_dir, exist_ok=True)
sz.TEMPLATE_DIR = os.path.join(out_dir, "tmpl_unused")
os.makedirs(sz.TEMPLATE_DIR, exist_ok=True)
res = json.load(open(results_json))
ids = sorted(k for k, v in res.items() if not su.qc(v))
captured = {}
orig = sz.measure_beat

def spy(ecg, fs, **kw):
    captured["ecg"], captured["fs"], captured["win"] = np.array(ecg, float), fs, kw["baseline_window_ms"]
    return orig(ecg, fs, **kw)

sz.measure_beat = spy
index = {}
for rid in ids:
    out = sz.process(os.path.join(data_dir, f"{rid}.csv"), 2000.0, 1e-4)
    m = out["measures"]
    np.savez(os.path.join(out_dir, f"{rid}.npz"), ecg=captured["ecg"], win=np.array(captured["win"]))
    index[rid] = {"group": su.group_of(res[rid]["label"]), "onset_ms": m["onset_ms"],
                  "offset_any_lead_ms": m["offset_any_lead_ms"], "mdi_daniels": m["mdi_daniels"],
                  "qrs_duration_any_lead_ms": m["qrs_duration_any_lead_ms"],
                  "same_as_saved": abs(m["mdi_daniels"] - res[rid]["measures"]["mdi_daniels"]) < 1e-12}
json.dump(index, open(os.path.join(out_dir, "index.json"), "w"), indent=0)
print(len(index), "captured;", sum(v["same_as_saved"] for v in index.values()), "match saved MDI")
