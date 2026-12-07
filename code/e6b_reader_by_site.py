"""E6b (post hoc): split the reader-mark comparison of E6 by site.

Reads E6_reader_marks_per_record.csv (written by added_controls.py) and writes
E6b_reader_marks_by_site.csv. Aortic root = aortic cusps + AMC; right side = RVOT
endocardium + pulmonary cusps. The LV summit record is left out of both.

Usage: python3 -I -B e6b_reader_by_site.py E6_reader_marks_per_record.csv OUT_CSV
"""
import csv
import statistics as st
import sys


def quantile(v, p):
    v = sorted(v)
    h = (len(v) - 1) * p
    lo = int(h)
    hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (h - lo)


def desc(v):
    return [len(v), round(st.median(v), 2), round(quantile(v, 0.25), 2), round(quantile(v, 0.75), 2),
            round(st.mean(v), 2), round(st.stdev(v), 2) if len(v) > 1 else ""]


SITES = (
    ("Aortic root (aortic cusps + AMC)", ("Aortic cusps", "AMC")),
    ("Aortic cusps", ("Aortic cusps",)),
    ("AMC", ("AMC",)),
    ("RVOT endocardium + pulmonary cusps", ("RVOT endocardium", "Pulmonary cusps")),
    ("All read records", ("Aortic cusps", "AMC", "RVOT endocardium", "Pulmonary cusps", "LV summit")),
)
CALLS = ("berruezo_pdw_ge_34", "berruezo_idt_ge_85", "berruezo_srs_ge_121", "daniels_mdi_ge_055",
         "valles_mdi_ge_045", "valles_idt_ge_90")


def main(src, out):
    rows = [r for r in csv.DictReader(open(src, newline="")) if r["used"] == "True"]
    head = ["site", "n",
            "onset_auto_minus_reader_median", "onset_q1", "onset_q3", "onset_mean", "onset_sd",
            "end_any_auto_minus_reader_median", "end_q1", "end_q3", "end_mean", "end_sd",
            "qrs_any_auto_mean", "qrs_any_reader_mean"]
    for c in CALLS:
        head += [c + "_auto_k", c + "_reader_k", c + "_n"]
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        for name, groups in SITES:
            sel = [r for r in rows if r["group"] in groups]
            on = desc([float(r["onset_auto_minus_reader_ms"]) for r in sel])
            en = desc([float(r["end_any_auto_minus_reader_ms"]) for r in sel])
            line = [name, len(sel)] + on[1:] + en[1:]
            line += [round(st.mean(float(r["qrs_duration_any_lead_ms_auto"]) for r in sel), 1),
                     round(st.mean(float(r["qrs_duration_any_lead_ms_reader"]) for r in sel), 1)]
            for c in CALLS:
                ok = [r for r in sel if r[c + "_auto"] in ("True", "False") and r[c + "_reader"] in ("True", "False")]
                line += [sum(r[c + "_auto"] == "True" for r in ok), sum(r[c + "_reader"] == "True" for r in ok), len(ok)]
            w.writerow(line)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
