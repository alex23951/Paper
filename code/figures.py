"""Figures for the Zheng 2020 criteria paper.

Usage: python3 -I -B figures.py MAIN_JSON CAPTURED_DIR ANALYSIS_DIR OUT_DIR
Fig 1: flow of records. Fig 2: two example templates with the automatic fiducials. Fig 3: interval and index values by origin,
published cut-offs drawn. Fig 4: false-positive rate in endocardial origins against the derivation study.
"""
from __future__ import annotations

import collections
import csv
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

INK, INK2, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
GREY, ACCENT, ACCENT2 = "#9a9893", "#2a78d6", "#eb6834"
LEADS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
FS = 2000.0
GAIN = 0.6  # plot units per mV in Fig 2 (lead spacing 2.2 units = 3.7 mV)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "savefig.dpi": 600})

ORDER = ["RVOT endocardium", "AMC", "Pulmonary cusps", "Aortic cusps", "LV summit"]
SHORT = {"RVOT endocardium": "RVOT\nendocardium", "AMC": "AMC", "Pulmonary cusps": "Pulmonary\ncusps",
         "Aortic cusps": "Aortic\ncusps", "LV summit": "LV\nsummit"}


def save(fig, out_dir, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out_dir, f"{name}.{ext}"), bbox_inches="tight")
    plt.close(fig)


def fig_templates(res, cap_dir, out_dir, examples):
    fig, axes = plt.subplots(1, len(examples), figsize=(6.85, 6.2), sharey=False)
    for ax, (rid, title) in zip(axes, examples):
        z = np.load(os.path.join(cap_dir, f"{rid}.npz"))
        ecg, win = z["ecg"], z["win"]
        m = res[rid]["measures"]
        t = np.arange(ecg.shape[1]) * 1000.0 / FS
        b0, b1 = int(win[0] * FS / 1000), int(win[1] * FS / 1000)
        x = ecg - np.median(ecg[:, b0:b1], axis=1, keepdims=True)
        on = m["onset_ms"]
        lo, hi = on - 60, m["offset_any_lead_ms"] + 40
        sel = (t >= lo) & (t <= hi)
        step, gain = 2.2, GAIN
        x = x * gain
        for i, lead in enumerate(LEADS):
            y0 = -i * step
            ax.plot(t[sel] - on, x[i, sel] + y0, color=INK, lw=0.7)
            ax.text(lo - on - 4, y0, lead, ha="right", va="center", color=INK2, fontsize=7)
        top, bot = 1.4, -(len(LEADS) - 1) * step - 1.8
        marks = [(0, "onset"), (m["pseudo_delta_ms"], "pseudo-delta end"),
                 (m["offset_any_lead_ms"] - on, "offset")]
        for xm, lab in marks:
            ax.axvline(xm, color=GREY if lab != "pseudo-delta end" else ACCENT, lw=0.7, zorder=0)
        ax.axvspan(0, m["pseudo_delta_ms"], color=ACCENT, alpha=0.10, lw=0, zorder=0)
        # IDT: peak of the first R wave in V2
        iv2 = LEADS.index("V2")
        if m["idt_v2_ms"] == m["idt_v2_ms"]:
            ti = on + m["idt_v2_ms"]
            k = int(round(ti * FS / 1000))
            ax.plot([m["idt_v2_ms"]], [x[iv2, k] - iv2 * step], marker="v", ms=4, color=ACCENT2, zorder=3)
        # MDI: largest deflection in the lead that sets the precordial MDI
        lead = m["mdi_daniels_lead"]
        il = LEADS.index(lead)
        tm = m["mdi_daniels"] * m["qrs_duration_any_lead_ms"]
        k = int(round((on + tm) * FS / 1000))
        ax.plot([tm], [x[il, k] - il * step], marker="o", ms=3.5, mfc="white", mec=ACCENT2, mew=1.0, zorder=3)
        ax.set_ylim(bot, top)
        ax.set_xlim(lo - on, hi - on)
        ax.set_yticks([])
        for s in ("left", "right", "top"):
            ax.spines[s].set_visible(False)
        ax.set_xlabel("ms from QRS onset")
        ax.set_title(title, loc="left", fontsize=8, color=INK)
        txt = (f"pseudo-delta {m['pseudo_delta_ms']:.1f} ms · IDT {m['idt_v2_ms']:.1f} ms\n"
               f"shortest RS {m['srs_ms']:.1f} ms · MDI (Daniels) {m['mdi_daniels']:.2f}\n"
               f"QRS {m['qrs_duration_any_lead_ms']:.1f} ms")
        ax.text(0.0, -0.10, txt, transform=ax.transAxes, va="top", ha="left", fontsize=7, color=INK2)
    # 1 mV scale bar below V6 on the last panel
    ax1 = axes[-1]
    xs = ax1.get_xlim()[1] - 6
    yb = -(len(LEADS) - 1) * 2.2 - 0.6
    ax1.plot([xs, xs], [yb - GAIN, yb], color=INK, lw=1.0)
    ax1.text(xs - 3, yb - GAIN / 2, "1 mV", ha="right", va="center", fontsize=6.5, color=INK2)
    save(fig, out_dir, "fig2_templates")


def fig_distributions(rows, out_dir):
    panels = [("pseudo_delta_ms", "Pseudo-delta (ms)", [(34, "Berruezo ≥ 34 ms")]),
              ("idt_v2_ms", "IDT in V2 (ms)", [(85, "Berruezo ≥ 85 ms"), (90, "Vallès ≥ 90 ms")]),
              ("srs_ms", "Shortest RS (ms)", [(121, "Berruezo ≥ 121 ms")]),
              ("mdi_daniels", "MDI, Daniels", [(0.55, "Daniels ≥ 0.55")]),
              ("mdi_valles", "MDI, Vallès", [(0.45, "Vallès ≥ 0.45")])]
    fig, axes = plt.subplots(len(panels), 1, figsize=(6.85, 8.6))
    rng = np.random.default_rng(20261026)
    for ax, (meas, label, cuts) in zip(axes, panels):
        lowest = min(c for c, _ in cuts)
        for gi, g in enumerate(ORDER):
            v = np.array([float(r[meas]) for r in rows if r["group"] == g and r[meas] not in ("", "nan")])
            v = v[np.isfinite(v)]
            jitter = rng.uniform(-0.28, 0.28, len(v))
            above = v >= lowest
            ax.scatter(gi + jitter[~above], v[~above], s=5, color=GREY, alpha=0.75, lw=0)
            ax.scatter(gi + jitter[above], v[above], s=5, color=ACCENT, alpha=0.85, lw=0)
            q1, md, q3 = np.percentile(v, [25, 50, 75])
            ax.plot([gi + 0.34, gi + 0.34], [q1, q3], color=INK, lw=1.0)
            ax.plot([gi + 0.30, gi + 0.38], [md, md], color=INK, lw=1.2)
            ax.text(gi, 1.02, f"{100 * above.mean():.0f}% ≥ {lowest:g}\n(n = {len(v)})",
                    transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6.5, color=INK2)
        for ci, (c, lab) in enumerate(cuts):
            ax.axhline(c, color=INK2, lw=0.7, ls=(0, (3, 2)), zorder=0)
            ax.annotate(lab, (1.0, c), xycoords=ax.get_yaxis_transform(), xytext=(4, 5 if ci else (-5 if len(cuts) > 1 else 0)),
                        textcoords="offset points", ha="left", va="center", fontsize=6.5, color=INK2)
        for xb in (1.5, 3.5):
            ax.axvline(xb, color=GRID, lw=0.8, zorder=0)
        ax.set_ylabel(label, fontsize=7.5)
        ax.set_xticks(range(len(ORDER)))
        ax.set_xticklabels([SHORT[g] for g in ORDER] if ax is axes[-1] else [""] * len(ORDER))
        ax.set_xlim(-0.5, len(ORDER) - 0.4)
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        for s in ("right", "top"):
            ax.spines[s].set_visible(False)
    for xc, lab in ((0.5, "Endocardial"), (2.5, "Above the semilunar valves"), (4.0, "")):
        axes[-1].annotate(lab, (xc, 0), xycoords=axes[-1].get_xaxis_transform(), xytext=(0, -30),
                          textcoords="offset points", ha="center", va="top", fontsize=7, color=INK, fontweight="bold")
    fig.subplots_adjust(hspace=0.62, right=0.84)
    save(fig, out_dir, "fig3_distributions")


NAMES = {"berruezo_pdw_ge_34": "Berruezo pseudo-delta ≥ 34 ms", "berruezo_idt_ge_85": "Berruezo IDT ≥ 85 ms",
         "berruezo_srs_ge_121": "Berruezo shortest RS ≥ 121 ms", "daniels_mdi_ge_055": "Daniels MDI ≥ 0.55",
         "valles_mdi_ge_045": "Vallès MDI ≥ 0.45", "valles_idt_ge_90": "Vallès IDT ≥ 90 ms",
         "valles_q_lead_I": "Vallès q in lead I*", "valles_no_inferior_q": "Vallès no inferior q*",
         "valles_4step": "Vallès 4-step algorithm*", "piers_q_I": "Piers Q-I (inferior axis)*",
         "prisco2024_initial_lt_4_5": "Prisco initial < 4.5 mV/s*", "prisco2024_average_lt_6_0": "Prisco average < 6.0 mV/s*"}


def fig_forest(comp, out_dir):
    rows = [r for r in comp if r["criterion"] in NAMES and r.get("deriv_fp_pct") not in (None, "")]
    fig, ax = plt.subplots(figsize=(6.85, 0.32 * len(rows) + 0.9))
    for i, r in enumerate(rows):
        y = len(rows) - 1 - i
        zp, zl, zh = float(r["zheng_fp_pct"]), float(r["zheng_lo"]), float(r["zheng_hi"])
        ax.plot([zl, zh], [y + 0.12, y + 0.12], color=ACCENT, lw=1.2)
        ax.plot([zp], [y + 0.12], "o", color=ACCENT, ms=4.5, clip_on=False)
        dp = float(r["deriv_fp_pct"])
        if r.get("deriv_lo") not in (None, ""):
            ax.plot([float(r["deriv_lo"]), float(r["deriv_hi"])], [y - 0.12, y - 0.12], color=GREY, lw=1.2)
        ax.plot([dp], [y - 0.12], "o", mfc="white", mec=INK2, mew=1.0, ms=4.5)
        ax.text(101.5, y, f"{r['zheng_fp_k']}/{r['zheng_n']}", va="center", fontsize=6.5, color=INK2)
    n_sec = sum(r["tier"] == "secondary" for r in rows)
    ax.axhline(n_sec - 0.5, color=INK2, lw=0.5, ls=(0, (2, 2)))
    ax.text(99, n_sec - 0.38, "interval criteria", ha="right", va="bottom", fontsize=6.3, color=INK2)
    ax.text(99, n_sec - 0.62, "amplitude-dependent criteria*", ha="right", va="top", fontsize=6.3, color=INK2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([NAMES[r["criterion"]] for r in rows][::-1])
    ax.set_xlim(0, 100)
    ax.set_xlabel("Called epicardial (%): false-positive rate among non-epicardial origins")
    ax.grid(axis="x", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    for s in ("right", "top"):
        ax.spines[s].set_visible(False)
    ax.plot([], [], "o", color=ACCENT, ms=4.5, label="This study, endocardial origins (Wilson 95% CI)")
    ax.plot([], [], "o", mfc="white", mec=INK2, ms=4.5, label="Derivation study, non-epicardial cases (CI only when counts are published)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=1, frameon=False, fontsize=6.8)
    save(fig, out_dir, "fig4_forest")


def fig_flow(an_dir, out_dir):
    summ = json.load(open(os.path.join(an_dir, "summary.json")))
    n = {r["group"]: int(r["n"]) for r in csv.DictReader(open(os.path.join(an_dir, "cohort.csv")))}
    reasons = collections.Counter(summ["qc_fail"].values())
    total = summ["n_qc_pass"] + len(summ["qc_fail"])
    fig, ax = plt.subplots(figsize=(6.85, 3.3))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 50)
    ax.axis("off")

    def box(x, y, w, h, text, bold=False):
        ax.add_patch(plt.Rectangle((x - w / 2, y - h / 2), w, h, fc="white", ec=INK2, lw=0.6))
        ax.text(x, y, text, ha="center", va="center", fontsize=7, color=INK, fontweight="bold" if bold else "normal")

    def arrow(x0, y0, x1, y1):
        ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK2, mutation_scale=7, shrinkA=0, shrinkB=0))

    box(30, 45, 50, 6, f"{total} patients with an ablation-confirmed origin\n(Zheng et al. 2020, raw 12-lead ECG)")
    labels = {"no PVC group distinct from the narrowest beats": "no beat group distinct from the narrowest",
              "template QRS < 100 ms (beat picking or fiducial failure)": "template QRS under 100 ms",
              "origin not labelled": "origin not labelled"}
    excl = "\n".join(f"{labels.get(k, k)}: {v}" for k, v in reasons.most_common())
    box(76, 34, 44, 11, f"Excluded: {len(summ['qc_fail'])}\n{excl}")
    arrow(30, 42, 30, 28.5)
    arrow(30, 34, 54, 34)
    box(30, 25.5, 30, 5, f"Analysed: {summ['n_qc_pass']}", bold=True)
    ax.plot([12, 88], [19, 19], color=INK2, lw=0.6)
    ax.plot([30, 30], [23, 19], color=INK2, lw=0.6)
    groups = [(12, "Endocardial", f"Endocardial: {n['Endocardial']}\nRVOT {n['RVOT endocardium']}, AMC {n['AMC']}\n(primary set)"),
              (37, "Pulmonary cusps", f"Pulmonary cusps:\n{n['Pulmonary cusps']}"),
              (62, "Aortic cusps", f"Aortic cusps:\n{n['Aortic cusps']}"),
              (88, "LV summit", f"LV summit: {n['LV summit']}\n(descriptive only)")]
    for x, _, t in groups:
        arrow(x, 19, x, 15)
        box(x, 10, 22, 9, t)
    save(fig, out_dir, "fig1_flow")


def main():
    main_json, cap_dir, an_dir, out_dir = sys.argv[1:5]
    os.makedirs(out_dir, exist_ok=True)
    res = json.load(open(main_json))
    rows = list(csv.DictReader(open(os.path.join(an_dir, "per_record.csv"))))
    comp = list(csv.DictReader(open(os.path.join(an_dir, "derivation_comparison.csv"))))
    fig_flow(an_dir, out_dir)
    fig_templates(res, cap_dir, out_dir, [("1003549", "A  RVOT posterior septum (endocardial)"),
                                          ("851385", "B  Left coronary cusp")])
    fig_distributions(rows, out_dir)
    fig_forest(comp, out_dir)
    print("figures in", out_dir)


if __name__ == "__main__":
    main()
