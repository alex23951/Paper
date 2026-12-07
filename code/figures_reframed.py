"""Figures 1, 3 and 4 of the reframed Zheng 2020 criteria paper (5 Dec 2026).

Usage: python3 -B figures_reframed.py ANALYSIS_DIR ADDED_DIR OUT_DIR
  ANALYSIS_DIR  outputs of the corrected run (notes/R/2026-10-26-zheng-paper/amendment-2026-10-27-srs/outputs)
  ADDED_DIR     outputs of added_controls.py (notes/R/2026-10-26-zheng-paper/amendment-2026-12-05-controls)

Fig 1 and Fig 3 are figures.py's, with the group name "Endocardial" replaced by "Primary set": the 5 Dec
reframing no longer calls the 144 records endocardial origins. Nothing else in them changes.
Fig 4 is new. It replaces the 26 Oct forest plot against the derivation studies, which Table 4 now covers with
every comparator. It shows pseudo-delta >= 34 ms under each rule for the end of the pseudo-delta (S8, E4, E4b) in
the primary set and in the normally conducted beats of E7, beside the rates read by hand in published series
without an epicardial origin (E1). Every value is read from the stored outputs; nothing is recomputed or fitted.
Figure 2 is unchanged (figures.py). figures.py stays as run on 26 Oct.

7 Dec 2026, after an outside audit: in Fig 1 the excluded record that the quality-control step reports as
"origin not labelled" is now shown as "left-sided, no sub-site label". It is a left-sided record with a blank
sub-site, which fits no origin group; the 39 right-sided records with a blank sub-site are in the RVOT group.
Only that label changes: the counts are the same, and Fig 3 and Fig 4 come out pixel for pixel as on 5 Dec.
"""
from __future__ import annotations

import collections
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figures as F  # noqa: E402  (style constants, rcParams and save() of the 26 Oct figures)
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.transforms as mtransforms  # noqa: E402
import numpy as np  # noqa: E402

MAIN = "No epicardial access (RVOT endocardium + AMC)"
NARROW = "Normally conducted beats (E7, QRS under 120 ms)"


def fig_flow(an_dir, out_dir):
    """figures.fig_flow with the primary-set box renamed."""
    summ = json.load(open(os.path.join(an_dir, "summary.json")))
    n = {r["group"]: int(r["n"]) for r in csv.DictReader(open(os.path.join(an_dir, "cohort.csv")))}
    reasons = collections.Counter(summ["qc_fail"].values())
    total = summ["n_qc_pass"] + len(summ["qc_fail"])
    fig, ax = plt.subplots(figsize=(6.85, 3.3))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 50)
    ax.axis("off")

    def box(x, y, w, h, text, bold=False):
        ax.add_patch(plt.Rectangle((x - w / 2, y - h / 2), w, h, fc="white", ec=F.INK2, lw=0.6))
        ax.text(x, y, text, ha="center", va="center", fontsize=7, color=F.INK, fontweight="bold" if bold else "normal")

    def arrow(x0, y0, x1, y1):
        ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=F.INK2, mutation_scale=7,
                                                            shrinkA=0, shrinkB=0))

    box(30, 45, 50, 6, f"{total} patients with an ablation-confirmed origin\n(Zheng et al. 2020, raw 12-lead ECG)")
    labels = {"no PVC group distinct from the narrowest beats": "no beat group distinct from the narrowest",
              "template QRS < 100 ms (beat picking or fiducial failure)": "template QRS under 100 ms",
              "origin not labelled": "left-sided, no sub-site label"}
    excl = "\n".join(f"{labels.get(k, k)}: {v}" for k, v in reasons.most_common())
    box(76, 34, 44, 11, f"Excluded: {len(summ['qc_fail'])}\n{excl}")
    arrow(30, 42, 30, 28.5)
    arrow(30, 34, 54, 34)
    box(30, 25.5, 30, 5, f"Analysed: {summ['n_qc_pass']}", bold=True)
    ax.plot([12, 88], [19, 19], color=F.INK2, lw=0.6)
    ax.plot([30, 30], [23, 19], color=F.INK2, lw=0.6)
    groups = [(12, f"Primary set: {n['Endocardial']}\nRVOT endocardium {n['RVOT endocardium']}\nAMC {n['AMC']}"),
              (37, f"Pulmonary cusps:\n{n['Pulmonary cusps']}"),
              (62, f"Aortic cusps:\n{n['Aortic cusps']}"),
              (88, f"LV summit: {n['LV summit']}\n(descriptive only)")]
    for x, t in groups:
        arrow(x, 19, x, 15)
        box(x, 10, 22, 9, t)
    F.save(fig, out_dir, "fig1_flow")


def fig_distributions(rows, out_dir):
    """figures.fig_distributions with the group label renamed."""
    panels = [("pseudo_delta_ms", "Pseudo-delta (ms)", [(34, "Berruezo ≥ 34 ms")]),
              ("idt_v2_ms", "IDT in V2 (ms)", [(85, "Berruezo ≥ 85 ms"), (90, "Vallès ≥ 90 ms")]),
              ("srs_ms", "Shortest RS (ms)", [(121, "Berruezo ≥ 121 ms")]),
              ("mdi_daniels", "MDI, Daniels", [(0.55, "Daniels ≥ 0.55")]),
              ("mdi_valles", "MDI, Vallès", [(0.45, "Vallès ≥ 0.45")])]
    fig, axes = plt.subplots(len(panels), 1, figsize=(6.85, 8.6))
    rng = np.random.default_rng(20261026)
    for ax, (meas, label, cuts) in zip(axes, panels):
        lowest = min(c for c, _ in cuts)
        for gi, g in enumerate(F.ORDER):
            v = np.array([float(r[meas]) for r in rows if r["group"] == g and r[meas] not in ("", "nan")])
            v = v[np.isfinite(v)]
            jitter = rng.uniform(-0.28, 0.28, len(v))
            above = v >= lowest
            ax.scatter(gi + jitter[~above], v[~above], s=5, color=F.GREY, alpha=0.75, lw=0)
            ax.scatter(gi + jitter[above], v[above], s=5, color=F.ACCENT, alpha=0.85, lw=0)
            q1, md, q3 = np.percentile(v, [25, 50, 75])
            ax.plot([gi + 0.34, gi + 0.34], [q1, q3], color=F.INK, lw=1.0)
            ax.plot([gi + 0.30, gi + 0.38], [md, md], color=F.INK, lw=1.2)
            ax.text(gi, 1.02, f"{100 * above.mean():.0f}% ≥ {lowest:g}\n(n = {len(v)})",
                    transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6.5, color=F.INK2)
        for ci, (c, lab) in enumerate(cuts):
            ax.axhline(c, color=F.INK2, lw=0.7, ls=(0, (3, 2)), zorder=0)
            ax.annotate(lab, (1.0, c), xycoords=ax.get_yaxis_transform(),
                        xytext=(4, 5 if ci else (-5 if len(cuts) > 1 else 0)),
                        textcoords="offset points", ha="left", va="center", fontsize=6.5, color=F.INK2)
        for xb in (1.5, 3.5):
            ax.axvline(xb, color=F.GRID, lw=0.8, zorder=0)
        ax.set_ylabel(label, fontsize=7.5)
        ax.set_xticks(range(len(F.ORDER)))
        ax.set_xticklabels([F.SHORT[g] for g in F.ORDER] if ax is axes[-1] else [""] * len(F.ORDER))
        ax.set_xlim(-0.5, len(F.ORDER) - 0.4)
        ax.grid(axis="y", color=F.GRID, lw=0.5)
        ax.set_axisbelow(True)
        for s in ("right", "top"):
            ax.spines[s].set_visible(False)
    for xc, lab in ((0.5, "Primary set"), (2.5, "Above the semilunar valves"), (4.0, "")):
        axes[-1].annotate(lab, (xc, 0), xycoords=axes[-1].get_xaxis_transform(), xytext=(0, -30),
                          textcoords="offset points", ha="center", va="top", fontsize=7, color=F.INK,
                          fontweight="bold")
    fig.subplots_adjust(hspace=0.62, right=0.84)
    F.save(fig, out_dir, "fig3_distributions")


def _rate(row):
    return dict(k=int(row["ge34_k"]), n=int(row["ge34_n"]), pct=float(row["ge34_pct"]),
                lo=float(row["ge34_lo"]), hi=float(row["ge34_hi"]))


def fig_rules(added_dir, out_dir):
    """New Figure 4: pseudo-delta >= 34 ms by the rule that ends the pseudo-delta."""
    e4 = {(r["group"], r["pseudo_delta_end_rule"]): r
          for r in csv.DictReader(open(os.path.join(added_dir, "E4_pseudo_delta_by_rule.csv")))}
    e4b = {(r["level_mV_per_ms"], r["group"]): r
           for r in csv.DictReader(open(os.path.join(added_dir, "E4b_absolute_slope_levels.csv")))}
    e7 = json.load(open(os.path.join(added_dir, "summary_added.json")))["E7"]["pseudo_delta"]
    e1 = [r for r in csv.DictReader(open(os.path.join(added_dir, "E1_rates_beside_comparators.csv")))
          if r["criterion"] == "Pseudo-delta >= 34 ms (main rule)"]

    def narrow(key):
        g = e7[key]["ge34"]
        return dict(k=g["k"], n=g["n"], pct=g["pct"], lo=g["lo"], hi=g["hi"])

    def angle(level):  # deflection angle drawn at 100 mm/s and 10 mm/mV
        return np.degrees(np.arctan(level * 10.0 / 0.1))

    rel = [("20%", "20 % of steepest slope (S8)", "20 %"),
           ("30% (main rule)", "main rule (30 % of steepest precordial slope)", "main rule (30 %)"),
           ("40%", "40 % of steepest slope (S8)", "40 %")]
    items = [("head", "Share of the steepest precordial slope", None)]
    for lab, rule, nkey in rel:
        items.append(("rule", lab, (_rate(e4[(MAIN, rule)]), narrow(nkey))))
    items.append(("head", "Fixed slope (angle at 100 mm/s, 10 mm/mV)", None))
    for lev in ("0.008", "0.016", "0.024", "0.032"):
        lab = f"{float(lev) * 1000:.0f} mV/s ({angle(float(lev)):.0f}°)"
        items.append(("rule", lab, (_rate(e4b[(lev, MAIN)]), _rate(e4b[(lev, NARROW)]))))
    items.append(("head", "Read by hand, published series", None))
    pub = collections.OrderedDict()
    for r in e1:
        src = r["comparator"]
        pub.setdefault(src, []).append(dict(k=int(r["comp_k"]), n=int(r["comp_n"]), pct=float(r["comp_pct"]),
                                             lo=float(r["comp_lo"]), hi=float(r["comp_hi"])))
    short = {"Berruezo 2004": "Berruezo 2004, 27 VTs", "Hamon 2016": "Hamon 2016, 82 PVCs",
             "Valles 2010 re-test": "Vallès 2010 re-test, 67 LV pace maps"}
    for key in ("Berruezo 2004", "Hamon 2016", "Valles 2010 re-test"):
        src = next(s for s in pub if s.startswith(key))
        items.append(("pub", short[key], pub[src]))

    ys, y = [], 0.0
    for kind, _, _ in items:
        y += 1.0 if kind == "head" and ys else (0.0 if kind == "head" else (0.8 if ys and items[len(ys) - 1][0] == "head" else 1.0))
        ys.append(y)
    span = ys[-1] - ys[0] + 1.0          # data units shown
    h_in = 0.27 * span + 0.95            # 0.27 in per data unit, plus legend and x-axis label
    fig, ax = plt.subplots(figsize=(6.85, h_in))
    fig.subplots_adjust(left=0.40, right=0.86, top=1 - 0.40 / h_in, bottom=0.52 / h_in)
    lab_tf = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    off = 0.17
    for (kind, lab, val), yy in zip(items, ys):
        if kind == "head":
            ax.text(0.012, yy, lab, transform=lab_tf, ha="left", va="center", fontsize=7.2, color=F.INK,
                    fontweight="bold")
            continue
        ax.text(0.03, yy, lab, transform=lab_tf, ha="left", va="center", fontsize=7.2, color=F.INK,
                fontweight="bold" if "main rule" in lab else "normal")
        if kind == "rule":
            pvc, nb = val
            ax.plot([pvc["lo"], pvc["hi"]], [yy - off, yy - off], color=F.ACCENT, lw=1.2, solid_capstyle="butt", clip_on=False)
            ax.plot([pvc["pct"]], [yy - off], "o", color=F.ACCENT, ms=4.6, mec="white", mew=0.6, zorder=3, clip_on=False)
            ax.plot([nb["lo"], nb["hi"]], [yy + off, yy + off], color=F.INK2, lw=1.0, solid_capstyle="butt", clip_on=False)
            ax.plot([nb["pct"]], [yy + off], "o", mfc="white", mec=F.INK2, mew=1.0, ms=4.4, zorder=3, clip_on=False)
            ax.text(0.875, yy - off, f"{pvc['k']}/{pvc['n']}", transform=lab_tf, ha="left", va="center",
                    fontsize=6.6, color=F.INK2)
            ax.text(0.875, yy + off, f"{nb['k']}/{nb['n']}", transform=lab_tf, ha="left", va="center",
                    fontsize=6.6, color=F.INK2)
        else:
            lo, hi = min(v["lo"] for v in val), max(v["hi"] for v in val)
            ax.plot([lo, hi], [yy, yy], color=F.ACCENT2, lw=1.0, solid_capstyle="butt", clip_on=False)
            for v in val:
                ax.plot([v["pct"]], [yy], "D", mfc="white", mec=F.ACCENT2, mew=1.0, ms=4.2, zorder=3, clip_on=False)
            ks = " or ".join(str(v["k"]) for v in val)
            ax.text(0.875, yy, f"{ks}/{val[0]['n']}", transform=lab_tf, ha="left", va="center", fontsize=6.6,
                    color=F.INK2)
    heads = [yy for (kind, _, _), yy in zip(items, ys) if kind == "head"]
    for yh in heads[1:]:
        ax.axhline(yh - 0.5, color=F.GRID, lw=0.6, zorder=0)
    ax.set_ylim(ys[-1] + 0.55, ys[0] - 0.45)
    ax.set_yticks([])
    ax.set_xlim(0, 100)
    ax.set_xticks(range(0, 101, 20))
    ax.set_xlabel("Pseudo-delta ≥ 34 ms (% of beats, Wilson 95% CI)")
    ax.grid(axis="x", color=F.GRID, lw=0.5)
    ax.set_axisbelow(True)
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.text(0.875, ys[0], "n/N", transform=lab_tf, ha="left", va="center", fontsize=6.6, color=F.INK2,
            fontweight="bold")
    handles = [plt.Line2D([], [], color=F.ACCENT, marker="o", ms=4.6, mec="white", mew=0.6, lw=1.2,
                          label="PVCs of the primary set"),
               plt.Line2D([], [], color=F.INK2, marker="o", mfc="white", mec=F.INK2, mew=1.0, ms=4.4, lw=1.0,
                          label="Normally conducted beats, same recordings"),
               plt.Line2D([], [], color=F.ACCENT2, marker="D", mfc="white", mec=F.ACCENT2, mew=1.0, ms=4.2, lw=1.0,
                          label="Read by hand in published series")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.012, 1.0), ncol=3, frameon=False,
               fontsize=6.8, handlelength=2.2, columnspacing=1.6)
    F.save(fig, out_dir, "fig4_pseudo_delta_rules")


def main():
    an_dir, added_dir, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    rows = list(csv.DictReader(open(os.path.join(an_dir, "per_record.csv"))))
    fig_flow(an_dir, out_dir)
    fig_distributions(rows, out_dir)
    fig_rules(added_dir, out_dir)
    print("figures in", out_dir)


if __name__ == "__main__":
    main()
