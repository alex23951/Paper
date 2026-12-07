"""Graphical abstract of the reframed Zheng 2020 criteria paper (draft, 6 Dec 2026).

Usage: python3 -B graphical_abstract.py ANALYSIS_DIR ADDED_DIR OUT_DIR
  ANALYSIS_DIR  outputs of the corrected run (notes/R/2026-10-26-zheng-paper/amendment-2026-10-27-srs/outputs)
  ADDED_DIR     outputs of added_controls.py (notes/R/2026-10-26-zheng-paper/amendment-2026-12-05-controls)

Europace (author page read 6 Dec 2026) asks for a landscape graphical abstract that summarises the focus and the
findings, sent as a separate file such as graphical_abstract.tiff, figures at 300-500 dpi; the ESC may have it
redrawn. Every count, rate and Wilson 95% CI drawn here is read from the stored outputs; nothing is recomputed or
fitted. values_used.csv lists each value with the file it came from. Palette and font are those of figures.py.

7 Dec 2026, after an outside audit: the message of the third panel also says how many of the RBBB-pattern records
of the primary set come from the aortomitral continuity (two counts read from E5_v1_pattern.csv), because pattern and
site cannot be separated there. Nothing else in the drawing changes.
"""
from __future__ import annotations

import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figures as F  # noqa: E402  (palette, font and the Agg backend of the paper's figures)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402
from PIL import Image  # noqa: E402

MAIN = "No epicardial access (RVOT endocardium + AMC)"
NARROW = "Normally conducted beats (E7, QRS under 120 ms)"
LB, RB = "LBBB-like (net V1 <= 0)", "RBBB-like (net V1 > 0)"
W, H = 13.333, 7.5          # inches, 16:9 landscape
M = 0.25                    # outer margin, inches
PANEL = "#f4f4f2"           # panel plane, one step off white
TINT = "#e9f1fb"            # take-home band, a light tint of the accent blue
FONT = "DejaVu Sans"


def rate(k, n, pct, lo, hi):
    return dict(k=int(k), n=int(n), pct=float(pct), lo=float(lo), hi=float(hi))


def load(an_dir, added_dir):
    """The three panels' rows and the design counts, all read from the stored outputs."""
    def rows(d, f):
        with open(os.path.join(d, f), newline="") as fh:
            return list(csv.DictReader(fh))

    e4 = {(r["group"], r["pseudo_delta_end_rule"]): r for r in rows(added_dir, "E4_pseudo_delta_by_rule.csv")}
    e4b = {(r["level_mV_per_ms"], r["group"]): r for r in rows(added_dir, "E4b_absolute_slope_levels.csv")}
    e5 = {(r["group"], r["v1_pattern"], r["criterion"]): r for r in rows(added_dir, "E5_v1_pattern.csv")}
    rbg = {(r["group"], r["criterion"]): r for r in rows(an_dir, "rates_by_group.csv")}
    with open(os.path.join(added_dir, "summary_added.json")) as fh:
        e7 = json.load(fh)["E7"]
    with open(os.path.join(an_dir, "summary.json")) as fh:
        summ = json.load(fh)
    cohort = {r["group"]: int(r["n"]) for r in rows(an_dir, "cohort.csv")}
    used = []

    def take(panel, row, series, r, src):
        used.append(dict(panel=panel, row=row, series=series, source=src, **r))
        return r

    def ge34(r):
        return rate(r["ge34_k"], r["ge34_n"], r["ge34_pct"], r["ge34_lo"], r["ge34_hi"])

    def plain(r):
        return rate(r["k"], r["n"], r["pct"], r["lo"], r["hi"])

    # Panel 1: pseudo-delta >= 34 ms under each rule for its end (E4, E4b), primary set and normal beats (E7).
    p = "Pseudo-delta >= 34 ms"
    p1 = [("head", "Share of the steepest precordial slope")]
    for lab, rule, nkey, ann in (("20%", "20 % of steepest slope (S8)", "20 %", (False, False)),
                                 ("30% (main rule)", "main rule (30 % of steepest precordial slope)",
                                  "main rule (30 %)", (True, True)),
                                 ("40%", "40 % of steepest slope (S8)", "40 %", (True, False))):
        a = take(p, lab, "primary set", ge34(e4[(MAIN, rule)]), "E4_pseudo_delta_by_rule.csv")
        b = take(p, lab, "normally conducted beats", plain(e7["pseudo_delta"][nkey]["ge34"]),
                 "summary_added.json (E7)")
        p1.append(("pair", lab, a, b, ann, "main rule" in lab))
    p1.append(("head", "Fixed slope"))
    for lev in ("0.008", "0.016", "0.024", "0.032"):
        lab = f"{float(lev) * 1000:.0f} mV/s"
        a = take(p, lab, "primary set", ge34(e4b[(lev, MAIN)]), "E4b_absolute_slope_levels.csv")
        b = take(p, lab, "normally conducted beats", ge34(e4b[(lev, NARROW)]), "E4b_absolute_slope_levels.csv")
        p1.append(("pair", lab, a, b, (lev == "0.008", False), False))

    # Panel 2: Daniels MDI >= 0.55 by site of successful ablation (main run) and in normal beats (E7).
    crit = "daniels_mdi_ge_055"
    p = "Daniels MDI >= 0.55"

    def site(lab, group, ann=None, bold=False):
        return ("one", lab, take(p, lab, "arrhythmias", plain(rbg[(group, crit)]), "rates_by_group.csv"),
                "pvc", ann, bold)

    p2 = [("head", "Primary set"),
          site(f"All {cohort['Endocardial']}", "Endocardial", "pct", True),
          site("RVOT endocardium", "RVOT endocardium"),
          site("Aortomitral continuity", "AMC"),
          ("head", "Above the semilunar valves"),
          site("Pulmonary cusps", "Pulmonary cusps"),
          site("Aortic cusps", "Aortic cusps", "pct"),
          ("gap",),
          ("one", "Normally conducted beats",
           take(p, "Normally conducted beats", "normally conducted beats", plain(e7["criteria"][crit]),
                "summary_added.json (E7)"), "nb", "pct", False)]

    # Panel 3: IDT >= 85 ms and shortest RS >= 121 ms in the primary set by V1 pattern (E5), normal beats (E7).
    p3 = []
    for crit, head in (("berruezo_idt_ge_85", "Intrinsicoid deflection time ≥\u00a085\u00a0ms"),
                       ("berruezo_srs_ge_121", "Shortest RS ≥\u00a0121\u00a0ms")):
        if p3:
            p3.append(("gap",))
        p3.append(("head", head))
        for lab, pat, ann in (("LBBB pattern", LB, "pct"), ("RBBB pattern", RB, "kn")):
            p3.append(("one", lab, take(head, lab, "primary set", plain(e5[(MAIN, pat, crit)]),
                                        "E5_v1_pattern.csv"), "pvc", ann, False))
        p3.append(("one", "Normally conducted beats",
                   take(head, "Normally conducted beats", "normally conducted beats", plain(e7["criteria"][crit]),
                        "summary_added.json (E7)"), "nb", None, False))

    # Site of the RBBB-pattern records of the primary set (E5 record counts), for the message of panel 3.
    rb_main = int(e5[(MAIN, RB, "berruezo_idt_ge_85")]["n_records"])
    rb_amc = int(e5[("AMC", RB, "berruezo_idt_ge_85")]["n_records"])
    used.append(dict(panel="Intrinsicoid deflection time and shortest RS (message)",
                     row="RBBB-pattern records from the aortomitral continuity", series="primary set",
                     k=rb_amc, n=rb_main, pct="", lo="", hi="", source="E5_v1_pattern.csv (n_records)"))

    counts = dict(qc=summ["n_qc_pass"], primary=cohort["Endocardial"], rvot=cohort["RVOT endocardium"],
                  amc=cohort["AMC"], pulm=cohort["Pulmonary cusps"], aortic=cohort["Aortic cusps"],
                  summit=cohort["LV summit"], normal=e7["kept_qrs_under_120"], rb_main=rb_main, rb_amc=rb_amc)
    return p1, p2, p3, counts, used


class Page:
    """A full-figure axes in inches (x right, y down from the top) for panels and text."""

    def __init__(self):
        self.fig = plt.figure(figsize=(W, H), dpi=100)
        self.bg = self.fig.add_axes([0, 0, 1, 1])
        self.bg.set_xlim(0, W)
        self.bg.set_ylim(H, 0)
        self.bg.axis("off")
        self.r = self.fig.canvas.get_renderer()

    def width(self, s, size, weight="normal"):
        fp = FontProperties(family=FONT, size=size, weight=weight)
        w, _, _ = self.r.get_text_width_height_descent(s, fp, ismath=False)
        return w / self.fig.dpi

    def wrap(self, s, size, max_w, weight="normal"):
        lines, cur = [], ""
        for word in s.split(" "):
            t = f"{cur} {word}" if cur else word
            if cur and self.width(t, size, weight) > max_w:
                lines.append(cur)
                cur = word
            else:
                cur = t
        return lines + [cur]

    def text(self, x, y, s, size, weight="normal", color=F.INK, max_w=None, lh=1.3, ha="left"):
        """Write s with its first line's top at y; return the y under its last line."""
        lines = self.wrap(s, size, max_w, weight) if max_w else [s]
        step = size * lh / 72.0
        for i, ln in enumerate(lines):
            self.bg.text(x, y + i * step, ln, fontsize=size, fontweight=weight, color=color, ha=ha, va="top",
                         family=FONT)
        return y + len(lines) * step

    def height(self, s, size, max_w, weight="normal", lh=1.3):
        return len(self.wrap(s, size, max_w, weight)) * size * lh / 72.0

    def box(self, x, y, w, h, color):
        self.bg.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.09", fc=color,
                                         ec="none", zorder=0))


def mark(ax, r, yy, kind):
    if kind == "pvc":
        ax.plot([r["lo"], r["hi"]], [yy, yy], color=F.ACCENT, lw=2.0, solid_capstyle="butt", clip_on=False, zorder=2)
        ax.plot([r["pct"]], [yy], "o", color=F.ACCENT, ms=7.2, mec="white", mew=1.0, clip_on=False, zorder=3)
    else:
        ax.plot([r["lo"], r["hi"]], [yy, yy], color=F.INK2, lw=1.4, solid_capstyle="butt", clip_on=False, zorder=2)
        ax.plot([r["pct"]], [yy], "o", mfc=PANEL, mec=F.INK2, mew=1.3, ms=6.4, clip_on=False, zorder=3)


def note(ax, ax_w, pg, r, yy, how, kind):
    """Value label right of the interval, or left of it where the right side has no room."""
    s = f"{r['k']}/{r['n']}" if how == "kn" else ("0%" if r["k"] == 0 else f"{r['pct']:.1f}%")
    weight = "bold" if kind == "pvc" else "normal"
    span = (pg.width(s, 9, weight) + 6 / 72.0) / ax_w * 100.0
    right = r["hi"] + span <= 104 or r["lo"] - span < 0
    ax.annotate(s, (r["hi"] if right else r["lo"], yy), xytext=(6 if right else -6, 0), textcoords="offset points",
                ha="left" if right else "right", va="center", fontsize=9, family=FONT,
                color=F.INK if kind == "pvc" else F.INK2, fontweight=weight)


def rows_plot(pg, x, y, w, h, rows, label_w):
    """Dot-and-interval rows on a 0-100% axis in the box (x, y, w, h); labels in the first label_w inches."""
    n = len(rows)
    axis_h = 0.5
    unit = (h - axis_h) / n
    ax_x, ax_w = x + label_w, w - label_w - 0.16
    ax = pg.fig.add_axes([ax_x / W, 1 - (y + n * unit) / H, ax_w / W, n * unit / H])
    ax.set_xlim(0, 100)
    ax.set_ylim(n, 0)
    ax.patch.set_visible(False)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_yticks([])
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["0", "25", "50", "75", "100"])
    ax.tick_params(axis="x", length=0, labelsize=8.5, labelcolor=F.INK2, pad=4)
    spans, start = [], None
    for i, row in enumerate(rows + [("head",)]):
        if row[0] == "head":
            if start is not None:
                spans.append((start, i))
            start = None
        elif start is None:
            start = i
    for xv in (0, 25, 50, 75, 100):
        for a, b in spans:
            ax.plot([xv, xv], [a, b], color=F.GRID, lw=0.7, zorder=0, solid_capstyle="butt")
    ax.set_xlabel("Positive (%)", fontsize=8.5, color=F.INK2, labelpad=3, family=FONT)
    for i, row in enumerate(rows):
        yy = i + 0.5
        yin = y + yy * unit
        if row[0] == "gap":
            continue
        if row[0] == "head":
            pg.text(x, yin - 0.075, row[1], 9.2, "bold")
            continue
        label, bold = row[1], row[-1]
        lines = pg.wrap(label, 8.6, label_w - 0.22, "bold" if bold else "normal")
        step = 8.6 * 1.15 / 72.0
        top = yin - len(lines) * step / 2 - 0.01
        for j, ln in enumerate(lines):
            pg.bg.text(x + 0.14, top + j * step, ln, fontsize=8.6, va="top", ha="left", family=FONT, color=F.INK,
                       fontweight="bold" if bold else "normal")
        if row[0] == "pair":
            a, b, (ann_a, ann_b) = row[2], row[3], row[4]
            mark(ax, a, yy - 0.19, "pvc")
            mark(ax, b, yy + 0.19, "nb")
            if ann_a:
                note(ax, ax_w, pg, a, yy - 0.19, "pct", "pvc")
            if ann_b:
                note(ax, ax_w, pg, b, yy + 0.19, "pct", "nb")
        else:
            r, kind, how = row[2], row[3], row[4]
            mark(ax, r, yy, kind)
            if how:
                note(ax, ax_w, pg, r, yy, how, kind)


def draw(p1, p2, p3, c, out_dir):
    pg = Page()
    # Header: title fitted to the width, then the question.
    title = ("Electrocardiographic criteria for an epicardial origin in outflow-tract arrhythmias eliminated "
             "without epicardial ablation")
    size = 15.0
    while pg.width(title, size, "bold") > W - 2 * M and size > 11.5:
        size -= 0.25
    y = pg.text(M, 0.2, title, size, "bold", max_w=W - 2 * M)
    pg.text(M, y + 0.04, "How often are the published criteria positive, and how much does that depend on how "
            "they are measured?", 11.5, color=F.INK2, max_w=W - 2 * M)
    pg.bg.plot([M, W - M], [0.9, 0.9], color=F.GRID, lw=0.8)

    top, bottom = 1.38, 6.12
    dx0, dw = M, 2.74
    gap = 0.12
    fx0 = dx0 + dw + gap
    fw = (W - M - fx0 - 2 * gap) / 3

    # Shared legend over the three findings.
    handles = [Line2D([], [], color=F.ACCENT, lw=2.0, marker="o", ms=7.2, mec="white", mew=1.0,
                      label="Outflow-tract arrhythmias"),
               Line2D([], [], color=F.INK2, lw=1.4, marker="o", mfc=PANEL, mec=F.INK2, mew=1.3, ms=6.4,
                      label="Normally conducted beats, same recordings")]
    pg.bg.legend(handles=handles, loc="center left", bbox_to_anchor=(fx0 / W, 1 - 1.15 / H),
                 bbox_transform=pg.fig.transFigure, ncol=2, frameon=False, fontsize=9.2, handlelength=2.4,
                 columnspacing=2.2, borderaxespad=0, borderpad=0)

    # Design panel.
    dtop = 1.02
    pg.box(dx0, dtop, dw, bottom - dtop, PANEL)
    pad = 0.18
    tw = dw - 2 * pad
    yy = pg.text(dx0 + pad, dtop + pad, "Design", 11.5, "bold")
    blocks = [("Open database", "Zheng et al. 2020: raw 12-lead ECGs of outflow-tract arrhythmias with an "
               "ablation-confirmed origin; one centre in China"),
              (f"{c['qc']} recordings passed quality checks",
               f"Primary set: {c['primary']} eliminated from the RVOT endocardium ({c['rvot']}) or the "
               f"aortomitral continuity ({c['amc']}), without epicardial ablation. Also {c['pulm']} "
               f"pulmonary-cusp, {c['aortic']} aortic-cusp and {c['summit']} summit origins"),
              ("Negative control", f"{c['normal']} normally conducted beats from the same recordings"),
              ("Open code", "Six published interval criteria, scored automatically; the undefined end of the "
               "pseudo-delta wave was varied"),
              ("Pending", "Blinded check of the automatic measurements by expert readers")]
    for i, (lead, body) in enumerate(blocks):
        yy += 0.14
        if i:
            pg.bg.plot([dx0 + pad, dx0 + dw - pad], [yy - 0.07, yy - 0.07], color=F.GRID, lw=0.7)
        yy = pg.text(dx0 + pad, yy, lead, 9.4, "bold", max_w=tw)
        yy = pg.text(dx0 + pad, yy + 0.03, body, 9.0, max_w=tw, lh=1.27)
    assert yy < bottom - 0.08, f"design text runs to {yy:.2f} in, panel ends at {bottom:.2f} in"

    # Findings panels: titles, messages and rows aligned across the three.
    finds = [("Pseudo-delta wave ≥\u00a034\u00a0ms",
              "Positive in 0% to 81% of the primary set, depending on how steep a “fast deflection” must be, "
              "which the sources do not define", p1),
             ("Maximum deflection index ≥\u00a00.55",
              "Positive in one in eight of the primary set and in half of aortic-cusp origins", p2),
             ("Intrinsicoid deflection time and shortest RS",
              "In the primary set, seldom positive with an LBBB pattern but positive in about half with an RBBB "
              f"pattern ({c['rb_amc']} of those {c['rb_main']} from the aortomitral continuity)", p3)]
    tw = fw - 2 * pad
    th = max(pg.height(t, 11.2, tw, "bold") for t, _, _ in finds)
    mh = max(pg.height(m, 9.6, tw) for _, m, _ in finds)
    rows_top = top + pad + th + 0.06 + mh + 0.16
    for k, (t, m, rows) in enumerate(finds):
        x = fx0 + k * (fw + gap)
        pg.box(x, top, fw, bottom - top, PANEL)
        pg.text(x + pad, top + pad, t, 11.2, "bold", max_w=tw)
        pg.text(x + pad, top + pad + th + 0.06, m, 9.6, max_w=tw)
        rows_plot(pg, x + pad, rows_top, fw - pad, bottom - 0.1 - rows_top, rows, label_w=1.34)

    # Take-home band and footnote.
    hy, hh = bottom + 0.14, 0.72
    pg.box(M, hy, W - 2 * M, hh, TINT)
    lead_w = 2.1
    msg = ("Without site-specific validation that states its measurement rules, none of these criteria should be "
           "used to suggest an epicardial origin of an outflow-tract arrhythmia. With no confirmed epicardial "
           "case, sensitivity could not be assessed.")
    mw = W - 2 * M - lead_w - 0.5
    mh = pg.height(msg, 10.5, mw)
    pg.text(M + 0.25, hy + (hh - 11.0 * 1.3 / 72) / 2, "Take-home message", 11.0, "bold")
    pg.text(M + 0.25 + lead_w, hy + (hh - mh) / 2, msg, 10.5, max_w=mw)
    foot = ("Lines: Wilson 95% confidence intervals. RVOT, right ventricular outflow tract; LBBB and RBBB pattern, "
            "left and right bundle branch block pattern in V1. Data: Zheng et al., Scientific Data 2020 (open, CC0).")
    pg.text(M, hy + hh + 0.1, foot, 8.2, color=F.INK2, max_w=W - 2 * M)

    os.makedirs(out_dir, exist_ok=True)
    pg.fig.savefig(os.path.join(out_dir, "graphical_abstract.pdf"), facecolor="white")
    for name, dpi, kw in (("graphical_abstract.png", 300, {}),
                          ("graphical_abstract.tiff", 500, {"compression": "tiff_lzw"})):
        path = os.path.join(out_dir, name)
        pg.fig.savefig(path, dpi=dpi, facecolor="white")
        Image.open(path).convert("RGB").save(path, dpi=(dpi, dpi), **kw)  # no alpha channel for submission
    plt.close(pg.fig)


def main():
    an_dir, added_dir, out_dir = sys.argv[1:4]
    p1, p2, p3, counts, used = load(an_dir, added_dir)
    draw(p1, p2, p3, counts, out_dir)
    with open(os.path.join(out_dir, "values_used.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=["panel", "row", "series", "k", "n", "pct", "lo", "hi", "source"])
        wr.writeheader()
        wr.writerows(used)
    print("counts:", counts)
    for u in used:
        tail = f"{u['pct']:5.1f} ({u['lo']}-{u['hi']})" if u["pct"] != "" else "(count only)"
        print(f"{u['panel']:<38} {u['row']:<30} {u['series']:<26} {u['k']:>3}/{u['n']:<3} {tail}")
    print("graphical abstract in", out_dir)


if __name__ == "__main__":
    main()
