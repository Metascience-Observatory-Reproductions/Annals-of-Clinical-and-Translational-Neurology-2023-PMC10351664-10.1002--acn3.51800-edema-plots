"""Read the plotted dots of Figures 2-7 out of the article PDF and convert them to axis units.

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.1002--acn3.51800.pdf (open access, not redistributed with this repository).
Writes the two CSV files that every other script of this repository reads:

  axes.csv            the y-axis tick marks of each figure panel row (PDF y coordinate and tick label)
  <name>.csv          one row per plotted dot: figure, time, group, dot number, PDF x and y
                      coordinates (pt) and the value read off the y axis (Edema volume in mL, or NIHSS)

How it works: every dot of these ggplot figures is a filled circle (four Bezier curves, about
2.35 pt or 3.25 pt wide). Its centre is the centre of its bounding box. The y axis is calibrated
from the tick marks (a short horizontal line next to a numeric label): value = a + b * y_pt, fitted
by least squares over the ticks of the panel row (the largest tick residual is printed). Dots are
kept in the order in which the PDF draws them, which is the order of the rows of the plotted data.
The legend dots are recognised (isolated dots next to the words CVVH / IHD) and not exported.

Run:  python extract_figure_points.py
"""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1002--acn3.51800.pdf"
OUT = HERE / "Annals-of-Clinical-and-Translational-Neurology-2023-PMC10351664-10.1002--acn3.51800-edema-plots.csv"
AXES = HERE / "axes.csv"

# page -> (figure, plotted variable, group of the figure or None when both groups are drawn)
FIGURES = {
    6: ("Figure 2", "NIHSS", None),
    7: ("Figure 3", "NIHSS", "CVVH"),
    8: ("Figure 4", "NIHSS", "IHD"),
    9: ("Figure 5", "Edema volume", None),
    10: ("Figure 6", "Edema volume", "CVVH"),
    11: ("Figure 7", "Edema volume", "IHD"),
}
DAYS = ("day1", "day3", "day7", "day14")


def page_items(page):
    """Dots (filled circles) and tick marks of a page, in drawing order."""
    dots, ticks = [], []
    order = 0
    for d in page.get_drawings(extended=True):
        if d.get("type") in ("clip", "group"):
            continue
        order += 1
        r, ops = d["rect"], [it[0] for it in d["items"]]
        if (d.get("type") == "fs" and ops == ["c"] * 4 and 2.0 < r.width < 3.6
                and abs(r.width - r.height) < 0.05):
            dots.append({"order": order, "x": (r.x0 + r.x1) / 2, "y": (r.y0 + r.y1) / 2,
                         "fill": tuple(round(float(v), 2) for v in d["fill"])})
        elif d.get("type") == "s" and ops == ["l"] and r.height == 0 and 1 < r.width < 4:
            ticks.append((r.x0, r.y0))
    return dots, ticks


def tick_groups(page, ticks):
    """Tick marks with their numeric label, split into panel rows (a larger vertical gap)."""
    words = page.get_text("words")
    pts = []
    for x, y in ticks:
        lab = [w[4] for w in words if abs((w[1] + w[3]) / 2 - y) < 4 and x - 30 < w[2] < x + 1
               and re.fullmatch(r"\d+(\.\d+)?", w[4])]
        if lab:
            pts.append((y, float(lab[0])))
    pts.sort()
    sp = np.median(np.diff([p[0] for p in pts]))
    rows = [[pts[0]]]
    for a, b in zip(pts, pts[1:]):
        (rows.append([b]) if b[0] - a[0] > 1.3 * sp else rows[-1].append(b))
    return rows


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    doc = fitz.open(str(PDF))
    out_rows, axes_rows = [], []
    for pno, (fig, variable, fixed_group) in FIGURES.items():
        page = doc[pno - 1]
        words = page.get_text("words")
        dots, ticks = page_items(page)
        rows = tick_groups(page, ticks)
        fits = []
        for k, g in enumerate(rows):
            y = np.array([t[0] for t in g])
            v = np.array([t[1] for t in g])
            b, a = np.polyfit(y, v, 1)
            fits.append((a, b))
            print(f"{fig}: panel row {k}: {len(g)} ticks, value = {a:.5f} + {b:.6f} * y, "
                  f"largest tick residual {np.abs(a + b * y - v).max():.5f}")
            for yy, vv in g:
                axes_rows.append({"figure": fig, "page": pno, "panel_row": k, "tick_y_pt": f"{yy:.3f}",
                                  "tick_label": f"{vv:g}"})
        # panel row of each dot: the tick group nearest in y, split half way between the groups
        bounds = [(rows[i][-1][0] + rows[i + 1][0][0]) / 2 for i in range(len(rows) - 1)]
        for d in dots:
            d["row"] = int(sum(d["y"] > bnd for bnd in bounds))
        # clusters: colour x row x horizontal gap (a cluster of fewer than 5 dots is a legend key)
        by = defaultdict(list)
        for d in dots:
            by[(d["row"], d["fill"])].append(d)
        cl = []
        legend = []
        for (row, fill), ds in by.items():
            ds = sorted(ds, key=lambda d: d["x"])
            parts = [[ds[0]]]
            for a, b in zip(ds, ds[1:]):
                (parts.append([b]) if b["x"] - a["x"] > 25 else parts[-1].append(b))
            for p in parts:
                if len(p) >= 5:
                    cl.append(p)
                else:
                    legend.extend(p)
        # legend: the word to the right of an isolated dot names its group
        leg = {}
        for d in legend:
            near = [w for w in words if abs((w[1] + w[3]) / 2 - d["y"]) < 3 and 0 < w[0] - d["x"] < 14]
            if near:
                leg[d["fill"]] = near[0][4]
        # x tick labels (day1 ...) for single-panel figures; strip labels for the faceted ones
        xlabels = sorted([((w[0] + w[2]) / 2, w[4]) for w in words if w[4] in DAYS and w[1] > max(d["y"] for d in dots)])
        strips = []
        for i, w in enumerate(words):
            if w[4] == "time:" and i + 1 < len(words) and words[i + 1][4] in DAYS:
                strips.append(((words[i + 1][0] + words[i + 1][2]) / 2, words[i + 1][1], words[i + 1][4]))
        for c in cl:
            c.sort(key=lambda d: d["order"])
            xc = float(np.mean([d["x"] for d in c]))
            row = c[0]["row"]
            if fixed_group:
                group = fixed_group
                day = min(xlabels, key=lambda t: abs(t[0] - xc))[1]
            else:
                group = leg[c[0]["fill"]]
                above = [s for s in strips if s[1] < min(d["y"] for d in c)]
                lowest = max(s[1] for s in above)
                day = min((s for s in above if abs(s[1] - lowest) < 5), key=lambda s: abs(s[0] - xc))[2]
            a, b = fits[row]
            for i, d in enumerate(c, 1):
                out_rows.append({"figure": fig, "page": pno, "variable": variable, "time": day, "group": group,
                                 "dot": i, "draw_order": d["order"], "x_pt": f"{d['x']:.3f}",
                                 "y_pt": f"{d['y']:.4f}", "value": f"{a + b * d['y']:.5f}"})
    order = {"Figure 2": 0, "Figure 3": 1, "Figure 4": 2, "Figure 5": 3, "Figure 6": 4, "Figure 7": 5}
    out_rows.sort(key=lambda r: (order[r["figure"]], r["group"], DAYS.index(r["time"]), r["dot"]))
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0]))
        w.writeheader()
        w.writerows(out_rows)
    with open(AXES, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(axes_rows[0]))
        w.writeheader()
        w.writerows(axes_rows)
    n = defaultdict(int)
    for r in out_rows:
        n[(r["figure"], r["group"], r["time"])] += 1
    print(f"wrote {OUT.name}: {len(out_rows)} dots in {len(n)} columns (every column has "
          f"{sorted(set(n.values()))} dots); wrote {AXES.name}")


if __name__ == "__main__":
    main()
