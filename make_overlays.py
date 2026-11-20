"""Overlay the generated values on Figures 5, 6 and 7 of the article PDF.

For each figure: left, the figure as published; right, the same figure with
  - every dot that replay.py reproduces circled in red,
  - the generated value (mean + sd * z of set.seed(1); rnorm) drawn as a cross
    at the dot's own x position and the y position of the generated value,
  - dots that are not reproduced (days 1 and 3) circled in grey,
  - each reproduced column labelled with its stream positions and mean/sd.

Writes overlays/figure_5_overlay.png, figure_6_overlay.png, figure_7_overlay.png
(and a zoomed figure_5_zoom.png). Needs PyMuPDF, NumPy and matplotlib. Run replay.py first: it writes compare.csv.
"""
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import csv

import numpy as np
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1002--acn3.51800.pdf"
DOTS = HERE / "Annals-of-Clinical-and-Translational-Neurology-2023-PMC10351664-10.1002--acn3.51800-edema-plots.csv"
OUT = HERE / "overlays"
ZOOM = 6  # render scale (pixels per pt)

RECIPES = {  # (time, group) -> label
    ("day7", "CVVH"): "draws 120-149\n23.26 + 5.38 z",
    ("day7", "IHD"): "draws 150-179\n31.52 + 6.25 z",
    ("day14", "CVVH"): "draws 210-239\n19.26 + 4.32 z",
    ("day14", "IHD"): "draws 240-269\n31.52 + 5.64 z",
}


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def main():
    OUT.mkdir(exist_ok=True)
    key = lambda r: (r["figure"], r["time"], r["group"], r["dot"])
    gen = {key(r): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    d = []                                   # one dict per dot of Figures 2-7
    for r in csv.DictReader(open(DOTS)):
        g = gen.get(key(r))
        d.append({"figure": r["figure"], "page": int(r["page"]), "time": r["time"], "group": r["group"],
                  "x": float(r["x_pt"]), "y": float(r["y_pt"]), "value": float(r["value"]),
                  "generated": float(g["generated"]) if g else None, "diff": float(g["diff"]) if g else None})

    # y position (pt) of the generated value: value is linear in y_pt within a column
    cols = {}
    for r in d:
        cols.setdefault((r["figure"], r["time"], r["group"]), []).append(r)
    for col in cols.values():
        a, b = np.polyfit([r["value"] for r in col], [r["y"] for r in col], 1)   # y_pt = a * value + b
        for r in col:
            r["y_gen"] = a * r["generated"] + b if r["generated"] is not None else None

    doc = fitz.open(PDF)
    for fig in ["Figure 5", "Figure 6", "Figure 7"]:
        f = [r for r in d if r["figure"] == fig]
        page = doc[f[0]["page"] - 1]
        xs, ys = [r["x"] for r in f], [r["y"] for r in f]
        # crop: the figure's dots with a margin for axes, titles, labels and the legend
        x0, x1 = min(xs) - 75, max(xs) + 95
        y0, y1 = min(ys) - 70, max(ys) + 45
        if fig == "Figure 5":  # two panel rows: include the whole row of panels
            y0 -= 10
        clip = fitz.Rect(max(x0, 0), max(y0, 0), min(x1, page.rect.width), min(y1, page.rect.height))
        img = render(page, clip)
        ext = [clip.x0, clip.x1, clip.y1, clip.y0]

        sim = [r for r in f if r["generated"] is not None]
        other = [r for r in f if r["generated"] is None]
        xy = lambda rows, k="y": ([r["x"] for r in rows], [r[k] for r in rows])
        n_fig = len(sim)

        w_in = 7.5 * (clip.width / max(clip.width, clip.height)) + 0.5
        h_in = 7.5 * (clip.height / max(clip.width, clip.height)) + 0.9
        fig_, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=200)
        for ax in axes:
            ax.imshow(img, extent=ext, interpolation="lanczos")
            ax.set_xlim(clip.x0, clip.x1)
            ax.set_ylim(clip.y1, clip.y0)
            ax.axis("off")
        axes[0].set_title(f"{fig} as published", fontsize=11)
        axes[1].set_title(f"{fig}: {n_fig} of {len(f)} dots reproduced by R set.seed(1); rnorm()", fontsize=11)

        ax = axes[1]
        ax.scatter(*xy(other), s=26, facecolors="none", edgecolors="0.55", linewidths=0.7)
        ax.scatter(*xy(sim), s=30, facecolors="none", edgecolors="#d62728", linewidths=0.9)
        ax.scatter(*xy(sim, "y_gen"), s=14, marker="+", color="black", linewidths=0.8)
        for (t, g), label in RECIPES.items():
            col = [r for r in sim if (r["time"], r["group"]) == (t, g)]
            if not col:
                continue
            ax.annotate(label, (np.mean([r["x"] for r in col]), min(r["y"] for r in col) - 4),
                        ha="center", va="bottom", fontsize=5.5, color="#d62728",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#d62728", lw=0.4, alpha=0.9))
        handles = [
            Line2D([], [], ls="", marker="o", mfc="none", mec="#d62728", label="published dot, reproduced"),
            Line2D([], [], ls="", marker="+", color="black", label="generated value (mean + sd z)"),
            Line2D([], [], ls="", marker="o", mfc="none", mec="0.55", label="published dot, not reproduced"),
        ]
        fig_.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
        fig_.text(0.5, 0.045, f"max |published - generated| in this figure: {max(abs(r['diff']) for r in sim):.4f} mL",
                  ha="center", fontsize=7.5, color="0.3")
        fig_.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.1, wspace=0.03)
        name = fig.lower().replace(" ", "_")
        fig_.savefig(OUT / f"{name}_overlay.png")
        plt.close(fig_)

        if fig == "Figure 5":  # close-up of one reproduced column, to show the crosses sit on the dots
            col = [r for r in sim if (r["time"], r["group"]) == ("day7", "CVVH")]
            cx, cy = xy(col)
            zc = fitz.Rect(min(cx) - 8, min(cy) - 8, max(cx) + 8, max(cy) + 8)
            zimg = render(page, zc)
            fz, axz = plt.subplots(figsize=(4, 4 * zc.height / zc.width + 0.6), dpi=250)
            axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
            axz.scatter(cx, cy, s=90, facecolors="none", edgecolors="#d62728", linewidths=0.8)
            axz.scatter(*xy(col, "y_gen"), s=60, marker="+", color="black", linewidths=0.8)
            axz.set_xlim(zc.x0, zc.x1); axz.set_ylim(zc.y1, zc.y0); axz.axis("off")
            axz.set_title("Figure 5, CVVH day 7 (close-up)\nred ring = published dot, black + = 23.26 + 5.38 z[121:150]",
                          fontsize=7)
            fz.tight_layout()
            fz.savefig(OUT / "figure_5_zoom_cvvh_day7.png")
            plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
