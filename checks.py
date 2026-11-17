"""Consistency checks on the plotted values; they need no generator beyond replay.py's R port.

Run:  python checks.py        (needs numpy and scipy; reads the CSV files written by
                               extract_figure_points.py)
"""

import csv
from collections import defaultdict

import numpy as np
from scipy import stats

from replay import DATA, HERE, RECIPE, TOL, r_set_seed, rnorm_std

DAYS = ("day1", "day3", "day7", "day14")
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
cols = defaultdict(list)                       # (figure, group, time) -> dots in drawing order
for r in rows:
    cols[(r["figure"], r["group"], r["time"])].append(r)
val = {k: np.array([float(r["value"]) for r in v]) for k, v in cols.items()}

rs = r_set_seed(1)
z = rnorm_std(rs, 3000)                        # rnorm(3000) after set.seed(1)

print("1. What was read from the PDF")
print(f"   {len(rows)} dots in {len(cols)} columns of 30 (Figures 2-4: NIHSS, Figures 5-7: Edema volume)")
axes = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))
res, uneven = [], []
for fig in sorted({a["figure"] for a in axes}):
    for row in sorted({a["panel_row"] for a in axes if a["figure"] == fig}):
        tk = sorted((float(a["tick_y_pt"]), float(a["tick_label"])) for a in axes
                    if a["figure"] == fig and a["panel_row"] == row)
        y, v = np.array([p[0] for p in tk]), np.array([p[1] for p in tk])
        b, a = np.polyfit(y, v, 1)
        res.append(np.abs(a + b * y - v).max())
        uneven.append(np.ptp(np.diff(y)))
print(f"   y-axis calibration from the tick marks: largest tick residual {max(res):.5f} axis units; "
      f"within a panel row, ticks that are 10 (or 5) axis units apart differ in spacing by up to {max(uneven):.3f} pt")

print("\n2. The same patients are drawn in Figures 5, 6 and 7")
for grp, fig in (("CVVH", "Figure 6"), ("IHD", "Figure 7")):
    d = [np.abs(val[("Figure 5", grp, t)] - val[(fig, grp, t)]).max() for t in DAYS]
    print(f"   {grp}: largest difference between the Figure 5 and {fig} values, per day: "
          + ", ".join(f"{x:.4f}" for x in d) + " mL")

print("\n3. Least-squares fit of each reproduced block to its draws (not constrained to round numbers)")
for (grp, day), (first, mean, sd) in RECIPE.items():
    for fig in ("Figure 5", "Figure 6" if grp == "CVVH" else "Figure 7"):
        zz = z[first:first + 30]
        b, a = np.polyfit(zz, val[(fig, grp, day)], 1)
        print(f"   {grp} {day} {fig}: value = {a:.4f} + {b:.4f} * z   (recipe {mean} + {sd} * z)   "
              f"|a - {mean}| = {abs(a - mean):.4f}, |b - {sd}| = {abs(b - sd):.4f}")

print("\n4. Controls for the tolerance")
hits = defaultdict(int)
for (grp, day), (first, mean, sd) in RECIPE.items():
    v = val[("Figure 5", grp, day)]
    for off in range(0, 3000 - 30):
        n = int((np.abs(v - (mean + sd * z[off:off + 30])) <= TOL).sum())
        hits[(grp, day, off)] = n
    wrong = [n for (g, d, o), n in hits.items() if (g, d) == (grp, day) and o != first]
    print(f"   {grp} {day}: {hits[(grp, day, first)]} of 30 dots within {TOL} mL at draw {first}; "
          f"the most at any of the other {len(wrong)} start positions 0-2969 is {max(wrong)}")
gen = np.concatenate([mean + sd * z[first:first + 30] for (g, d), (first, mean, sd) in RECIPE.items()])
pub = np.concatenate([val[("Figure 5", g, d)] for (g, d) in RECIPE])
for dec in (3, 2, 1):
    print(f"   the generated values rounded to {dec} decimal(s): "
          f"{int((np.abs(pub - np.round(gen, dec)) <= TOL).sum())} of {len(pub)} Figure 5 dots within {TOL} mL")
print(f"   the unrounded draws: {int((np.abs(pub - gen) <= TOL).sum())} of {len(pub)}")

print("\n5. Edema volume columns of days 1 and 3 (not reproduced)")
for grp in ("CVVH", "IHD"):
    for day in ("day1", "day3"):
        v = val[("Figure 5", grp, day)]
        vz = (v - v.mean()) / v.std()
        w = np.lib.stride_tricks.sliding_window_view(z, 30)
        r = ((w - w.mean(1, keepdims=True)) / w.std(1, keepdims=True) * vz).mean(1)
        i = int(np.argmax(np.abs(r)))
        print(f"   {grp} {day}: best correlation with 30 consecutive rnorm() draws after set.seed(1), any start "
              f"position 0-2969: {abs(r[i]):.3f} (at {i}); the reproduced blocks give 1.000")
dup = []
for k, v in cols.items():
    ys = [r["y_pt"] for r in v]
    for y in sorted({y for y in ys if ys.count(y) > 1}):
        dup.append((k, y, [r["dot"] for r in v if r["y_pt"] == y]))
print("   dots with exactly the same y coordinate (to 0.0001 pt) in one column:")
for k, y, dots in dup:
    print(f"     {k[0]}, {k[1]}, {k[2]}: dots {', '.join(dots)} at y = {y} pt")

print("\n6. NIHSS (Figures 2-4): integer scores with a vertical jitter")
for grp, fig in (("CVVH", "Figure 3"), ("IHD", "Figure 4")):
    dev, same = [], 0
    for day in DAYS:
        a, b = val[("Figure 2", grp, day)], val[(fig, grp, day)]
        dev += [np.abs(a - np.round(a)).max(), np.abs(b - np.round(b)).max()]
        same += int(np.array_equal(np.round(a), np.round(b)))
    print(f"   {grp}: largest distance of a dot from the nearest integer {max(dev):.2f}; Figure 2 and {fig} "
          f"have the same integer scores in the same order in {same} of 4 days "
          f"(largest raw difference {max(np.abs(val[('Figure 2', grp, d)] - val[(fig, grp, d)]).max() for d in DAYS):.2f})")
best = 0.0
for fig, grp in (("Figure 3", "CVVH"), ("Figure 4", "IHD")):
    for day in DAYS:
        v = val[(fig, grp, day)]
        vz = (v - v.mean()) / v.std()
        w = np.lib.stride_tricks.sliding_window_view(z, 30)
        r = ((w - w.mean(1, keepdims=True)) / w.std(1, keepdims=True) * vz).mean(1)
        best = max(best, float(np.abs(r).max()))
print(f"   best correlation of any of these 8 NIHSS columns with 30 consecutive rnorm() draws after set.seed(1) "
      f"(any start position 0-2969): {best:.3f}")

print("\n7. The paper's own statistics, recomputed from the plotted values (Figure 5)")
ep = {k: v for k, v in val.items() if k[0] == "Figure 5"}
paper_p = {"day1": "p = 0.27", "day3": "p = 0.59", "day7": "p < 0.0001", "day14": "p < 0.0001"}
for d in DAYS:
    a, b = ep[("Figure 5", "CVVH", d)], ep[("Figure 5", "IHD", d)]
    print(f"   {d}: CVVH mean {a.mean():.2f} (SD {a.std(ddof=1):.2f}), IHD mean {b.mean():.2f} (SD {b.std(ddof=1):.2f}); "
          f"t-test p = {stats.ttest_ind(a, b).pvalue:.3g}, Wilcoxon rank-sum p = {stats.mannwhitneyu(a, b, method='asymptotic').pvalue:.3g}; "
          f"Figure 5 prints {paper_p[d]}")
print("   Figures 6 and 7 (group over time):")
paper = {"CVVH": ("Anova, p = 0.064", ["0.32", "0.16", "0.37"]), "IHD": ("Anova, p < 0.0001", ["0.52", "<0.0001", "<0.0001"])}
for grp, fig in (("CVVH", "Figure 6"), ("IHD", "Figure 7")):
    c = [val[(fig, grp, d)] for d in DAYS]
    pa = stats.f_oneway(*c).pvalue
    pw = [stats.mannwhitneyu(c[0], x, method="asymptotic").pvalue for x in c[1:]]
    pe = [stats.mannwhitneyu(c[0], x, method="exact").pvalue for x in c[1:]]
    print(f"   {grp}: one-way ANOVA p = {pa:.3g} (printed {paper[grp][0]}); day 1 versus day 3, 7, 14, Wilcoxon "
          f"rank-sum asymptotic p = " + ", ".join(f"{p:.3g}" for p in pw) + "; exact p = " + ", ".join(f"{p:.3g}" for p in pe)
          + "; printed " + ", ".join(paper[grp][1]))

kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
if kit.exists():
    print("\n8. The screen's replay kit lists dot coordinates; are they among the extracted ones?")
    allx = np.array([float(r["y_pt"]) for r in rows if r["figure"] in ("Figure 5", "Figure 6", "Figure 7")])
    kv = [float(r["published"]) for r in csv.DictReader(open(kit, encoding="utf-8"))]
    near = sum(float(np.abs(allx - v).min()) <= 0.0006 for v in kv)
    print(f"   {near} of {len(kv)} kit coordinates equal a y coordinate extracted from Figures 5-7 to within 0.0006 pt")
