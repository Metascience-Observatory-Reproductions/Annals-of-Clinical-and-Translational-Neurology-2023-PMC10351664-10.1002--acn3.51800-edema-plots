"""Write the two CSV files that were given to `rngdetect screen` (one column per plotted block).

edema_columns.csv   the 8 Edema volume columns of Figure 5 (value in mL, drawing order)
nihss_columns.csv   the 8 NIHSS columns of Figures 3 and 4, rounded to the nearest integer score

Run from the repository root:  python screen/make_inputs.py
Then (rngdetect is a separate tool, not needed for anything else here):
    python -m rngdetect.cli screen screen/edema_columns.csv --jobs 1 --out screen/
    python -m rngdetect.cli screen screen/nihss_columns.csv --jobs 1 --out screen/
(The two JSON files in this folder are that output, with the local repository path replaced by <repo>.)
"""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
rows = list(csv.DictReader(open(next(ROOT.glob("*-edema-plots.csv")), encoding="utf-8")))
DAYS = ("day1", "day3", "day7", "day14")


def write(name, cols):
    with open(HERE / name, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(list(cols))
        for i in range(30):
            w.writerow([cols[c][i] for c in cols])


edema = {f"Edema volume {g} {d}": [f"{float(r['value']):.4f}" for r in rows
                                    if r["figure"] == "Figure 5" and r["group"] == g and r["time"] == d]
         for g in ("CVVH", "IHD") for d in DAYS}
nihss = {f"NIHSS {g} {d}": [str(round(float(r["value"]))) for r in rows
                             if r["figure"] == fig and r["group"] == g and r["time"] == d]
         for g, fig in (("CVVH", "Figure 3"), ("IHD", "Figure 4")) for d in DAYS}
write("edema_columns.csv", edema)
write("nihss_columns.csv", nihss)
print("wrote edema_columns.csv (8 columns) and nihss_columns.csv (8 columns)")
