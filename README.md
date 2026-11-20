# Reproducing data in "Efficacy of two hemodialyses in patients with chronic renal failure complicated by massive intracerebral hemorrhage" with a random number generator

**Summary**

- The heights of 240 dots in Figures 5, 6 and 7 (cerebral edema volume of each patient on postoperative days 7 and 14, CVVH and IHD group: 4 columns of 30 patients, each drawn in Figure 5 and again in Figure 6 or 7) equal, to within 0.0020 mL, `mean + sd * z` for the standard normals `z` of R's `set.seed(1); rnorm(270)`, with a mean and SD of two decimals. `python replay.py` reproduces all 240.
- Each column is 30 consecutive draws, starting at draws 120, 150, 210 and 240 (0-based) of one stream.
- The captions call the dots "cerebral edema volumes"; the Methods say they were "calculated using 3D Slicer software" from CT scans. The article never says they were simulated and has no data availability statement.
- These are dot positions in a vector figure, not printed digits, so the match is to the figure's resolution (0.0020 mL, about 0.014 pt in Figure 6), not to a printed rounding step. No other start position among the first 3,000 draws puts more than 1 of 30 dots of a column within the tolerance.
- The day 1 and day 3 edema columns and all NIHSS dots (Figures 2–4) are **not** reproduced. The p-values printed in the figures agree with the plotted dots, reproduced columns included.

## Paper

Zhu X, Han Q, Xia L, Shang J, Yan X. "Efficacy of two hemodialyses in patients with chronic renal failure complicated by massive intracerebral hemorrhage". *Annals of Clinical and Translational Neurology* 2023; 10(7): 1186–1199.
DOI: [10.1002/acn3.51800](https://doi.org/10.1002/acn3.51800) · Europe PMC: [PMC10351664](https://europepmc.org/article/PMC/PMC10351664)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

A randomized comparison of continuous veno-venous hemofiltration (CVVH) and intermittent hemodialysis (IHD), 30 analysed patients per group. Figures 2–7 are box plots with one dot per patient and day:

- Figure 5: "Comparison of the cerebral edema volumes between the continuous veno-venous hemofiltration (CVVH) and intermittent hemodialysis (IHD) groups on days 1, 3, 7, and 14 post-minimally invasive puncture and drainage (MIPD)." Four panels, y axis "Edema volume". Figures 6 (CVVH group) and 7 (IHD group) show the same data in one panel, y axis "Edema volume(ml)". Figures 2–4 show NIHSS scores in the same layout.
- Methods, "Clinical variables": "On 1, 3, 7, and 14 days after the MIPD procedure, the following clinical variables were recorded and compared between the two groups: postoperative NIHSS score, edema volume, …"; "The edema volume was determined in the low-density area around the hematoma, and it was calculated using 3D Slicer software (3D-Slicer4.9.0) according to the coniglobus formula ABC/2 in the cranial computed tomography (CT) scan."
- Statistical analysis: "The utilized statistical software was R 4.05". The only randomness described is the allocation ("the randomization sequence was computer-generated").
- There is no data availability statement or supplementary file, and no mean or SD of the postoperative edema volumes is printed.

## Finding

```r
set.seed(1)
z <- rnorm(270)
cvvh_day7  <- 23.26 + 5.38 * z[121:150]    # i.e. rnorm(30, 23.26, 5.38) after 120 draws
ihd_day7   <- 31.52 + 6.25 * z[151:180]
cvvh_day14 <- 19.26 + 4.32 * z[211:240]
ihd_day14  <- 31.52 + 5.64 * z[241:270]
```

- Each column is 30 consecutive draws in order, one per dot in drawing order (the row order of the plotted data). The values are **unrounded**: rounding the draws to 3 decimals still matches all 120 Figure 5 dots, 2 decimals only 60, 1 decimal only 6 (`checks.py`, item 4).
- The means and SDs were not tuned: an unconstrained fit gives 23.2598 + 5.3799 z, 31.5198 + 6.2500 z, 19.2600 + 4.3200 z and 31.5199 + 5.6400 z (Figure 5), each within 0.0006 of a two-decimal value (item 3). Both IHD columns share the mean 31.52.
- The start positions 120, 150, 210 and 240 are multiples of 30. Draws 0–119 and 180–209 are unaccounted for.
- The paper does not state that the values were simulated.

**Tolerance.** `extract_figure_points.py` reads each dot's centre from the PDF's vector graphics and converts it to mL with the tick marks of its y axis. A dot position has no printed digits, so `replay.py` uses TOL = 0.0025 mL (about 0.017 pt in Figures 6 and 7, under 1% of the 2.35 pt dot). That is of the same order as the irregularity of the PDF's own tick spacing (up to 0.010 pt, item 1). The largest difference is 0.0020 mL; all are in `compare.csv`. The same patient's value differs by up to 0.0030 mL between Figure 5 and Figure 6 or 7 (item 2).

`python replay.py` (NumPy only; R's generator written out from its documented algorithm) and `Rscript replay.R` (R's own `rnorm`) both end with:

```
240 of 240 Edema volume values (Figures 5-7, days 7 and 14) within 0.0025 mL of set.seed(1) rnorm() draws
```

## Published vs generated values

Figure 5, first, second and last dot of each column (`compare.csv` has all 240, including Figures 6 and 7). `published` is read off the y axis; `generated` is `mean + sd * z`.

<table>
<tr><th rowspan="2">Figure 5 panel</th><th rowspan="2">dot</th><th rowspan="2">stream position</th><th colspan="3">Edema volume (mL)</th></tr>
<tr><th>published</th><th>generated</th><th>diff</th></tr>
<tr><td>CVVH, day7</td><td>1</td><td>120</td><td>20.5379</td><td>20.5379</td><td>-1.89e-05</td></tr>
<tr><td>CVVH, day7</td><td>2</td><td>121</td><td>30.4847</td><td>30.4855</td><td>-8.89e-04</td></tr>
<tr><td>CVVH, day7</td><td>30</td><td>149</td><td>14.4337</td><td>14.4335</td><td>1.48e-04</td></tr>
<tr><td>IHD, day7</td><td>1</td><td>150</td><td>34.3336</td><td>34.3337</td><td>-4.94e-05</td></tr>
<tr><td>IHD, day7</td><td>2</td><td>151</td><td>31.4032</td><td>31.4040</td><td>-8.51e-04</td></tr>
<tr><td>IHD, day7</td><td>30</td><td>179</td><td>39.0687</td><td>39.0694</td><td>-7.47e-04</td></tr>
<tr><td>CVVH, day14</td><td>1</td><td>210</td><td>18.5502</td><td>18.5499</td><td>2.94e-04</td></tr>
<tr><td>CVVH, day14</td><td>2</td><td>211</td><td>21.0773</td><td>21.0774</td><td>-1.31e-04</td></tr>
<tr><td>CVVH, day14</td><td>30</td><td>239</td><td>19.2369</td><td>19.2369</td><td>1.62e-05</td></tr>
<tr><td>IHD, day14</td><td>1</td><td>240</td><td>35.5090</td><td>35.5092</td><td>-2.12e-04</td></tr>
<tr><td>IHD, day14</td><td>2</td><td>241</td><td>37.3525</td><td>37.3524</td><td>1.32e-04</td></tr>
<tr><td>IHD, day14</td><td>30</td><td>269</td><td>26.2199</td><td>26.2194</td><td>4.87e-04</td></tr>
</table>

## Figure overlays

Red ring: a published dot the generator reproduces. Black `+`: the generated value, at the dot's own x position. Grey ring: a dot that is not reproduced (`python make_overlays.py`).

![Figure 5: 120 of 240 dots reproduced](overlays/figure_5_overlay.png)
Figure 5 of Zhu et al. 2023 (CC BY-NC-ND 4.0), with markers added.

![Figure 6: 60 of 120 dots reproduced](overlays/figure_6_overlay.png)
Figure 6 of Zhu et al. 2023 (CC BY-NC-ND 4.0), with markers added.

![Figure 7: 60 of 120 dots reproduced](overlays/figure_7_overlay.png)
Figure 7 of Zhu et al. 2023 (CC BY-NC-ND 4.0), with markers added.

![Figure 5, CVVH day 7, close-up](overlays/figure_5_zoom_cvvh_day7.png)
Close-up of Figure 5 of Zhu et al. 2023 (CC BY-NC-ND 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Reading the PDF.** 960 dots in 32 columns of 30 are read from Figures 2–7. Largest tick residual of the axis calibration: 0.00091 axis units. Within a panel row, ticks 10 (or 5) units apart differ in spacing by up to 0.010 pt.
2. **Same patients in Figures 5, 6 and 7.** Matching columns differ by at most 0.0030 mL.
3. **Unconstrained fit** of each reproduced column to its draws: means and SDs within 0.0006 of 23.26 / 5.38, 31.52 / 6.25, 19.26 / 4.32, 31.52 / 5.64.
4. **Controls.** 30 of 30 dots are within 0.0025 mL at the recipe's start position; the most at any of the other 2,969 start positions (0–2969) is 1. Rounding the draws to 3, 2 and 1 decimals leaves 120, 60 and 6 of 120 Figure 5 dots within tolerance.
5. **Day 1 and day 3 edema columns.** Best correlation with 30 consecutive draws of the same stream, over every start position 0–2969: 0.609–0.638 (reproduced columns: 1.000). In IHD day 1 two patients have the same y coordinate to 0.0001 pt in Figures 5 and 7 (dots 10 and 18, 21.709 mL).
6. **NIHSS (Figures 2–4).** Every dot is within 0.40 of an integer; the integer scores agree between Figure 2 and Figures 3/4 (4 of 4 days, both groups) while raw heights differ by up to 0.80: integer scores with a vertical jitter of up to ±0.4. Best correlation of the 8 columns with the stream: 0.699.
7. **The printed statistics come from the plotted dots.** Figure 5, t-test on the dots: p = 0.269 (day 1) and 0.588 (day 3), printed "p = 0.27" and "p = 0.59"; p = 2.5e-10 and 1.9e-15 (days 7, 14), printed "p < 0.0001". CVVH ANOVA p = 0.0639, printed "Anova, p = 0.064". Day 1 versus days 3, 7, 14 (CVVH), Wilcoxon rank-sum (not named in the paper's Statistical analysis section) exact p = 0.321, 0.164, 0.366, printed 0.32, 0.16, 0.37; IHD day 1 versus day 3: 0.523, printed 0.52. These use reproduced and unreproduced columns alike.

`screen/` holds the input and output of an independent `rngdetect screen` (default matchers, all indexed generators and seeds) of the 8 Figure 5 edema columns and the 8 NIHSS columns (`screen/make_inputs.py`). It found four hits on the edema columns, the four above (R Mersenne Twister, 30 values each), and none on the NIHSS columns.

## Not explained

- **Edema volume, days 1 and 3, both groups (4 columns of 30).** Not reproduced by the screen or by this stream at any start position (item 5). They may be measured values, or come from a generator the screen does not index.
- **NIHSS, all 8 columns:** no hit.
- **Stream positions 0–119 and 180–209.** What, if anything, used these draws is unknown.
- **Residuals up to 0.0020 mL.** The dots are not exactly on the generated values. The differences are of the same size as the PDF's tick-spacing irregularity and differ between figures (item 2), so they are probably a property of the figure export; this was not verified.
- **How the values reached the figures.** A match does not say. The paper prints no means or SDs for these columns to compare with the two-decimal ones.

## Technical notes

- R's `rnorm` (inversion) uses two uniform words per normal; `z[121:150]` is the 121st to 150th normal after `set.seed(1)`. The detector labelled the stream `r_mt:normal:even`, seed 1, and also `r_mt:normal:odd`, seed 0. `set.seed(0); runif(1); rnorm(...)` gives the same normals as `set.seed(1)` except at 1-based positions 114 and 227. Position 227 is inside the CVVH day 14 column and its dot matches `set.seed(1)`, so seed 1 is the one that reproduces all 240 dots (`Rscript replay.R` prints this).
- The screen's replay kit (`rngdetect_replay_kit/`, "Generator details" above) lists 129 dot coordinates in 7 blocks of 9–30 dots (125 claimed). All 129 occur among the y coordinates extracted here (`checks.py`, item 8); the kit covers part of the 240 dots. It compares PDF coordinates in points with a float32-sized tolerance, which a position without printed digits cannot meet, so it reports 0 reproduced and 123 "within the screen's fit tolerance". This repository converts the dots to mL and uses the explicit tolerance above.

## Open checks

- The authors' R script or patient-level data would show whether the day 7 and day 14 columns are measurements or generated. None is available.
- The vector figure files from the authors would show the cause of the 0.002 mL residual.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF figure screen, 2026-11-17).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10351664.1/PMC10351664.1.pdf [page 10], y 'p10-fam0' | — (R's generator) | R: `set.seed(0)`, then `runif(1)`, then `262.0992534359049 + -29.590686240585033 * rnorm(240)` | 210–239 | 0 of 29 |
| F2B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10351664.1/PMC10351664.1.pdf [page 10], y 'p10-fam0' | — (R's generator) | R: `set.seed(1)`, then `262.09915063166295 + -29.591536927405123 * rnorm(222)` | 210–221 | 0 of 11 |
| F3B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10351664.1/PMC10351664.1.pdf [page 11], y 'p11-fam0' | — (R's generator) | R: `set.seed(1)`, then `213.40468550325605 + -39.13968347076651 * rnorm(255)` | 240–254 | 0 of 15 |
| F3B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10351664.1/PMC10351664.1.pdf [page 11], y 'p11-fam0' | — (R's generator) | R: `set.seed(1)`, then `213.4044625591956 + -39.140877308171355 * rnorm(265)` | 256–264 | 0 of 9 |
| F4B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10351664.1/PMC10351664.1.pdf [page 9], y 'p9-fam0' | — (R's generator) | R: `set.seed(0)`, then `runif(1)`, then `233.45870568156565 + -16.663843946213337 * rnorm(235)` | 210–234 | 0 of 25 |
| F5B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10351664.1/PMC10351664.1.pdf [page 9], y 'p9-fam0' | — (R's generator) | R: `set.seed(1)`, then `186.16761468865516 + -21.75624631119123 * rnorm(260)` | 240–259 | 0 of 19 |
| F5B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10351664.1/PMC10351664.1.pdf [page 9], y 'p9-fam0' | — (R's generator) | R: `set.seed(1)`, then `393.1052108238911 + -24.109007691792517 * rnorm(168)` | 150–167 | 0 of 17 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Annals-of-Clinical-and-Translational-Neurology-2023-PMC10351664-10.1002--acn3.51800-edema-plots.csv` | the 960 dots read from Figures 2–7: figure, time, group, dot (drawing order), PDF x and y (pt), value on the y axis |
| `axes.csv` | y-axis tick marks (PDF y and label) used for the calibration |
| `extract_figure_points.py` | reads the dots and axes from the article PDF (PyMuPDF; `sources/10.1002--acn3.51800.pdf`) |
| `replay.py`, `replay.R` | regenerate the 240 dots (NumPy only; R); `replay.py` writes `compare.csv` |
| `compare.csv` | published, generated (exact) and difference for each dot, with its stream position |
| `checks.py` | the supporting observations (needs SciPy) |
| `make_overlays.py`, `overlays/` | the figure overlays above (PyMuPDF, matplotlib; reads `compare.csv` and `sources/10.1002--acn3.51800.pdf`) |
| `screen/` | input and output of the independent `rngdetect screen` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
python extract_figure_points.py   # optional: rebuilds the CSV from sources/10.1002--acn3.51800.pdf
python make_overlays.py           # optional: redraws overlays/ (needs the same PDF)
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding statement). "This work was funded by Excellent Teaching Team of “Qinglan Project”; Xuzhou National Clinical Key Specialty Cultivation Project grant 2018ZK004; Jiangsu Provincial Commission of Health and Family Planning 10.13039/501100010854 grant LGY2019085; The Excellent Young and Middle‐Aged Talents Project of the affiliated hospital of Xuzhou Medical University grant 2019128009; National Keypoint Research and Invention Program grant 2020YFC1512704; Xuzhou Medical Leading Talent Training Project grant XWRCHT20210026."
