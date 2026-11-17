"""Regenerate 240 plotted Edema-volume values of Figures 5-7 from R's set.seed(1); rnorm().

Paper: "Efficacy of two hemodialyses in patients with chronic renal failure complicated by massive
intracerebral hemorrhage", Annals of Clinical and Translational Neurology 10(7), 2023, 1186-1199.
https://doi.org/10.1002/acn3.51800

The values are the heights of the dots in Figures 5, 6 and 7 (cerebral edema volume of each patient on
postoperative days 7 and 14, CVVH and IHD group), read from the vector graphics of the article PDF
by extract_figure_points.py and written to the CSV next to this script. This script regenerates them
with NumPy only:

    set.seed(1)
    z <- rnorm(270)                                # standard normals, in stream order
    CVVH day 7   =  23.26 + 5.38 * z[121:150]      # rnorm(30, 23.26, 5.38) after 120 draws
    IHD  day 7   =  31.52 + 6.25 * z[151:180]
    CVVH day 14  =  19.26 + 4.32 * z[211:240]
    IHD  day 14  =  31.52 + 5.64 * z[241:270]

and compares every dot with the generated value. A dot position in a PDF has no printed digits: the
figure's y coordinates are stored to 0.001 pt, and the axis tick marks themselves are unevenly spaced
by up to 0.010 pt. The comparison therefore uses a tolerance of TOL = 0.0025 mL (about 0.017 pt in
Figures 6 and 7, which have the largest scale; under 1% of the 2.35 pt dot diameter) instead of a printed rounding
step. The mean and SD of each block are not fitted here: they are the 2-decimal values to which a
least-squares fit of the dots comes within 0.0006.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne
Twister, two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R` gives the same
numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Annals-of-Clinical-and-Translational-Neurology-2023-PMC10351664-10.1002--acn3.51800-edema-plots.csv"
TOL = 0.0025          # mL; see the docstring

# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


# ---------------------------------------------------------------- the recipe ---------------
# (group, time) -> (first draw of the block, mean, sd): 30 consecutive draws, value = mean + sd * z
RECIPE = {
    ("CVVH", "day7"): (120, 23.26, 5.38),
    ("IHD", "day7"): (150, 31.52, 6.25),
    ("CVVH", "day14"): (210, 19.26, 4.32),
    ("IHD", "day14"): (240, 31.52, 5.64),
}
FIGURES = {"Figure 5": ("CVVH", "IHD"), "Figure 6": ("CVVH",), "Figure 7": ("IHD",)}



def main():
    rs = r_set_seed(1)
    z = rnorm_std(rs, 270)                          # rnorm(270) after set.seed(1)

    # ---------------------------------------------------------------- compare -----------------
    rows = [r for r in csv.DictReader(open(DATA, encoding="utf-8")) if r["variable"] == "Edema volume"]
    out, per_fig, worst = [], {}, 0.0
    for fig, groups in FIGURES.items():
        for grp in groups:
            for day in ("day7", "day14"):
                first, mean, sd = RECIPE[(grp, day)]
                sel = [r for r in rows if r["figure"] == fig and r["group"] == grp and r["time"] == day]
                assert len(sel) == 30, (fig, grp, day, len(sel))
                for r in sel:
                    k = int(r["dot"]) - 1
                    pub, gen = float(r["value"]), float(mean + sd * z[first + k])
                    d = pub - gen
                    ok = abs(d) <= TOL
                    t = per_fig.setdefault(fig, [0, 0])
                    t[0] += ok
                    t[1] += 1
                    worst = max(worst, abs(d))
                    out.append({"figure": fig, "time": day, "group": grp, "dot": r["dot"], "y_pt": r["y_pt"],
                                "stream_position": first + k, "published": r["value"], "generated": repr(gen),
                                "diff": "0" if d == 0 else f"{d:.2e}"})

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    for fig, (a, n) in per_fig.items():
        print(f"{fig}: {a} of {n} Edema volume values within {TOL} mL of the generated draws")
    tot = sum(a for a, n in per_fig.values())
    n_all = sum(n for a, n in per_fig.values())
    print(f"largest |published - generated| = {worst:.4f} mL")
    print(f"\n{tot} of {n_all} Edema volume values (Figures 5-7, days 7 and 14) within {TOL} mL of set.seed(1) rnorm() draws")
    sys.exit(0 if tot == n_all else 1)


if __name__ == "__main__":
    main()
