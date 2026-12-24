"""Regenerate 100 F2 Cd concentrations of PMC13678934 from R's set.seed(123); rnorm().

Paper: "Integrative BSA-seq and time-course RNA-seq prioritize candidate loci and genes
associated with whole-plant cadmium (Cd) accumulation and tolerance in dark jute (Corchorus
olitorius L.)", BMC Plant Biology 26:1795, 2026. https://doi.org/10.1186/s12870-026-09553-z

Supplementary file 12870_2026_9553_MOESM2_ESM.xlsx, sheet "Table S8_F2_Cd", column
"Cd concentration (mg/kg DW)", is transcribed in table_s8_f2_cd.csv (all 296 rows).
This script regenerates, with NumPy only:

    set.seed(123)
    x <- rnorm(400, mean = 339, sd = 100)
    cd <- round(x[301:400], 5)          # rows F2-197 to F2-296 (sheet cells B199:B298)

R's generator is implemented here from its documented algorithm (set.seed scrambling,
Mersenne Twister, two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R`
gives the same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "table_s8_f2_cd.csv"
COL = "Cd concentration (mg/kg DW)"
TOL = 0.5e-5          # half the printed rounding step (5 decimals)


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
rs = r_set_seed(123)
x = 339.0 + 100.0 * rnorm_std(rs, 400)        # rnorm(400, 339, 100)
FIRST_DRAW = 300                               # x[301:400] in R = draws 300-399 (0-based)
generated = x[FIRST_DRAW:FIRST_DRAW + 100]

# ---------------------------------------------------------------- compare -----------------
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
block = rows[196:296]                          # F2-197 .. F2-296, sheet rows 199-298
assert block[0]["label"] == "F2-197" and block[-1]["label"] == "F2-296"

out, ok = [], 0
for k, (r, g) in enumerate(zip(block, generated)):
    pub = float(r[COL])
    d = pub - float(g)
    hit = abs(d) <= TOL and round(float(g), 5) == pub
    ok += hit
    out.append({"sheet_row": r["sheet_row"], "cell": f"B{r['sheet_row']}", "label": r["label"],
                "draw": FIRST_DRAW + k,
                "published": r[COL], "generated": repr(float(g)),
                "diff": "0" if d == 0 else f"{d:.2e}"})

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)

n = len(out)
maxd = max(abs(float(o["published"]) - float(o["generated"])) for o in out)
print("Table S8, rows F2-197 to F2-296 (cells B199:B298)")
print("recipe: set.seed(123); x <- rnorm(400, 339, 100); round(x[301:400], 5)")
print(f"largest |published - generated|: {maxd:.2e} (printed step 1e-05)")
print(f"\n{ok} of {n} claimed values reproduced.")
sys.exit(0 if ok == n else 1)
