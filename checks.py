"""Consistency checks on Table S8 that need no random-number generator.

Run:  python checks.py   (needs numpy and scipy; reads table_s8_f2_cd.csv, compare.csv,
figure_comparison.csv and the saved screen output under screen/)
"""

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
COL = "Cd concentration (mg/kg DW)"

rows = list(csv.DictReader(open(HERE / "table_s8_f2_cd.csv", encoding="utf-8")))
txt = [r[COL] for r in rows]
v = np.array([float(t) for t in txt])
gen_rows = {r["sheet_row"] for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8"))
            if abs(float(r["published"]) - float(r["generated"])) <= 0.5e-5}
is_gen = np.array([r["sheet_row"] in gen_rows for r in rows])


def decimals(t):
    return len(t.split(".")[1]) if "." in t else 0


def summary(x):
    w, p = stats.shapiro(x)
    sd = x.std(ddof=1)
    return (f"n = {len(x)}, mean {x.mean():.2f}, SD {sd:.2f}, CV {100 * sd / x.mean():.1f}%, "
            f"min {x.min():.2f}, max {x.max():.2f}, Shapiro-Wilk W = {w:.4f}, p = {p:.6f}")


k = 0


def obs(s):
    global k
    k += 1
    print(f"\n{k}. {s}")


obs("Table S8 layout.")
first = [i for i in range(len(rows)) if not is_gen[i]]
print(f"   {len(rows)} rows, labels {rows[0]['label']} to {rows[-1]['label']}; "
      f"{int(is_gen.sum())} rows reproduced by replay.py ({rows[int(np.argmax(is_gen))]['label']} to "
      f"{rows[len(rows) - 1 - int(np.argmax(is_gen[::-1]))]['label']}).")
zeros = [rows[i]["label"] for i in range(len(rows)) if v[i] == 0]
print(f"   {len(zeros)} cells hold 0: {', '.join(zeros)} (all in rows F2-1 to F2-196).")
for name, sel in (("rows F2-1 to F2-196", ~is_gen), ("rows F2-197 to F2-296", is_gen)):
    d = [decimals(txt[i]) for i in range(len(rows)) if sel[i] and v[i] != 0]
    u, c = np.unique(d, return_counts=True)
    print(f"   {name}: decimals printed in the non-zero cells: "
          + ", ".join(f"{a} decimals x {b}" for a, b in zip(u, c)))
    sig = [len(txt[i].replace(".", "").lstrip("0")) for i in range(len(rows)) if sel[i] and v[i] != 0]
    u, c = np.unique(sig, return_counts=True)
    print(f"   {name}: significant digits printed: "
          + ", ".join(f"{a} x {b}" for a, b in zip(u, c)))

obs("The paper's summary statistics are those of the 291 non-zero values, generated rows included.")
print('   Paper (Results; Fig. 3 legend): "µ = 338 mg/kg DW", "σ = 149 mg/kg DW", "coefficient of '
      'variation ≈ 44%", "W = 0.9812, p = 0.007095", "N = 291".')
nz = v > 0
print(f"   291 non-zero values:          {summary(v[nz])}")
print(f"   all 296 values:               {summary(v)}")
print(f"   non-zero, without the 100 reproduced rows: {summary(v[nz & ~is_gen])}")
print(f"   the 100 reproduced rows alone: {summary(v[is_gen])}")
p291 = stats.shapiro(v[nz])[1]
print("   Mean, SD, CV and W of the 291 non-zero values agree with the paper. The recomputed p-value is "
      f"{p291:.7f}; the paper prints 0.007095, about ten times larger.")

obs("The range quoted in the text is the first and last bin centre of the Fig. 3 histogram.")
x = v[nz]
edges = np.linspace(x.min(), x.max(), 31)
c = (edges[:-1] + edges[1:]) / 2
print('   Paper (Results): "approximately 25.5-853.9 mg/kg DW".')
print(f"   30 equal bins over the 291 non-zero values: min {x.min():.2f}, max {x.max():.2f}, "
      f"bin width {edges[1] - edges[0]:.3f}, first centre {c[0]:.2f}, last centre {c[-1]:.2f}.")

obs("Fig. 3 plots the histogram of the 291 non-zero Table S8 values (make_overlays.py).")
fc = list(csv.DictReader(open(HERE / "figure_comparison.csv", encoding="utf-8")))[0]
print(f"   {fc['bars_agreeing']} of {fc['plotted_bars']} bar heights measured on the published figure"
      f" equal the recomputed density (tolerance {fc['tolerance']}; largest difference "
      f"{fc['largest_difference_counts']} counts). {fc['file_values_reproduced']} of the "
      f"{fc['file_values']} plotted values are rows replay.py reproduces.")
bh = list(csv.DictReader(open(HERE / "figure3_bar_heights.csv", encoding="utf-8")))
print(f"   Reproduced rows fall in {sum(int(b['count_file_reproduced_cells']) > 0 for b in bh)} of the 30 bars.")

obs("The reproduced rows differ in spread from the other rows.")
other = v[~is_gen & nz]
g = v[is_gen]
print(f"   rows F2-1 to F2-196 (non-zero): mean {other.mean():.2f}, SD {other.std(ddof=1):.2f}, "
      f"range {other.min():.2f}-{other.max():.2f}")
print(f"   rows F2-197 to F2-296:          mean {g.mean():.2f}, SD {g.std(ddof=1):.2f}, "
      f"range {g.min():.2f}-{g.max():.2f}")
lev = stats.levene(other, g)
print(f"   Levene test for equal variances: W = {lev.statistic:.2f}, p = {lev.pvalue:.2g}")
print("   The recipe's own constants are mean 339 and SD 100.")

obs("Reproduced rows among the extreme-phenotype bulks (50 highest and 50 lowest non-zero values).")
order = np.argsort(x)
gx = is_gen[nz]
print(f"   50 lowest: {int(gx[order[:50]].sum())} reproduced rows; 50 highest: "
      f"{int(gx[order[-50:]].sum())} reproduced rows. The paper does not list which plants formed the bulks,"
      " so this ranking is an assumption.")

obs("Rows F2-1 to F2-196 are not reproduced by any generator searched.")
sj = json.load(open(HERE / "screen" / "table_s8_rows_F2-1_to_F2-196.screen.json", encoding="utf-8"))
idx = sj["provenance"]["index"]
print(f"   rngdetect {sj['provenance']['rngdetect_version']} screen of the 196 values: "
      f"{len(sj['hits'])} hits; {idx['n_streams']} streams, {idx['n_seeds']} seeds, "
      f"{len(idx['stream_specs'])} generator variants (screen/table_s8_rows_F2-1_to_F2-196.screen.json).")
s = (HERE / "screen" / "search_rows_1_196.txt")
if s.exists():
    lines = s.read_text(encoding="utf-8").splitlines()
    print("   R search (screen/search_rows_1_196.R): " + lines[0])
    print("   " + "\n   ".join(lines[1:5]))
