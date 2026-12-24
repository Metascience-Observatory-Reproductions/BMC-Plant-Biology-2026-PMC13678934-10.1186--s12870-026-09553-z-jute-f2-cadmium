"""Compare Fig. 3 (histogram of F2 Cd concentrations) with the values of Table S8.

Fig. 3 is a raster image (1489 x 966 px). The publisher's full-size image
(12870_2026_9553_Fig3_HTML.webp, from the PMC Open Access bucket, same pixels as the image in the
article PDF) is read from sources/. The script

1. reads the axis calibration from the figure's own tick marks (constants below);
2. measures the top of every bar (topmost blue fill pixel in the bar's middle columns);
3. recomputes the histogram from table_s8_f2_cd.csv: the 291 non-zero values (the legend says
   N = 291), 30 equal bins from the smallest to the largest value, density scale;
4. writes figure3_bar_heights.csv and figure_comparison.csv;
5. draws overlays/figure_3_replot.png: the recomputed histogram (red: cells replay.py reproduces;
   blue: the other cells) with the bar heights measured from the published figure as black
   markers. The article is CC BY-NC-ND 4.0, so the committed image holds no published pixels;
   the overlay on the published image goes to sources/overlays_local/ (not committed).

Run after replay.py (it reads compare.csv):  python make_overlays.py
"""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
IMG = HERE / "sources" / "12870_2026_9553_Fig3_HTML.webp"
COL = "Cd concentration (mg/kg DW)"

# Axis calibration, measured on the image (pixel row / column of the tick marks):
Y0_PX, Y0_VAL = 777.5, 0.0000      # y tick "0.0000" (x-axis baseline, rows 777-778)
Y1_PX, Y1_VAL = 65.0, 0.0035       # y tick "0.0035" (tick mark at row 65, column 220)
X_TICK_ROW = 780                   # row of the 30 x tick marks under the axis
X0_VAL, X1_VAL = 25.5, 853.9       # labels of the first and last x ticks (bin centres)
TOL_COUNTS = 0.25                  # a bar agrees when its height is within 0.25 of one count
CHECK_TICKS = False                # True draws calibration marks on the y ticks (local overlay)


def y_px(val):
    return Y0_PX + (val - Y0_VAL) * (Y1_PX - Y0_PX) / (Y1_VAL - Y0_VAL)


def y_val(px):
    return Y0_VAL + (px - Y0_PX) * (Y1_VAL - Y0_VAL) / (Y1_PX - Y0_PX)


def load_values():
    rows = list(csv.DictReader(open(HERE / "table_s8_f2_cd.csv", encoding="utf-8")))
    reproduced = {r["sheet_row"] for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8"))
                  if abs(float(r["published"]) - float(r["generated"])) <= 0.5e-5}
    v = np.array([float(r[COL]) for r in rows])
    red = np.array([r["sheet_row"] in reproduced for r in rows])
    return v, red


def measure_bars(img):
    a = np.asarray(img.convert("RGB")).astype(int)
    dark = a.sum(axis=2) < 450
    xs = np.nonzero(dark[X_TICK_ROW, 230:1480])[0] + 230
    runs = np.split(xs, np.nonzero(np.diff(xs) > 1)[0] + 1)
    ticks = np.array([r.mean() for r in runs])
    assert len(ticks) == 30, len(ticks)
    blue = (np.abs(a[:, :, 0] - 120) < 35) & (np.abs(a[:, :, 1] - 190) < 35) & (a[:, :, 2] > 200)
    tops = []
    for t in ticks:
        cols = [int(round(t)) + d for d in range(-9, 10)]
        col_tops = []
        for c in cols:
            ys = np.nonzero(blue[:int(Y0_PX) - 1, c])[0]
            if len(ys):
                col_tops.append(ys.min() - 1.5)     # bar outline sits ~1.5 px above the fill
        tops.append(np.median(col_tops) if len(col_tops) >= 10 else Y0_PX)
    return ticks, np.array(tops)


def main():
    v, red = load_values()
    keep = v > 0
    x, xr = v[keep], red[keep]
    edges = np.linspace(x.min(), x.max(), 31)
    width = edges[1] - edges[0]
    n = len(x)
    cnt_all, _ = np.histogram(x, edges)
    cnt_red, _ = np.histogram(x[xr], edges)
    dens = cnt_all / (n * width)
    centres = (edges[:-1] + edges[1:]) / 2

    img = Image.open(IMG)
    ticks, tops = measure_bars(img)
    meas = y_val(tops)
    meas_counts = meas * n * width
    x_px_per = (ticks[-1] - ticks[0]) / (X1_VAL - X0_VAL)

    agree = np.abs(meas_counts - cnt_all) <= TOL_COUNTS
    with open(HERE / "figure3_bar_heights.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["bin", "bin_centre_file", "tick_label_x_px", "bar_top_px", "height_published",
                    "height_published_in_counts", "count_file", "count_file_reproduced_cells",
                    "density_file", "agrees"])
        for i in range(30):
            w.writerow([i + 1, f"{centres[i]:.2f}", f"{ticks[i]:.1f}", f"{tops[i]:.1f}", f"{meas[i]:.6f}",
                        f"{meas_counts[i]:.2f}", cnt_all[i], cnt_red[i], f"{dens[i]:.6f}", int(agree[i])])
    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["panel", "plotted_bars", "file_values", "file_values_reproduced", "bars_agreeing",
                    "largest_difference_counts", "tolerance"])
        w.writerow(["Fig. 3", 30, n, int(xr.sum()), int(agree.sum()),
                    f"{np.max(np.abs(meas_counts - cnt_all)):.2f}", f"{TOL_COUNTS} count"])

    title = (f"Fig. 3: {int(agree.sum())} of 30 bar heights equal the histogram of the {n} "
             f"non-zero Table S8 values")

    # committed replot: no published pixels
    fig, ax = plt.subplots(figsize=(10, 6.2), dpi=110)
    other = (cnt_all - cnt_red) / (n * width)
    ax.bar(centres, cnt_red / (n * width), width=width * 0.9, color="#d62728", edgecolor="k", lw=0.5,
           label=f"Table S8 cells reproduced by set.seed(123); rnorm() ({int(xr.sum())})")
    ax.bar(centres, other, bottom=cnt_red / (n * width), width=width * 0.9, color="#6baed6",
           edgecolor="k", lw=0.5, label=f"other non-zero Table S8 cells ({n - int(xr.sum())})")
    ax.plot(centres, meas, ls="none", marker="_", ms=22, mew=2.5, color="k",
            label="bar heights measured on the published Fig. 3")
    ax.set_xticks(centres)
    ax.set_xticklabels([f"{c:.1f}" for c in centres], rotation=50, fontsize=8)
    ax.set_ylim(0, 0.0038)
    ax.set_xlabel("Cd Concentration (mg/kg DW)")
    ax.set_ylabel("Frequency")
    ax.set_title(title + "\nreplotted from Table S8 (12870_2026_9553_MOESM2_ESM.xlsx)", fontsize=10)
    ax.legend(fontsize=8, loc="upper right")
    (HERE / "overlays").mkdir(exist_ok=True)
    fig.tight_layout()
    fig.savefig(HERE / "overlays" / "figure_3_replot.png")
    plt.close(fig)

    # local overlay on the published image (not committed: CC BY-NC-ND)
    local = HERE / "sources" / "overlays_local"
    local.mkdir(parents=True, exist_ok=True)
    arr = np.asarray(img.convert("RGB"))
    fig, axs = plt.subplots(1, 2, figsize=(18, 6.5), dpi=110)
    for a_ in axs:
        a_.imshow(arr)
        a_.axis("off")
    axs[0].set_title("Fig. 3 as published")
    ax = axs[1]
    for i in range(30):
        xp = ticks[0] + (centres[i] - X0_VAL) * x_px_per
        half = width * x_px_per * 0.45
        yr = y_px(cnt_red[i] / (n * width))
        ya = y_px(dens[i])
        ax.plot([xp - half, xp + half], [ya, ya], color="#1f4fd6", lw=2)
        if cnt_red[i]:
            ax.plot([xp - half, xp + half], [yr, yr], color="#d62728", lw=2)
    if CHECK_TICKS:                                   # calibration check: a mark on every y tick
        for val in np.arange(0, 0.00351, 0.0005):
            ax.plot([200, 225], [y_px(val)] * 2, color="lime", lw=1)
    ax.plot([], [], color="#1f4fd6", lw=2, label="bar height recomputed from all 291 values")
    ax.plot([], [], color="#d62728", lw=2, label="part of the bar from reproduced cells")
    ax.legend(loc="center right", fontsize=8)
    ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(local / "figure_3_overlay.png")
    plt.close(fig)

    print(title)
    print(f"bins: 30 from {x.min():.2f} to {x.max():.2f} mg/kg DW, width {width:.3f}; "
          f"first and last centres {centres[0]:.1f} and {centres[-1]:.1f}")
    print(f"largest |published - recomputed| bar height: {np.max(np.abs(meas_counts - cnt_all)):.2f} counts")


if __name__ == "__main__":
    main()
