# Reproducing data in "Integrative BSA-seq and time-course RNA-seq prioritize candidate loci and genes associated with whole-plant cadmium (Cd) accumulation and tolerance in dark jute (Corchorus olitorius L.)" with a random number generator

**Summary**

- 100 of the 296 per-plant Cd concentrations in supplementary Table S8 (rows F2-197 to F2-296, cells B199:B298) equal R's `set.seed(123); rnorm(400, mean = 339, sd = 100)`, draws 301-400, rounded to 5 decimals. All 100 reproduce.
- The paper presents Table S8 as ICP-OES measurements of F₂ plants: "valid ICP-OES measurements were obtained for 296 individuals (Table S8)". It does not say that any values were simulated.
- The paper's distribution statistics (µ = 338, σ = 149, CV ≈ 44%, Shapiro-Wilk W = 0.9812, N = 291) and all 30 bars of the Fig. 3 histogram are those of the 291 non-zero values in Table S8, the 100 reproduced rows included.
- The other 196 rows were not reproduced by any generator searched. Their SD (168 mg/kg DW, non-zero values) differs from that of the reproduced rows (104 mg/kg DW).

## Paper

Xu Jian-tang, Zhu Shixin, Victoria Oluwapelumi Akintayo, Zhao Yaqi, Li Lijun, Li Han, Zhang Wei-qun, Tao Aifen, Fang Pingping, Qi Jianmin, Zhang Shu-biao. "Integrative BSA-seq and time-course RNA-seq prioritize candidate loci and genes associated with whole-plant cadmium (Cd) accumulation and tolerance in dark jute (Corchorus olitorius L.)". *BMC Plant Biology* 26, 1795 (2026). [doi:10.1186/s12870-026-09553-z](https://doi.org/10.1186/s12870-026-09553-z) · [Europe PMC PMC13678934](https://europepmc.org/article/PMC/PMC13678934)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article ([doi:10.1186/s12870-026-09553-z](https://doi.org/10.1186/s12870-026-09553-z)) and download Supplementary Material 2, `12870_2026_9553_MOESM2_ESM.xlsx` (also in the [PMC Open Access copy](https://pmc.ncbi.nlm.nih.gov/articles/PMC13678934/)). Open sheet `Table S8_F2_Cd`, column `Cd concentration (mg/kg DW)`. The reproduced cells are B199:B298 (labels `F2-197` to `F2-296`). `table_s8_f2_cd.csv` in this repository is a transcription of the whole column (cells A3:B298), with each cell's sheet row, so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/BMC-Plant-Biology-2026-PMC13678934-10.1186--s12870-026-09553-z-jute-f2-cadmium.git
   cd BMC-Plant-Biology-2026-PMC13678934-10.1186--s12870-026-09553-z-jute-f2-cadmium
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   `replay.py` reimplements R's default generator (Mersenne Twister, `set.seed` scrambling, inversion normals) in NumPy. To run `replay.R`, install R; it uses base R only.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Table S8, rows F2-197 to F2-296 (cells B199:B298)
   recipe: set.seed(123); x <- rnorm(400, 339, 100); round(x[301:400], 5)
   largest |published - generated|: 4.79e-06 (printed step 1e-05)

   100 of 100 claimed values reproduced.
   ```
   Success is the last line `100 of 100 claimed values reproduced.` and exit status 0. The script writes `compare.csv` with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into an R session:
   ```r
   set.seed(123)
   x <- rnorm(400, mean = 339, sd = 100)
   cat(sprintf("%.5f", x[301:305]), "\n")
   cat(sprintf("%.5f", x[398:400]), "\n")
   ```
   Output:
   ```
   267.47578 263.73110 245.14613 233.74867 295.28405
   423.57315 212.93171 303.54576
   ```
   These equal cells B199 (267.47578), B200 (263.7311), B201 (245.14613), B202 (233.74867), B203 (295.28405), B296 (423.57315), B297 (212.93171) and B298 (303.54576) of sheet `Table S8_F2_Cd`.
6. **The other language.** `Rscript replay.R` ends with `100 of 100 claimed values reproduced in R.`

## Dataset

Table S8 is titled "Table S8 Whole-plant Cd concentration of F₂ individuals under 70 μmol/L Cd stress". It has two columns, `label` (`F2-1` to `F2-296`) and `Cd concentration (mg/kg DW)`, and 296 rows.

What the paper says about these values:

- Methods (Plant material, Cd growing conditions, and experimental design): "A total of 300 F₂ seedlings were screened under 70 µmol/L Cd²⁺ using the same hydroponic system. After 7 days of Cd exposure, surviving plants with sufficient biomass were harvested for phenotypic evaluation, and whole-plant Cd concentration was determined by ICP-OES" and "A total of 296 F₂ individuals yielded valid Cd concentration data and were used for downstream analyses."
- Results (Segregation in the F2 population under Cd stress): "At 70 µmol/L Cd, a total of 300 F₂ seedlings were screened for whole-plant Cd accumulation, and valid ICP-OES measurements were obtained for 296 individuals (Table S8)."
- Methods (DNA isolation and sequencing): "From the F 2 population, 50 plants with high whole-plant Cd concentration were combined to construct the high-Cd bulk, and 50 plants with low whole-plant Cd concentration were combined to construct the low-Cd bulk."
- Data availability: "All other data supporting the conclusions of this article are included within the article and its supplementary files."

A search of the article for simulated, random, synthetic, seed, hypothetical, illustrative and example values found only "Treatments were arranged in a completely randomized design with three biological replicates" (parental experiment). The paper does not say that any Table S8 value was generated.

## Finding

```r
# Table S8, column "Cd concentration (mg/kg DW)", rows F2-197 to F2-296
set.seed(123)

# 400 normal draws with mean 339 and SD 100
x <- rnorm(400, mean = 339, sd = 100)

# draws 301-400, rounded to 5 decimals, are the 100 cells B199:B298
cd <- round(x[301:400], 5)
labels <- paste0("F2-", 197:296)
write.csv(data.frame(label = labels, cd = cd), "generated_rows_F2-197_to_F2-296.csv", row.names = FALSE)
```

- **Distribution:** normal, mean 339, SD 100 mg/kg DW. The 100 values range from 92.41 to 596.15.
- **Stream positions:** draws 301-400 of the stream (0-based 300-399), in row order. Draws 1-300 have no counterpart in Table S8 that we found. The same values come from any program that discards 300 standard normal draws after `set.seed(123)` and then calls `rnorm(100, 339, 100)`.
- **Precision:** the reproduced cells hold 5 decimals (89 cells; the other 11 print 4 decimals because the fifth is 0), at most 8 significant digits. 166 of the 191 other non-zero cells print 10 significant digits.
- **No derived columns:** Table S8 has no other numeric column. The values feed the summary statistics, the histogram in Fig. 3 and, by the Methods, the choice of the two 50-plant bulks for BSA-seq.
- The paper does not say that the values were simulated.

Run and check it as in "How to reproduce".

## Published vs generated values

Built from `compare.csv` (first and last five rows; rows F2-202 to F2-291 are in `compare.csv`).

| Cell | label | draw (0-based) | Cd concentration (mg/kg DW), published | generated, 5 decimals |
|---|---|---|---|---|
| B199 | F2-197 | 300 | 267.47578 | 267.47578 |
| B200 | F2-198 | 301 | 263.7311 | 263.73110 |
| B201 | F2-199 | 302 | 245.14613 | 245.14613 |
| B202 | F2-200 | 303 | 233.74867 | 233.74867 |
| B203 | F2-201 | 304 | 295.28405 | 295.28405 |
| B294 | F2-292 | 395 | 489.39006 | 489.39006 |
| B295 | F2-293 | 396 | 261.58551 | 261.58551 |
| B296 | F2-294 | 397 | 423.57315 | 423.57315 |
| B297 | F2-295 | 398 | 212.93171 | 212.93171 |
| B298 | F2-296 | 399 | 303.54576 | 303.54576 |

## Figure 3 compared with Table S8

Fig. 3 ("Frequency distribution of whole-plant Cd concentration in the F₂ population under 70 µmol/L Cd stress") is a density histogram with 30 bars and the legend "µ = 338, σ = 149, N = 291". `make_overlays.py` measures each bar's top on the publisher's full-size image, calibrated on the figure's own y ticks (0.0000 and 0.0035) and x ticks (25.5 and 853.9), and compares it with the histogram of the 291 non-zero Table S8 values (30 equal bins from the smallest to the largest value).

| panel | plotted bars | file values | of which reproduced | bars agreeing | largest difference | tolerance |
|---|---|---|---|---|---|---|
| Fig. 3 | 30 | 291 | 100 | 30 | 0.10 counts | 0.25 count |

- Fig. 3 plots the 291 non-zero values of Table S8: every bar height equals the recomputed density, and the 30 x tick labels (25.5 to 853.9) equal the recomputed bin centres. The 100 reproduced rows fall in 19 of the 30 bars. The 5 zero cells are not plotted (N = 291).

## Figure overlays

The article is licensed CC BY-NC-ND 4.0, which does not allow sharing adapted material, so the committed image is a replot with no published pixels: the histogram recomputed from Table S8 (red: rows `replay.py` reproduces; blue: the other non-zero rows), with the bar heights measured on the published Fig. 3 as black bars. An overlay on the published image is made locally under `sources/` and not committed.

![Fig. 3: replotted from Table S8, with the bar heights measured on the published figure](overlays/figure_3_replot.png)

Fig. 3 of Jian-tang et al. 2026 (CC BY-NC-ND 4.0), replotted from Table S8 with the bar heights measured on the published figure; no published pixels are reproduced.

## Supporting observations

From `python checks.py`:

1. **Layout.** Table S8 has 296 rows. The 100 reproduced rows are the last 100 (F2-197 to F2-296). Five cells hold 0 (F2-36, F2-65, F2-129, F2-130, F2-150), all in the first 196 rows. 166 of the 191 non-zero cells in the first 196 rows print 10 significant digits; the reproduced cells print 7 or 8.
2. **The paper's statistics include the reproduced rows.** The 291 non-zero values give mean 337.56, SD 149.05, CV 44.2% and Shapiro-Wilk W = 0.9812. The paper reports "µ = 338 mg/kg DW", "σ = 149 mg/kg DW", "coefficient of variation ≈ 44%" and "W = 0.9812" (Results). Without the 100 reproduced rows, the 191 non-zero values give SD 168.18, CV 49.7% and W = 0.9783. The recomputed p-value is 0.0007093; the paper prints "p = 0.007095", about ten times larger.
3. **The quoted range is a pair of bin centres.** The text gives a range of "approximately 25.5-853.9 mg/kg DW". The non-zero values run from 11.23 to 868.21. Divided into 30 equal bins (width 28.566), the first and last bin centres are 25.51 and 853.92: the first and last x tick labels of Fig. 3.
4. **Fig. 3.** 30 of 30 bar heights equal the histogram of the 291 non-zero values (largest difference 0.10 counts). The reproduced rows fall in 19 of the 30 bars.
5. **Spread.** The 191 non-zero values in rows F2-1 to F2-196 have mean 338.70, SD 168.18 and range 11.23-868.21. The 100 reproduced rows have mean 335.38, SD 103.88 and range 92.41-596.15. Levene test for equal variances: W = 20.77, p = 7.6e-06.
6. **Bulks.** Ranked by value, 10 of the 50 lowest and 11 of the 50 highest non-zero values are reproduced rows. The paper does not list the plants in each bulk, so this assumes the bulks are the 50 lowest and 50 highest.
7. **Rows F2-1 to F2-196.** An `rngdetect` 0.6.1 screen of these 196 values (34,246 streams, 1,105 seeds, 31 generator variants) found nothing (`screen/table_s8_rows_F2-1_to_F2-196.screen.json`). A direct search of R's `rnorm()` and `runif()` for 5,017 seeds at 1,005 starting positions found no correlation above 0.40 in absolute value with the 191 non-zero values (`screen/search_rows_1_196.R`, output in `screen/search_rows_1_196.txt`).

## Earlier version

A preprint of the paper was posted on Research Square on 5 June 2026 ([doi:10.21203/rs.3.rs-9612727/v1](https://doi.org/10.21203/rs.3.rs-9612727/v1)). Its Results section has the same sentences, citing the F₂ table as Table S7: "valid ICP-OES measurements were obtained for 296 individuals (Table S7)" with "µ = 338 mg/kg DW", "σ = 149 mg/kg DW" and "W = 0.9812, p = 0.007095". Its Figure 3 shows the same histogram, with the same legend (N = 291) and tick labels. The preprint's only supplementary file on Research Square is a Word document with Figs. S1-S4; it has no F₂ table, so the preprint's Table S7 values could not be compared.

## Peer review

BMC Plant Biology publishes no peer-review reports for this article (none found on the article's peer-review page).

## Not explained

- **Rows F2-1 to F2-196** (cells B3:B198) are not reproduced by any generator we searched (observation 7). Most of their values print 10 significant digits, against at most 8 in the reproduced rows. They may be measurements, values from another generator or seed, or values transformed after drawing; we cannot tell which.
- **Draws 1-300** of the `set.seed(123)` stream have no counterpart we found in Table S8 or elsewhere in the supplementary workbook.
- **The five zero cells** (F2-36, F2-65, F2-129, F2-130, F2-150). The text says 300 seedlings were screened and 296 gave valid measurements; the table lists 296 rows, 5 of them 0, and the statistics use 291.
- **The Shapiro-Wilk p-value** printed in the paper (0.007095) is about ten times the value recomputed from the 291 values (0.0007093), although W agrees to four decimals.

## Open checks

- Whether the authors' raw ICP-OES output for the 296 plants exists, and which plants formed the high- and low-Cd bulks.
- Whether the parental values in Fig. 2 (P1 328.05 and P2 584.20 mg/kg DW, Results) come from data that is shared; they are not in the supplementary workbook.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-24).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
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
| F1B1 | 12870_2026_9553_MOESM2_ESM.xlsx [Table S8_F2_Cd] B199:B298 | — (R's generator) | R: `set.seed(123)`, then `rnorm(400, 339, 100)` | 300–399 | 100 of 100 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `table_s8_f2_cd.csv` | Table S8 transcribed: sheet row, label, Cd concentration (all 296 rows) |
| `replay.py` | regenerates the 100 reproduced cells with NumPy only (R's generator reimplemented); writes `compare.csv` |
| `replay.R` | the same in base R |
| `compare.csv` | published, generated and difference for each reproduced cell |
| `checks.py` | summary statistics, Fig. 3 comparison, spread, bulks, search results |
| `make_overlays.py` | measures the Fig. 3 bars on the published image and writes the replot and comparison tables |
| `figure3_bar_heights.csv`, `figure_comparison.csv` | measured and recomputed bar heights for Fig. 3 |
| `overlays/figure_3_replot.png` | Fig. 3 replotted from Table S8, with the measured bar heights |
| `screen/` | the 196 unreproduced values, their `rngdetect` screen output, and the R seed search with its output |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
python make_overlays.py   # needs sources/12870_2026_9553_Fig3_HTML.webp from the PMC Open Access bucket
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This study was supported by China Agriculture Research System (CARS-15), the Fujian Natural Science Foundation (2022J01584), the Weng Hongwu Original Scientific Research Foundation, Peking University, and the Chinese Government Scholarship."
