# Search R's default generator for rows F2-1 to F2-196 of Table S8 (the rows replay.py does not
# reproduce). For each seed, draws 1,200 rnorm() and, separately, 1,200 runif() values and, at
# every starting position 0-1004, computes the correlation between the 191 non-zero published
# values and the draws at the same positions (a + b * draw gives correlation +-1).
# Run from the repository root: Rscript screen/search_rows_1_196.R > screen/search_rows_1_196.txt
d <- read.csv("table_s8_f2_cd.csv", check.names = FALSE)
v <- d[["Cd concentration (mg/kg DW)"]][1:196]
idx <- which(v > 0); vv <- v[idx]; vc <- vv - mean(vv); vc <- vc / sqrt(sum(vc^2))
seeds <- c(0:5000, 12345, 123456, 1234567, 12345678, 123456789, 2024, 2025, 2026, 9999, 99999,
           31415, 8888, 6666, 7777, 54321, 1000000)
L <- 1200; n <- 196; offs <- 0:(L - n); M <- outer(offs, idx - 1, "+") + 1
res <- list()
for (fn in c("rnorm", "runif")) for (s in seeds) {
  set.seed(s); z <- if (fn == "rnorm") rnorm(L) else runif(L)
  W <- matrix(z[M], nrow = length(offs)); Wc <- W - rowMeans(W); Wc <- Wc / sqrt(rowSums(Wc^2))
  cc <- as.vector(Wc %*% vc); o <- which.max(abs(cc))
  res[[length(res) + 1]] <- data.frame(generator = fn, seed = s, start = offs[o], r = round(cc[o], 4))
}
r <- do.call(rbind, res); r <- r[order(-abs(r$r)), ]
cat(sprintf("%d seeds x 2 generators x %d starting positions searched\n", length(seeds), length(offs)))
cat("largest |correlation| found (1 would be an exact a + b * draw match):\n")
print(head(r, 10), row.names = FALSE)
