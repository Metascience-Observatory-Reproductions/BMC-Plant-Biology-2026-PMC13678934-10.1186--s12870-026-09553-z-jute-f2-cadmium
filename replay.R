# Regenerate 100 F2 Cd concentrations of Table S8 (PMC13678934) in base R.
# Run: Rscript replay.R   (exits non-zero on any mismatch)

d <- read.csv("table_s8_f2_cd.csv", check.names = FALSE, stringsAsFactors = FALSE)
pub <- d[["Cd concentration (mg/kg DW)"]][197:296]     # F2-197 .. F2-296, cells B199:B298
stopifnot(d$label[197] == "F2-197", d$label[296] == "F2-296")

set.seed(123)
x <- rnorm(400, mean = 339, sd = 100)
cd <- round(x[301:400], 5)

ok <- sum(cd == pub)
cat(sprintf("largest |published - generated|: %.2e\n", max(abs(pub - x[301:400]))))
cat(sprintf("%d of %d claimed values reproduced in R.\n", ok, length(pub)))
quit(status = if (ok == length(pub)) 0 else 1)
