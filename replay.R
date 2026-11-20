# Regenerate the plotted dots of Fig. 2B-2E and Fig. 5B with base R: set.seed(123); runif().
# Same recipe as replay.py: value = lo + (hi - lo) * u[(start + 1):(start + n)] for each group in
# recipe.csv; compared with the dots read off the article PDF (figure_points.csv).
# A dot is reproduced when its y position lies within 0.01 pt of the generated one.
# Run:  Rscript replay.R      (exits non-zero on any mismatch; last line "N of N ...")

TOL_PT <- 0.01
set.seed(123)
u <- runif(60)

axes <- read.csv("figure_axes.csv", stringsAsFactors = FALSE)
pts  <- read.csv("figure_points.csv", stringsAsFactors = FALSE, colClasses = c(intensity = "character"))
rec  <- read.csv("recipe.csv", stringsAsFactors = FALSE,
                 colClasses = c(intensity = "character", not_reproduced_mice = "character"))
rec  <- rec[rec$status != "none", ]

claimed <- 0; ok <- 0; listed_total <- 0
for (i in seq_len(nrow(rec))) {
  r <- rec[i, ]
  d <- pts[pts$panel == r$panel & pts$intensity == r$intensity & pts$group == r$group, ]
  d <- d[order(d$mouse), ]
  gen <- r$lo + (r$hi - r$lo) * u[(r$start + 1):(r$start + r$n)]
  tol <- TOL_PT * abs(axes$value_per_pt[axes$panel == r$panel])
  listed <- as.integer(strsplit(trimws(r$not_reproduced_mice), " +")[[1]])
  keep <- !(d$mouse %in% listed)
  listed_total <- listed_total + sum(!keep)
  claimed <- claimed + sum(keep)
  ok <- ok + sum(abs(d$value - gen)[keep] <= tol)
}
cat(listed_total, "dots of partly matching groups are not claimed (see not_reproduced.csv)\n")
cat(ok, "of", claimed, "claimed dots reproduced in R within", TOL_PT, "pt\n")
if (ok != claimed) quit(status = 1)
