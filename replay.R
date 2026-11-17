# Regenerate the plotted Edema-volume values of Figures 5-7 (days 7 and 14) with R's own generator.
# Same recipe as replay.py. Base R only; exits non-zero on any mismatch. Run: Rscript replay.R
csv <- "Annals-of-Clinical-and-Translational-Neurology-2023-PMC10351664-10.1002--acn3.51800-edema-plots.csv"
TOL <- 0.0025   # mL; a dot position in a PDF has no printed digits (see replay.py)

set.seed(1)
z <- rnorm(270)

recipe <- data.frame(group = c("CVVH", "IHD", "CVVH", "IHD"),
                     time  = c("day7", "day7", "day14", "day14"),
                     first = c(120, 150, 210, 240),            # draws consumed before the block
                     mean  = c(23.26, 31.52, 19.26, 31.52),
                     sd    = c(5.38, 6.25, 4.32, 5.64), stringsAsFactors = FALSE)
figures <- list("Figure 5" = c("CVVH", "IHD"), "Figure 6" = "CVVH", "Figure 7" = "IHD")

d <- read.csv(csv, stringsAsFactors = FALSE, check.names = FALSE)
d <- d[d$variable == "Edema volume", ]
ok <- 0; n <- 0; worst <- 0
for (fig in names(figures)) {
  fo <- 0; fn <- 0
  for (grp in figures[[fig]]) for (day in c("day7", "day14")) {
    r <- recipe[recipe$group == grp & recipe$time == day, ]
    s <- d[d$figure == fig & d$group == grp & d$time == day, ]
    stopifnot(nrow(s) == 30)
    gen <- r$mean + r$sd * z[r$first + s$dot]
    diff <- s$value - gen
    fo <- fo + sum(abs(diff) <= TOL); fn <- fn + nrow(s); worst <- max(worst, abs(diff))
  }
  cat(sprintf("%s: %d of %d Edema volume values within %g mL of the generated draws\n", fig, fo, fn, TOL))
  ok <- ok + fo; n <- n + fn
}
cat(sprintf("largest |published - generated| = %.4f mL\n", worst))
# the screen also listed set.seed(0) + one runif(): the same stream shifted by one word
set.seed(0); invisible(runif(1)); z0 <- rnorm(270)
cat(sprintf("set.seed(0); runif(1); rnorm(270) equals set.seed(1); rnorm(270) except at 1-based positions: %s\n",
            paste(which(abs(z0 - z) > 1e-12), collapse = ", ")))
cat(sprintf("\n%d of %d Edema volume values (Figures 5-7, days 7 and 14) within %g mL of set.seed(1) rnorm() draws\n", ok, n, TOL))
quit(status = if (ok == n && n > 0) 0 else 1)
