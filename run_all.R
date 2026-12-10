## =============================================================================
## run_all.R -- run the whole project from a clean checkout
##
## Usage (from the repository root):   Rscript run_all.R
##
## Runs every script in R/ in order, each in a fresh R session, and saves its
## console output to output/logs/. Takes about four minutes on a laptop; most
## of it is the cluster bootstrap for the quantile regressions, and about a
## minute is the randomization inference and bootstrap intervals in
## 06_inference.R.
## =============================================================================

scripts <- c("01_get_data.R", "02_descriptives.R", "03_replication.R",
             "04_dynamics.R", "05_distribution.R", "06_inference.R", "07_figures.R")
dir.create(file.path("output", "logs"), recursive = TRUE, showWarnings = FALSE)

for (s in scripts) {
  cat(sprintf("[%s] running %s ...\n", format(Sys.time(), "%H:%M:%S"), s))
  log <- file.path("output", "logs", sub("\\.R$", ".log", s))
  status <- system2(file.path(R.home("bin"), "Rscript"), file.path("R", s),
                    stdout = log, stderr = log)
  if (status != 0) stop("Script ", s, " failed; see ", log)
}

## Record the software versions used
suppressPackageStartupMessages({ library(sandwich); library(lmtest); library(quantreg) })
writeLines(capture.output(sessionInfo()), file.path("output", "logs", "sessionInfo.txt"))
cat("Done. Tables are in output/tables, figures in output/figures, logs in output/logs.\n")
