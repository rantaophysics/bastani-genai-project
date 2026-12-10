## =============================================================================
## 07_figures.R -- draw the two figures of the report
##
## The figures use only results saved by the earlier scripts, so this script
## runs in a second and can be re-run alone to change the look of a figure.
##
## Style: boxed axes without grid lines, outward ticks, sans-serif type, a bold
## panel letter at the top left of each panel, filled markers with a black
## edge, and translucent bands for uncertainty. GPT Base is orange with
## diamonds, GPT Tutor blue with circles, control grey with triangles (FIG_COL
## and FIG_PCH in R/00_setup.R).
##
## Input : output/logs/inference.rds, dynamics.rds, distribution.rds
##         (written by 06_inference.R, 04_dynamics.R, 05_distribution.R)
## Output: output/figures/fig_leverage.pdf   (report Figure 1)
##         output/figures/fig_effects.pdf    (report Figure 2)
## =============================================================================

source(file.path("R", "00_setup.R"))
inf  <- readRDS(file.path(LOG_DIR, "inference.rds"))
dyn  <- readRDS(file.path(LOG_DIR, "dynamics.rds"))
dist <- readRDS(file.path(LOG_DIR, "distribution.rds"))

ARMS    <- c("GPTBase", "GPTTutor")
ARM_KEY <- c(GPTBase = "base", GPTTutor = "tutor")
ARM_LAB <- c(GPTBase = "GPT Base", GPTTutor = "GPT Tutor")

## ---- Style helpers -----------------------------------------------------------------

#' Set the graphical parameters shared by every panel.
set_style <- function() {
  par(family = "sans", cex = 0.72, mgp = c(1.9, 0.45, 0), tcl = -0.28, las = 1,
      cex.axis = 0.95, cex.lab = 1, lwd = 0.9, xpd = FALSE)
}

#' Open an empty boxed panel with a bold panel letter and a centred title.
#' @param shade_below shade the region below zero (effects worse than control).
panel <- function(letter, title, xlim, ylim, xlab, ylab = NULL, shade_below = FALSE,
                  xaxt = "s", ylab_line = 2.6) {
  plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = "", xaxt = xaxt, bty = "o",
       xaxs = "i", yaxs = "i")
  if (!is.null(ylab)) mtext(ylab, side = 2, line = ylab_line, las = 0, cex = par("cex"))
  if (shade_below)
    rect(xlim[1], ylim[1], xlim[2], 0, col = FIG_COL["shade"], border = NA)
  abline(h = 0, lty = 2, lwd = 0.9)
  box(lwd = 0.9)
  mtext(title, side = 3, line = 0.35, cex = 0.72)
  text(grconvertX(0.005, "nfc"), grconvertY(0.995, "nfc"), letter, font = 2, cex = 1.45,
       adj = c(0, 1), xpd = NA)
}

#' A series with a translucent uncertainty band, a line and edged markers.
band_series <- function(x, est, lo, hi, key, cex = 1.5) {
  polygon(c(x, rev(x)), c(lo, rev(hi)), col = adjustcolor(FIG_COL[key], 0.18), border = NA)
  lines(x, est, col = FIG_COL[key], lwd = 1.6)
  points(x, est, pch = FIG_PCH[key], bg = FIG_COL[key], col = "black", cex = cex, lwd = 0.8)
}

#' Frameless legend with italic text in the colour of each series.
arm_legend <- function(pos, keys = c("base", "tutor"), labels = c("GPT Base", "GPT Tutor"), ...) {
  legend(pos, legend = labels, pch = FIG_PCH[keys], pt.bg = FIG_COL[keys], col = "black",
         pt.cex = 1.3, pt.lwd = 0.8, text.col = FIG_COL[keys], text.font = 3, bty = "n",
         cex = 0.95, ...)
}

## ---- Figure 1: leave-one-classroom-out estimates against partial leverage -------------
## One point per classroom: horizontal position = the classroom's share of the
## variation that identifies the coefficient (square-root scale, which separates
## the many low-leverage classrooms), vertical position = the exam estimate when
## that classroom is dropped. Open symbols mark classrooms whose teacher has no
## other classroom in the main sample.
cm      <- inf$design$main$classes
lev     <- inf$leverage$main
loo     <- inf$loo$Part3Tot
full    <- inf$inf_tab[c("Part3Tot GPTBase", "Part3Tot GPTTutor"), "est"]
key_of  <- c("Control" = "control", "GPT Base" = "base", "GPT Tutor" = "tutor")
xticks  <- c(0, 0.25, 1, 2, 4, 6, 8, 10)                       # leverage share in %
stopifnot(100 * max(sapply(lev, function(l) max(l$share))) < 11)
lab_pos <- list(GPTBase  = c("10H" = 1, "9N" = 3, "11Y" = 3),  # side of the point for each label
                GPTTutor = c("9R" = 1, "10N" = 3, "10S" = 3))

pdf(file.path(FIG_DIR, "fig_leverage.pdf"), width = 7.2, height = 2.75)
layout(matrix(1:2, 1)); set_style()
par(mar = c(3.1, 4.1, 1.8, 0.8))
for (i in 1:2) {
  a   <- ARMS[i]
  sh  <- 100 * lev[[a]]$share[cm$Class]
  est <- loo[cm$Class, a]
  k   <- key_of[as.character(cm$arm)]
  panel(LETTERS[i], paste(ARM_LAB[a], "exam effect"), xlim = c(-0.12, sqrt(11.5)),
        ylim = c(-0.085, 0.02), xlab = "Leverage of the dropped classroom (%)",
        ylab = "Estimate without the classroom", xaxt = "n")
  axis(1, at = sqrt(xticks), labels = xticks)
  abline(h = full[i], lwd = 1.3, col = FIG_COL[ARM_KEY[a]])
  open <- cm$single
  points(sqrt(sh[!open]), est[!open], pch = FIG_PCH[k[!open]], bg = FIG_COL[k[!open]],
         col = "black", cex = 1.35, lwd = 0.7)
  points(sqrt(sh[open]), est[open], pch = FIG_PCH[k[open]], bg = "white",
         col = FIG_COL[k[open]], cex = 1.45, lwd = 1.5)
  lab <- names(sort(lev[[a]]$share, decreasing = TRUE)[1:3])      # three highest-leverage classrooms
  stopifnot(setequal(lab, names(lab_pos[[a]])))
  m <- match(lab, cm$Class)
  text(sqrt(sh[m]), est[m], lab, pos = lab_pos[[a]][lab], offset = 0.45, cex = 0.85)
  if (i == 2) {
    arm_legend("bottomleft", keys = c("control", "base", "tutor"),
               labels = c("Control", "GPT Base", "GPT Tutor"), inset = c(0.02, 0.21))
    legend("bottomleft", legend = c("open: teacher's only classroom", "line: full-sample estimate"),
           pch = c(21, NA), lty = c(NA, 1), lwd = c(NA, 1.3), pt.bg = "white", col = "grey35",
           pt.cex = 1.3, pt.lwd = 1.5, text.font = 3, bty = "n", cex = 0.95, inset = c(0.02, 0.02))
  }
}
invisible(dev.off())

## ---- Figure 2: effects by session, score quantile and prior GPA -----------------------
## A, B: session-specific effects with conventional 95% intervals (CR1, t(G-1)).
## C: quantile-regression effects on the exam score with cluster-bootstrap
##    95% percentile intervals.
## D: exam effects by tercile of prior GPA with conventional 95% intervals.
ylim_exam <- c(-0.22, 0.12)
pdf(file.path(FIG_DIR, "fig_effects.pdf"), width = 7.2, height = 2.45)
layout(matrix(1:4, 1), widths = c(1.14, 1, 1, 1)); set_style()
par(cex = 0.66)
mar_first <- c(3.0, 3.7, 1.8, 0.4); mar_rest <- c(3.0, 2.6, 1.8, 0.4)

## A, B: by session
for (i in 1:2) {
  par(mar = if (i == 1) mar_first else mar_rest)
  r <- list(dyn$res$practice, dyn$res$exam)[[i]]
  panel(LETTERS[i], c("Practice score", "Exam score")[i],
        xlim = c(0.7, 4.3), ylim = list(c(-0.08, 0.62), ylim_exam)[[i]], xlab = "Session",
        ylab = if (i == 1) "Effect relative to control", shade_below = (i == 2), xaxt = "n")
  axis(1, at = 1:4)
  for (a in ARMS) {
    b <- r[[a]]$by_session
    band_series(1:4, b$est, b$lo, b$hi, ARM_KEY[a])
  }
  if (i == 1) arm_legend("topleft", inset = c(0.0, 0.0))
  if (i == 2) text(4.22, ylim_exam[1] + 0.012, "below control", adj = c(1, 0), cex = 0.9, font = 3)
}

## C: by quantile of the exam score
par(mar = mar_rest)
taus <- dist$taus
panel("C", "Exam, by quantile", xlim = c(0.05, 0.95), ylim = ylim_exam,
      xlab = "Quantile of exam score", shade_below = TRUE, xaxt = "n")
axis(1, at = c(0.1, 0.3, 0.5, 0.7, 0.9))
for (a in rev(ARMS))
  band_series(taus, dist$qr_hat[a, ], dist$qr_lo[a, ], dist$qr_hi[a, ], ARM_KEY[a], cex = 1.15)

## D: by tercile of prior GPA
panel("D", "Exam, by prior GPA", xlim = c(0.5, 3.5), ylim = ylim_exam,
      xlab = "Tercile of prior GPA", shade_below = TRUE, xaxt = "n")
axis(1, at = 1:3, labels = c("Low", "Mid", "High"))
off <- c(GPTBase = -0.13, GPTTutor = 0.13)
for (a in ARMS) {
  b <- dist$terc$exam[[a]]$by_terc; x <- 1:3 + off[a]
  arrows(x, b$lo, x, b$hi, angle = 90, code = 3, length = 0.03, lwd = 1.1)
  points(x, b$est, pch = FIG_PCH[ARM_KEY[a]], bg = FIG_COL[ARM_KEY[a]], col = "black",
         cex = 1.5, lwd = 0.8)
}
invisible(dev.off())

cat("Figures written: fig_leverage.pdf, fig_effects.pdf\n")
