## =============================================================================
## 05_distribution.R -- Extension 2: who is affected?
##
## (a) Quantile regressions of the exam score on the arm dummies and the
##     baseline controls, tau = 0.1, ..., 0.9. Standard errors and confidence
##     intervals come from a cluster (pairs) bootstrap that resamples whole
##     classrooms within treatment arm.
## (b) Effects by tercile of prior GPA (arm x tercile interactions), with a test
##     that the three tercile effects are equal.
## (c) Linear probability models for two points of the exam-score distribution
##     (a zero score; a score of at least one half), which are informative where
##     the floor at zero makes low quantiles uninformative.
##
## Input : data/final_data.csv
## Output: output/tables/tab_quantile.tex, output/tables/tab_terciles.tex
##         output/figures/fig_quantile.pdf
##         output/logs/distribution.rds
## =============================================================================

source(file.path("R", "00_setup.R"))
df <- load_sample()
d  <- df[complete.cases(df[, c("gpa_prev", "Grader")]), ]     # estimation sample
TAUS <- seq(0.1, 0.9, by = 0.1)
ARMS <- c("GPTBase", "GPTTutor")

## ---- (a) Quantile regression -------------------------------------------------------------
X <- model.matrix(as.formula(paste("~", BASE_RHS)), data = d)
y <- d$Part3Tot

#' Quantile-regression coefficients on the two arm dummies for all taus.
#' Columns that are collinear in a bootstrap sample (e.g. the dummy of a teacher
#' whose classes were not drawn) are dropped; the arm dummies come first in the
#' pivoting order so they are always kept.
#' Returns NULL when an arm dummy is itself collinear with the other columns
#' (the effect is then not identified in that sample).
qr_arms <- function(X, y, method = "fn") {
  first <- match(ARMS, colnames(X))
  if (qr(X[, -first])$rank + length(first) > qr(X)$rank) return(NULL)
  ord   <- c(first, setdiff(seq_len(ncol(X)), first))
  q     <- qr(X[, ord])
  keep  <- ord[q$pivot[seq_len(q$rank)]]
  sapply(TAUS, function(tau) {
    b <- suppressWarnings(rq.fit(X[, keep], y, tau = tau, method = method)$coefficients)
    b[match(ARMS, colnames(X)[keep])]
  })
}
## Point estimates use the exact simplex algorithm; the bootstrap uses the
## faster interior-point algorithm.
qr_hat <- qr_arms(X, y, method = "br"); dimnames(qr_hat) <- list(ARMS, TAUS)

set.seed(SEED)
classes_by_arm <- split(unique(d[, c("Class", "arm")])$Class, unique(d[, c("Class", "arm")])$arm)
rows_by_class  <- split(seq_len(nrow(d)), d$Class)
boot <- array(NA, c(2, length(TAUS), B_QR))
n_redraw <- 0
for (b in seq_len(B_QR)) {
  repeat {                                   # redraw samples in which an arm effect is not identified
    draw <- unlist(lapply(classes_by_arm, function(cl) sample(cl, length(cl), replace = TRUE)))
    idx  <- unlist(rows_by_class[draw], use.names = FALSE)
    est  <- qr_arms(X[idx, , drop = FALSE], y[idx])
    if (!is.null(est)) break
    n_redraw <- n_redraw + 1
  }
  boot[, , b] <- est
}
cat("Bootstrap samples redrawn because an arm effect was not identified:", n_redraw, "\n")
qr_se <- apply(boot, c(1, 2), sd);                         dimnames(qr_se) <- dimnames(qr_hat)
qr_lo <- apply(boot, c(1, 2), quantile, probs = 0.025);    dimnames(qr_lo) <- dimnames(qr_hat)
qr_hi <- apply(boot, c(1, 2), quantile, probs = 0.975);    dimnames(qr_hi) <- dimnames(qr_hat)
qr_p  <- 2 * pnorm(-abs(qr_hat / qr_se))

ols <- cl_table(lm(as.formula(paste("Part3Tot ~", BASE_RHS)), data = df), df, keep = ARMS)
cat("Quantile regression, exam score (cluster bootstrap, B =", B_QR, ")\n")
for (a in ARMS) {
  cat("\n", a, "\n"); print(round(rbind(est = qr_hat[a, ], se = qr_se[a, ], lo = qr_lo[a, ], hi = qr_hi[a, ]), 4))
}
cat("\nUnconditional exam-score quantiles in the control group:\n")
ctrl_q <- quantile(d$Part3Tot[d$arm == "Control"], TAUS); print(round(ctrl_q, 3))

## ---- (b) Effects by prior-GPA tercile --------------------------------------------------------
fit_terciles <- function(yname) {
  rhs <- paste("GPTBase:gpa_terc + GPTTutor:gpa_terc + gpa_terc +", CONTROLS)
  fit <- lm(as.formula(paste(yname, "~", rhs)), data = df)
  mf  <- model.frame(fit)
  Xt  <- model.matrix(fit); Xt <- Xt[, !is.na(coef(fit)), drop = FALSE]
  cn  <- colnames(Xt)
  tab <- cl_table(fit, df)
  out <- list(N = nobs(fit))
  for (a in ARMS) {
    idx <- grep(paste0("^", a, ":gpa_terc|^gpa_terc[A-Za-z]+:", a), cn)
    stopifnot(length(idx) == 3)
    R   <- equal_R(cn, idx)
    Xr  <- cbind(Xt[, -idx, drop = FALSE], pooled = rowSums(Xt[, idx]))
    out[[a]] <- list(by_terc = tab[cn[idx], ], equal_p = cl_wald(fit, df, R)["p"],
                     equal_wild_p = wild_wald(model.response(mf), Xt, Xr, R,
                                              df[rownames(mf), "Class"])$p)
  }
  out
}
terc <- list(practice = fit_terciles("Part2Tot"), exam = fit_terciles("Part3Tot"))
for (nm in names(terc)) for (a in ARMS) {
  cat("\n", nm, a, "by GPA tercile:\n"); print(round(terc[[nm]][[a]]$by_terc[, c("est", "se", "p")], 4))
  cat(sprintf("  equality p = %.4f, wild p = %.4f\n", terc[[nm]][[a]]$equal_p, terc[[nm]][[a]]$equal_wild_p))
}
cat("\nGPA tercile cut-offs:", round(attr(df, "gpa_cuts"), 3), "\n")

## ---- (c) Points of the distribution: zero score, score >= 0.5 -----------------------------------
df$exam_zero <- as.numeric(df$Part3Tot == 0)
df$exam_half <- as.numeric(df$Part3Tot >= 0.5)
lpm <- lapply(c(exam_zero = "exam_zero", exam_half = "exam_half"), function(v) {
  fit <- lm(as.formula(paste(v, "~", BASE_RHS)), data = df)
  tab <- cl_table(fit, df, keep = ARMS)
  tab$wild_p <- sapply(ARMS, function(a) wild_coef(fit, df, a)$p)
  list(tab = tab, ctrl_mean = mean(df[[v]][df$arm == "Control"]), N = nobs(fit))
})
for (v in names(lpm)) { cat("\nLPM:", v, " control mean", round(lpm[[v]]$ctrl_mean, 3), "\n"); print(round(lpm[[v]]$tab, 4)) }

## ---- Tables ----------------------------------------------------------------------------------
qrow <- function(a, label) {
  e <- est_se(qr_hat[a, ], qr_se[a, ])
  o <- est_se(ols[a, "est"], ols[a, "se"])
  c(paste0(label, " & ", paste(e$est, collapse = " & "), " & ", o$est, " \\\\"),
    paste0(" & ", paste(e$se, collapse = " & "), " & ", o$se, " \\\\"))
}
lines <- c(
  "\\begin{tabular}{l*{9}{c}c}",
  "\\toprule",
  " & \\multicolumn{9}{c}{Quantile $\\tau$ of the exam score} & \\\\",
  "\\cmidrule(lr){2-10}",
  paste0(" & ", paste(fmt(TAUS, 1), collapse = " & "), " & OLS \\\\"),
  "\\midrule",
  qrow("GPTBase", "GPT Base"), qrow("GPTTutor", "GPT Tutor"),
  "\\addlinespace",
  paste0("Control quantile & ", paste(fmt(ctrl_q, 3), collapse = " & "), " & \\\\"),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_quantile")

tcell <- function(r, a) {
  bt <- r[[a]]$by_terc; e <- est_se(bt$est, bt$se)
  list(est = e$est, se = e$se, eq = fmt(r[[a]]$equal_wild_p))
}
tc <- list(tcell(terc$practice, "GPTBase"), tcell(terc$practice, "GPTTutor"),
           tcell(terc$exam, "GPTBase"), tcell(terc$exam, "GPTTutor"))
trow <- function(label, f) paste0(label, " & ", paste(sapply(tc, f), collapse = " & "), " \\\\")
lcell <- function(v) {
  t <- lpm[[v]]$tab; e <- est_se(t$est, t$se)
  list(est = e$est, se = e$se, wp = paste0("[", fmt(t$wild_p), "]"))
}
lz <- lcell("exam_zero"); lh <- lcell("exam_half")
lines <- c(
  "\\begin{tabular}{lcccc}",
  "\\toprule",
  "\\multicolumn{5}{l}{\\emph{Panel A: effects by tercile of prior GPA}} \\\\",
  " & \\multicolumn{2}{c}{Practice score (Part 2)} & \\multicolumn{2}{c}{Exam score (Part 3)} \\\\",
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  " & GPT Base & GPT Tutor & GPT Base & GPT Tutor \\\\",
  "\\midrule",
  unlist(lapply(1:3, function(i) c(trow(paste(c("Low", "Middle", "High")[i], "GPA"), function(c) c$est[i]),
                                   trow("", function(c) c$se[i])))),
  trow("Equal effects, wild $p$", function(c) c$eq),
  "\\midrule",
  "\\multicolumn{5}{l}{\\emph{Panel B: points of the exam-score distribution (linear probability models)}} \\\\",
  " & \\multicolumn{2}{c}{Pr(exam score $= 0$)} & \\multicolumn{2}{c}{Pr(exam score $\\geq 0.5$)} \\\\",
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  " & GPT Base & GPT Tutor & GPT Base & GPT Tutor \\\\",
  "\\midrule",
  paste0("Effect & ", paste(c(lz$est, lh$est), collapse = " & "), " \\\\"),
  paste0(" & ", paste(c(lz$se, lh$se), collapse = " & "), " \\\\"),
  paste0("Wild bootstrap $p$ & ", paste(c(lz$wp, lh$wp), collapse = " & "), " \\\\"),
  sprintf("Control mean & \\multicolumn{2}{c}{%s} & \\multicolumn{2}{c}{%s} \\\\",
          fmt(lpm$exam_zero$ctrl_mean), fmt(lpm$exam_half$ctrl_mean)),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_terciles")

## ---- Figure: quantile effects ---------------------------------------------------------------------
pdf(file.path(FIG_DIR, "fig_quantile.pdf"), width = 7.2, height = 3.4)
par(mfrow = c(1, 2), mar = c(3.6, 3.8, 2.2, 0.8), mgp = c(2.3, 0.6, 0), tcl = -0.25,
    cex.axis = 0.85, cex.lab = 0.9, family = "sans")
ylim <- range(c(qr_lo, qr_hi, 0)) + c(-0.01, 0.01)
qpanel <- function(a, key, title) {
  plot(NA, xlim = c(0.08, 0.92), ylim = ylim, xaxt = "n", yaxt = "n", bty = "n",
       xlab = "Quantile of the exam score", ylab = "Effect relative to control")
  abline(h = pretty(ylim), col = COL["grid"], lwd = 0.8)
  abline(h = 0, col = COL["ink"], lwd = 1)
  axis(1, at = TAUS, labels = fmt(TAUS, 1), col = NA, col.ticks = COL["muted"])
  axis(2, las = 1, col = NA, col.ticks = COL["muted"])
  polygon(c(TAUS, rev(TAUS)), c(qr_lo[a, ], rev(qr_hi[a, ])),
          col = adjustcolor(COL[key], 0.18), border = NA)
  abline(h = ols[a, "est"], col = COL["muted"], lty = 2, lwd = 1.2)
  lines(TAUS, qr_hat[a, ], col = COL[key], lwd = 1.8)
  points(TAUS, qr_hat[a, ], pch = PCH[key], col = COL[key], cex = 1.05)
  text(0.92, ols[a, "est"], "OLS", pos = 3, offset = 0.25, cex = 0.75, col = COL["muted"], xpd = NA)
  title(main = title, adj = 0, cex.main = 0.95, font.main = 1, col.main = COL["ink"])
}
qpanel("GPTBase", "base", "A. GPT Base")
qpanel("GPTTutor", "tutor", "B. GPT Tutor")
invisible(dev.off())

save_results(list(taus = TAUS, qr_hat = qr_hat, qr_se = qr_se, qr_lo = qr_lo, qr_hi = qr_hi,
                  ols = ols, ctrl_q = ctrl_q, terc = terc, lpm = lpm), "distribution")
