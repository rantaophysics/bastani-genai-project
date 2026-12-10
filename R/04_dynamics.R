## =============================================================================
## 04_dynamics.R -- do the treatment effects change across sessions?
##
## Model: the baseline specification with each arm dummy interacted with the
## four session indicators,
##   y_ics = sum_s b1s GPTBase_c 1[s] + sum_s b2s GPTTutor_c 1[s] + controls + e,
## plus (i) a test that the four session effects are equal and (ii) a linear
## trend version, GPTBase_c x (s - 1). Tests use the cluster-robust Wald
## statistic with both the F(q, G-1) reference and the wild cluster bootstrap.
##
## Input : data/final_data.csv
## Output: output/tables/tab_sessions.tex    (report Table A1)
##         output/figures/fig_dynamics.pdf   (report Figure 2)
##         output/logs/dynamics.rds
## =============================================================================

source(file.path("R", "00_setup.R"))
df <- load_sample()

#' Fit the session-interacted model and run the equality and trend tests.
#' @param y    outcome name.
#' @param data analysis data.
#' @param extra additional right-hand-side terms (robustness).
fit_dynamics <- function(y, data, extra = "") {
  rhs <- paste("GPTBase:Session + GPTTutor:Session +", CONTROLS, extra)
  fit <- lm(as.formula(paste(y, "~", rhs)), data = data)
  mf  <- model.frame(fit)
  X   <- model.matrix(fit); X <- X[, !is.na(coef(fit)), drop = FALSE]
  cn  <- colnames(X)
  cl  <- data[rownames(mf), "Class"]
  yv  <- model.response(mf)
  tab <- cl_table(fit, data)

  out <- list(N = nobs(fit), G = attr(tab, "G"))
  for (arm in c("GPTBase", "GPTTutor")) {
    idx <- grep(paste0("^", arm, ":Session|^Session[0-9]:", arm), cn)
    stopifnot(length(idx) == 4)
    R   <- equal_R(cn, idx)
    ## Restricted design under H0 (equal effects): pool the four columns into one
    Xr  <- cbind(X[, -idx, drop = FALSE], pooled = rowSums(X[, idx]))
    asy <- cl_wald(fit, data, R)
    wb  <- wild_wald(yv, X, Xr, R, cl)
    stopifnot(abs(wb$stat - asy["F"]) < 1e-6 * max(1, asy["F"]))   # same statistic both ways
    out[[arm]] <- list(by_session = tab[cn[idx], ], equal_F = asy["F"], equal_p = asy["p"],
                       equal_wild_p = wb$p)
  }

  ## Linear trend in the session number
  data$s0 <- data$session_n - 1
  fit_t <- lm(as.formula(paste(y, "~ GPTBase + GPTTutor + GPTBase:s0 + GPTTutor:s0 +",
                               CONTROLS, extra)), data = data)
  tt <- cl_table(fit_t, data)
  for (arm in c("GPTBase", "GPTTutor")) {
    nm <- paste0(arm, ":s0")
    out[[arm]]$trend <- c(unlist(tt[nm, c("est", "se", "p")]),
                          wild_p = wild_coef(fit_t, data, nm)$p)
  }
  out
}

res <- list(exam = fit_dynamics("Part3Tot", df), practice = fit_dynamics("Part2Tot", df))

## ---- Robustness of the exam dynamics ------------------------------------------------
n_sess   <- table(df$student)
balanced <- df[df$student %in% names(n_sess)[n_sess == 4], ]       # attended all four
is_nc    <- paste(df$Class, df$Session) %in% paste(NONCOMPLIERS$Class, NONCOMPLIERS$Session)
rob <- list(
  "Baseline"                    = res$exam,
  "Grade $\\times$ session FE"  = fit_dynamics("Part3Tot", df, "+ Year:Session"),
  "Attended all four sessions"  = fit_dynamics("Part3Tot", balanced),
  "Excl. non-compliers"         = fit_dynamics("Part3Tot", df[!is_nc, ])
)

## ---- Console report -------------------------------------------------------------------
report <- function(r, title) {
  cat("\n=====", title, " N =", r$N, " G =", r$G, "=====\n")
  for (arm in c("GPTBase", "GPTTutor")) {
    cat(arm, "by session:\n"); print(round(r[[arm]]$by_session[, c("est", "se", "p", "lo", "hi")], 4))
    cat(sprintf("  equality: F = %.3f, p = %.4f, wild p = %.4f | trend/session = %.4f (%.4f), p = %.4f, wild p = %.4f\n",
                r[[arm]]$equal_F, r[[arm]]$equal_p, r[[arm]]$equal_wild_p,
                r[[arm]]$trend["est"], r[[arm]]$trend["se"], r[[arm]]$trend["p"], r[[arm]]$trend["wild_p"]))
  }
}
report(res$exam, "Exam (Part 3)"); report(res$practice, "Practice (Part 2)")
for (nm in names(rob)[-1]) report(rob[[nm]], paste("Exam robustness:", nm))

## ---- Table: session-specific effects, baseline and robustness -------------------------------
## One block per outcome/specification, two arms per block. All p-values in the
## table are wild cluster bootstrap p-values.
blocks <- c(list("Practice: baseline" = res$practice, "Exam: baseline" = res$exam),
            setNames(rob[-1], c("Exam: grade $\\times$ session FE", "Exam: attended all four",
                                "Exam: excl. non-compliers")))
stopifnot(length(blocks) == 5, identical(names(rob)[-1],
          c("Grade $\\times$ session FE", "Attended all four sessions", "Excl. non-compliers")))
brow <- function(nm) {
  r <- blocks[[nm]]
  one <- function(arm, label, first) {
    b <- r[[arm]]$by_session; tr <- r[[arm]]$trend
    c(paste0(if (first) nm else "", " & ", label, " & ", paste(neg(fmt(b$est)), collapse = " & "), " & ",
             fmtp(r[[arm]]$equal_wild_p), " & ", neg(fmt(tr["est"])), " & ", fmtp(tr["wild_p"]), " \\\\"),
      paste0(if (first) paste0("\\quad $N=", fmt_n(r$N), "$") else "", " & & ",
             paste0("(", fmt(b$se), ")", collapse = " & "), " & & (", fmt(tr["se"]), ") & \\\\"))
  }
  c(one("GPTBase", "GPT Base", TRUE), one("GPTTutor", "GPT Tutor", FALSE))
}
lines <- c(
  "\\begin{tabular}{llccccccc}",
  "\\toprule",
  " & & \\multicolumn{4}{c}{Effect in session} & Equal & \\multicolumn{2}{c}{Trend per session} \\\\",
  "\\cmidrule(lr){3-6}\\cmidrule(lr){8-9}",
  "Outcome: specification & Arm & 1 & 2 & 3 & 4 & effects, $p$ & Slope & $p$ \\\\",
  "\\midrule",
  unlist(lapply(names(blocks), function(nm) c(brow(nm), "\\addlinespace"))),
  "\\bottomrule",
  "\\end{tabular}"
)
lines <- lines[-(length(lines) - 2)]            # drop the last \addlinespace
write_tex(lines, "tab_sessions")

## ---- Figure: session-specific effects with 95% confidence intervals --------------------------
## Both panels use the same vertical scale, so the size of the practice effects
## can be compared directly with the size of the exam effects.
ylim <- c(-0.2, 0.6)
stopifnot(all(sapply(res, function(r) sapply(c("GPTBase", "GPTTutor"), function(a)
  min(r[[a]]$by_session$lo) > ylim[1] && max(r[[a]]$by_session$hi) < ylim[2]))))
pdf(file.path(FIG_DIR, "fig_dynamics.pdf"), width = 7.2, height = 2.75)
par(mfrow = c(1, 2), mar = c(3.6, 3.8, 2.2, 0.8), mgp = c(2.3, 0.6, 0), tcl = -0.25,
    cex.axis = 0.85, cex.lab = 0.9, family = "sans")
panel <- function(r, title) {
  plot(NA, xlim = c(0.6, 4.4), ylim = ylim, xaxt = "n", yaxt = "n", bty = "n",
       xlab = "Session", ylab = "Effect relative to control")
  abline(h = pretty(ylim), col = COL["grid"], lwd = 0.8)
  abline(h = 0, col = COL["ink"], lwd = 1)
  axis(1, at = 1:4, col = NA, col.ticks = COL["muted"])
  axis(2, las = 1, col = NA, col.ticks = COL["muted"])
  off <- c(GPTBase = -0.08, GPTTutor = 0.08); key <- c(GPTBase = "base", GPTTutor = "tutor")
  for (arm in c("GPTBase", "GPTTutor")) {
    b <- r[[arm]]$by_session; x <- 1:4 + off[arm]
    segments(x, b$lo, x, b$hi, col = COL[key[arm]], lwd = 1.6)
    lines(x, b$est, col = COL[key[arm]], lwd = 1.6)
    points(x, b$est, pch = PCH[key[arm]], col = COL[key[arm]], cex = 1.15)
  }
  title(main = title, adj = 0, cex.main = 0.95, font.main = 1, col.main = COL["ink"])
  legend("topleft", legend = c("GPT Base", "GPT Tutor"), pch = PCH[c("base", "tutor")], lwd = 1.6,
         col = COL[c("base", "tutor")], bty = "n", cex = 0.85, text.col = COL["ink"], inset = c(0.01, 0))
}
panel(res$practice, "A. Practice score (AI available)")
panel(res$exam, "B. Exam score (no AI)")
invisible(dev.off())

save_results(list(res = res, rob = rob), "dynamics")
