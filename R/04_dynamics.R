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
## Output: output/tables/tab_sessions.tex    (supplementary)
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


save_results(list(res = res, rob = rob), "dynamics")
