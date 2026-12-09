## =============================================================================
## 06_inference.R -- Extension 3: how strong is the evidence with 44 classrooms?
##
## (a) Where does identification come from? With teacher fixed effects, the
##     level of scores in a class whose teacher taught no other class in the
##     sample is absorbed by the teacher dummy, so that class contributes
##     (essentially) nothing to the treatment coefficients. Count the classes
##     that do contribute.
## (b) Re-test the four baseline coefficients with methods designed for few
##     clusters: CR1 with t(G-1), the cluster jackknife (CR3), the wild cluster
##     bootstrap, and randomization inference. Also record how often the
##     conventional test rejects in placebo re-assignments.
## (c) Leave-one-classroom-out and leave-one-teacher-out estimates.
## (d) The "crutch gap": practice minus exam score, the within-student contrast
##     identified by student-by-session fixed effects in a stacked regression.
##
## Input : data/final_data.csv
## Output: output/tables/tab_inference.tex, output/tables/tab_identification.tex,
##         output/tables/tab_sensitivity.tex, output/tables/tab_gap.tex
##         output/figures/fig_leaveout.pdf
##         output/logs/inference.rds
## =============================================================================

source(file.path("R", "00_setup.R"))
df <- load_sample()
d  <- df[complete.cases(df[, c("gpa_prev", "Grader")]), ]
ARMS <- c("GPTBase", "GPTTutor")
OUTS <- c(Part2Tot = "Practice", Part3Tot = "Exam")
G    <- length(unique(d$Class))

## ---- (a) Sources of identifying variation -------------------------------------------------
cls <- unique(d[, c("Class", "grade", "teacher", "arm")])
arms_per_teacher <- tapply(as.character(cls$arm), cls$teacher, function(a) length(unique(a)))
cls$teacher_n_arms    <- arms_per_teacher[as.character(cls$teacher)]
cls$teacher_n_classes <- as.numeric(table(cls$teacher)[as.character(cls$teacher)])
cls$identifying       <- cls$teacher_n_arms > 1
ident <- rbind(
  "Classrooms"                               = table(cls$arm),
  "Teacher has classes in $\\geq 2$ arms"    = tapply(cls$identifying, cls$arm, sum),
  "Teacher has a single class in the sample" = tapply(cls$teacher_n_classes == 1, cls$arm, sum)
)
cat("Identifying variation with teacher fixed effects:\n"); print(ident)
cat("Teachers:", nlevels(droplevels(cls$teacher)), "| with >= 2 arms:",
    sum(arms_per_teacher > 1, na.rm = TRUE), "\n")
## Teachers that compare GPT Base with Control directly
both <- tapply(as.character(cls$arm), cls$teacher, function(a) all(c("Control", "GPT Base") %in% a))
cat("Teachers with both a Control and a GPT Base class:", sum(both, na.rm = TRUE), "\n")
## The same comparison within teacher AND grade (grades study different material)
cell      <- paste(cls$teacher, cls$grade)
cell_arms <- tapply(as.character(cls$arm), cell, function(a) paste(sort(unique(a)), collapse = " + "))
cat("Teacher-by-grade cells by the arms they contain:\n"); print(table(cell_arms))
n_cell_both <- sum(grepl("Control", cell_arms) & grepl("GPT Base", cell_arms))
cat("Teacher-by-grade cells with both a Control and a GPT Base class:", n_cell_both, "\n")
cls$cell_identifying <- cell %in% names(cell_arms)[grepl("\\+", cell_arms)]
ident <- rbind(ident,
  "Same teacher \\emph{and grade} has classes in $\\geq 2$ arms" = tapply(cls$cell_identifying, cls$arm, sum))
print(ident)

## ---- (b) Baseline coefficients under different inference procedures ------------------------

#' Randomization inference for one treatment arm.
#'
#' Tests the sharp null hypothesis that the `target` arm has no effect on any
#' student, relative to control. Labels are permuted only among the classrooms
#' assigned to the target arm or to control, holding the number of target
#' classrooms fixed within each grade; classrooms of the other arm keep their
#' assignment and their indicator stays in the regression as a control. For
#' every draw the regression of `yname` on the target dummy and `controls` is
#' re-estimated and the cluster-robust t statistic is recorded; the p-value is
#' the share of draws with |t| at least as large as observed.
#'
#' Controls do not change across draws, so they are partialled out once
#' (Frisch-Waugh-Lovell) and each draw only involves the target dummy. Draws in
#' which the target dummy is collinear with the controls are redrawn.
#'
#' @return list(est, t, p, reject_conv = share of draws in which the
#'   conventional t(G-1) test rejects at 5%, crit95 = 95th percentile of |t|).
ri_test <- function(data, yname, controls = CONTROLS, target = "GPT Base",
                    B = B_RI, seed = SEED) {
  s     <- droplevels(data)
  other <- setdiff(levels(s$arm), c("Control", target))
  rhs   <- controls
  if (length(other)) { s$other_arm <- as.numeric(s$arm %in% other); rhs <- paste("other_arm +", rhs) }
  C    <- model.matrix(as.formula(paste("~", rhs)), data = s)
  qC   <- qr(C)
  n    <- nrow(s); k <- qC$rank + 1
  cl   <- as.integer(factor(s$Class)); Gs <- max(cl)
  cfac <- (Gs / (Gs - 1)) * ((n - 1) / (n - k))
  ytil <- qr.resid(qC, s[[yname]])
  ctab <- unique(data.frame(cl = cl, grade = s$grade, arm = as.character(s$arm)))
  ctab <- ctab[order(ctab$cl), ]
  movable <- ctab$arm %in% c("Control", target)

  tstat <- function(treated) {                # treated: 0/1 by classroom
    Dt  <- qr.resid(qC, treated[cl])
    den <- sum(Dt^2)
    if (den < 1e-8 * n) return(c(NA, NA))     # dummy collinear with the controls
    beta <- sum(Dt * ytil) / den
    sc   <- rowsum(Dt * (ytil - Dt * beta), cl)
    c(beta, beta / (sqrt(cfac * sum(sc^2)) / den))
  }
  d0  <- as.numeric(ctab$arm == target)
  obs <- tstat(d0)
  set.seed(seed)
  sim <- numeric(B)
  for (b in seq_len(B)) {
    repeat {
      x <- d0
      for (g in unique(ctab$grade[movable])) {
        i <- which(movable & ctab$grade == g); x[i] <- x[i][sample.int(length(i))]
      }
      tb <- tstat(x)[2]
      if (!is.na(tb)) break
    }
    sim[b] <- tb
  }
  list(est = obs[1], t = obs[2], p = (1 + sum(abs(sim) >= abs(obs[2]))) / (B + 1),
       reject_conv = mean(abs(sim) > qt(0.975, Gs - 1)), crit95 = unname(quantile(abs(sim), 0.95)),
       G = Gs, N = n)
}

#' Cluster jackknife (CR3): re-estimate dropping one classroom at a time.
jackknife <- function(yname, drop_var = "Class") {
  f   <- as.formula(paste(yname, "~", BASE_RHS))
  ids <- unique(as.character(d[[drop_var]]))
  est <- t(sapply(ids, function(g) coef(lm(f, data = d[as.character(d[[drop_var]]) != g, ]))[ARMS]))
  est
}

inference <- list(); loo <- list(); lot <- list()
for (y in names(OUTS)) {
  fit <- lm(as.formula(paste(y, "~", BASE_RHS)), data = d)
  b   <- coef(fit)[ARMS]
  se1 <- sqrt(diag(vcovCL(fit, cluster = d$Class)))[ARMS]
  loo[[y]] <- jackknife(y)                                    # G x 2
  lot[[y]] <- jackknife(y, "teacher")
  se3 <- sqrt((G - 1) / G * colSums(sweep(loo[[y]], 2, b)^2))   # centred on the full-sample estimate
  for (a in ARMS) {
    ri <- ri_test(d, y, target = ifelse(a == "GPTBase", "GPT Base", "GPT Tutor"))
    stopifnot(abs(ri$est - b[a]) < 1e-8)                      # FWL reproduces the lm estimate
    inference[[paste(y, a)]] <- c(
      est      = unname(b[a]),
      se_cr1   = unname(se1[a]),
      p_paper  = unname(2 * pt(-abs(b[a] / se1[a]), df = df.residual(fit))),  # as in the paper
      p_tG     = unname(2 * pt(-abs(b[a] / se1[a]), df = G - 1)),
      se_cr3   = unname(se3[a]),
      p_cr3    = unname(2 * pt(-abs(b[a] / se3[a]), df = G - 1)),
      p_wild   = (wb <- wild_coef(fit, d, a))$p,
      t_crit_wild = sqrt(wb$crit95),       # bootstrap 5% critical value for |t|
      p_ri     = ri$p,
      t_crit_ri   = ri$crit95,              # randomization 5% critical value for |t|
      placebo_rej = ri$reject_conv          # how often the conventional 5% test rejects under the null
    )
  }
}
inf_tab <- do.call(rbind, inference)
cat("\nBaseline coefficients under alternative inference procedures:\n"); print(round(inf_tab, 4))
cat("Conventional 5% critical value for |t|, t(G-1):", round(qt(0.975, G - 1), 3), "\n")
cat("placebo_rej = share of placebo re-assignments in which the conventional 5% test rejects\n")

cat("\nLeave-one-classroom-out range of the estimates:\n")
loo_range <- lapply(loo, function(m) apply(m, 2, range)); print(lapply(loo_range, round, 4))
cat("Leave-one-teacher-out range of the estimates:\n")
lot_range <- lapply(lot, function(m) apply(m, 2, range)); print(lapply(lot_range, round, 4))
infl <- loo$Part3Tot[order(loo$Part3Tot[, "GPTBase"]), "GPTBase"]
cat("Most influential classrooms for the GPT Base exam effect (estimate when dropped):\n")
print(round(c(head(infl, 3), tail(infl, 3)), 4))

## ---- (c') Sensitivity of the GPT Base exam effect to specification and method ----------------
## Each row re-estimates the effect of GPT Base on the exam score and reports the
## conventional, wild-bootstrap and randomization p-values for that specification.
no_teacher <- "gpa_prev + Session + Grader + Year"
pair       <- d[d$arm != "GPT Tutor", ]                 # GPT Base and Control classrooms only
sens_specs <- list(
  "Baseline (paper's specification)"          = list(data = d,    controls = CONTROLS),
  "No teacher fixed effects"                  = list(data = d,    controls = no_teacher),
  "Grade $\\times$ session fixed effects"     = list(data = d,    controls = paste(CONTROLS, "+ Year:Session")),
  "Teacher $\\times$ grade fixed effects"     = list(data = d,    controls = "gpa_prev + teacher:Year + Session + Grader"),
  "GPT Base and control classes only"         = list(data = pair, controls = CONTROLS),
  "\\quad without teacher fixed effects"      = list(data = pair, controls = no_teacher)
)
sens <- lapply(sens_specs, function(s) {
  trt <- if (any(s$data$arm == "GPT Tutor")) "GPTBase + GPTTutor" else "GPTBase"
  fit <- lm(as.formula(paste("Part3Tot ~", trt, "+", s$controls)), data = s$data)
  tab <- cl_table(fit, s$data, keep = "GPTBase")
  ri  <- ri_test(s$data, "Part3Tot", s$controls, target = "GPT Base")
  stopifnot(abs(ri$est - tab$est) < 1e-8)
  c(est = tab$est, se = tab$se, p_tG = tab$p, p_wild = wild_coef(fit, s$data, "GPTBase")$p,
    p_ri = ri$p, N = nobs(fit), G = attr(tab, "G"))
})
sens_tab <- do.call(rbind, sens)
cat("\nSensitivity of the GPT Base exam effect:\n"); print(round(sens_tab, 4))

## ---- (d) The crutch gap ---------------------------------------------------------------------
## Stacking practice and exam scores with student-by-session fixed effects and
## interacting a practice indicator with every regressor is numerically the same as
## regressing (practice - exam) on the arm dummies. Column 1 lets every baseline
## control shift the gap; column 2 uses only session effects and so keeps the
## observations with missing controls.
gap_specs <- list(
  "Baseline controls" = list(rhs = BASE_RHS, data = df),
  "Session effects only" = list(rhs = "GPTBase + GPTTutor + Session", data = df)
)
gap <- lapply(gap_specs, function(s) {
  fit <- lm(as.formula(paste("gap ~", s$rhs)), data = s$data)
  tab <- cl_table(fit, s$data, keep = ARMS)
  tab$wild_p <- sapply(ARMS, function(a) wild_coef(fit, s$data, a)$p)
  ## Test that the two tools inflate practice performance equally
  cn <- names(coef(fit))[!is.na(coef(fit))]
  R  <- matrix(0, 1, length(cn), dimnames = list(NULL, cn)); R[1, "GPTBase"] <- 1; R[1, "GPTTutor"] <- -1
  ## ... with the wild bootstrap as well: under H0 the two arms share one coefficient
  mf <- model.frame(fit); X <- model.matrix(fit)[, cn, drop = FALSE]
  Xr <- cbind(X[, !(cn %in% ARMS), drop = FALSE], any_ai = X[, "GPTBase"] + X[, "GPTTutor"])
  wb <- wild_wald(model.response(mf), X, Xr, R, s$data[rownames(mf), "Class"])
  list(tab = tab, N = nobs(fit), diff_p = cl_wald(fit, s$data, R)["p"], diff_wild_p = wb$p)
})
gap_ctrl <- mean(df$gap[df$arm == "Control"])
for (nm in names(gap)) {
  cat("\nGap regression:", nm, " N =", gap[[nm]]$N, "\n"); print(round(gap[[nm]]$tab, 4))
  cat("  GPT Base = GPT Tutor: p =", signif(gap[[nm]]$diff_p, 3), "| wild p =", gap[[nm]]$diff_wild_p, "\n")
}
cat("Control mean of the gap:", round(gap_ctrl, 3), "\n")

## ---- Tables ------------------------------------------------------------------------------------
lab <- c("Part2Tot GPTBase" = "Practice, GPT Base", "Part2Tot GPTTutor" = "Practice, GPT Tutor",
         "Part3Tot GPTBase" = "Exam, GPT Base",     "Part3Tot GPTTutor" = "Exam, GPT Tutor")
lines <- c(
  "\\begin{tabular}{lcccccccc}",
  "\\toprule",
  " & & \\multicolumn{2}{c}{Standard error} & \\multicolumn{5}{c}{$p$-value} \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-9}",
  paste(" & Estimate & CR1 & Jackknife & CR1, $t(n-k)$ & CR1, $t(G-1)$ & Jackknife &",
        "Wild bootstrap & Randomization \\\\"),
  "\\midrule",
  sapply(rownames(inf_tab), function(r) {
    x <- inf_tab[r, ]
    paste0(lab[r], " & ", neg(fmt(x["est"])), " & ", fmt(x["se_cr1"]), " & ", fmt(x["se_cr3"]), " & ",
           fmtp(x["p_paper"]), " & ", fmtp(x["p_tG"]), " & ", fmtp(x["p_cr3"]), " & ",
           fmtp(x["p_wild"]), " & ", fmtp(x["p_ri"]), " \\\\")
  }),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_inference")

lines <- c(
  "\\begin{tabular}{lccc}",
  "\\toprule",
  " & Control & GPT Base & GPT Tutor \\\\",
  "\\midrule",
  sapply(rownames(ident), function(r) paste0(r, " & ", paste(ident[r, ], collapse = " & "), " \\\\")),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_identification")

lines <- c(
  "\\begin{tabular}{lccccccc}",
  "\\toprule",
  " & & & \\multicolumn{3}{c}{$p$-value} & & \\\\",
  "\\cmidrule(lr){4-6}",
  "Specification & Estimate & SE & $t(G-1)$ & Wild bootstrap & Randomization & Obs. & Classes \\\\",
  "\\midrule",
  sapply(rownames(sens_tab), function(r) {
    x <- sens_tab[r, ]
    paste0(r, " & ", neg(fmt(x["est"])), " & ", fmt(x["se"]), " & ", fmtp(x["p_tG"]), " & ",
           fmtp(x["p_wild"]), " & ", fmtp(x["p_ri"]), " & ", fmt_n(x["N"]), " & ", x["G"], " \\\\")
  }),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_sensitivity")

gcell <- function(nm) {
  t <- gap[[nm]]$tab; e <- est_se(t$est, t$se)
  list(est = e$est, se = e$se, wp = paste0("[", fmtp(t$wild_p), "]"), N = fmt_n(gap[[nm]]$N),
       dp = fmtp(gap[[nm]]$diff_p), dwp = paste0("[", fmtp(gap[[nm]]$diff_wild_p), "]"))
}
g1 <- gcell(names(gap)[1]); g2 <- gcell(names(gap)[2])
lines <- c(
  "\\begin{tabular}{lcc}",
  "\\toprule",
  " & (1) & (2) \\\\",
  paste0(" & ", paste(names(gap), collapse = " & "), " \\\\"),
  "\\midrule",
  paste0("GPT Base & ", g1$est[1], " & ", g2$est[1], " \\\\"),
  paste0(" & ", g1$se[1], " & ", g2$se[1], " \\\\"),
  paste0(" & ", g1$wp[1], " & ", g2$wp[1], " \\\\"),
  paste0("GPT Tutor & ", g1$est[2], " & ", g2$est[2], " \\\\"),
  paste0(" & ", g1$se[2], " & ", g2$se[2], " \\\\"),
  paste0(" & ", g1$wp[2], " & ", g2$wp[2], " \\\\"),
  "\\addlinespace",
  paste0("$p$-value, GPT Base $=$ GPT Tutor & ", g1$dp, " & ", g2$dp, " \\\\"),
  paste0(" & ", g1$dwp, " & ", g2$dwp, " \\\\"),
  paste0("Observations & ", g1$N, " & ", g2$N, " \\\\"),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_gap")

## ---- Figure: leave-one-classroom-out estimates of the exam effects -------------------------------
full <- inf_tab[c("Part3Tot GPTBase", "Part3Tot GPTTutor"), "est"]
pdf(file.path(FIG_DIR, "fig_leaveout.pdf"), width = 7.2, height = 2.6)
par(mar = c(3.6, 6.2, 1.2, 1), mgp = c(2.3, 0.6, 0), tcl = -0.25, cex.axis = 0.85, cex.lab = 0.9,
    family = "sans")
xr <- range(c(loo$Part3Tot, 0)) + c(-0.008, 0.008)
plot(NA, xlim = xr, ylim = c(0.5, 2.5), yaxt = "n", xaxt = "n", bty = "n", ylab = "",
     xlab = "Estimated effect on the exam score when one classroom is dropped")
abline(v = pretty(xr), col = COL["grid"], lwd = 0.8)
abline(v = 0, col = COL["ink"], lwd = 1)
axis(1, col = NA, col.ticks = COL["muted"])
axis(2, at = 2:1, labels = c("GPT Base", "GPT Tutor"), las = 1, tick = FALSE, col.axis = COL["ink"])
set.seed(SEED)
for (i in 1:2) {
  a <- ARMS[i]; key <- c("base", "tutor")[i]; yy <- 3 - i
  points(loo$Part3Tot[, a], yy + runif(G, -0.16, 0.16), pch = PCH[key],
         col = adjustcolor(COL[key], 0.6), cex = 0.9)
  segments(full[i], yy - 0.32, full[i], yy + 0.32, col = COL["ink"], lwd = 2)
}
text(full[1], 2.32, "full sample", pos = 3, offset = 0.2, cex = 0.75, col = COL["ink"], xpd = NA)
invisible(dev.off())

save_results(list(ident = ident, classes = cls, n_cell_both = n_cell_both, inf_tab = inf_tab, loo = loo, lot = lot,
                  loo_range = loo_range, lot_range = lot_range, sens_tab = sens_tab, gap = gap, gap_ctrl = gap_ctrl,
                  G = G), "inference")
