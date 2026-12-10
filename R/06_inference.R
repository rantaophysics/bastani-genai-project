## =============================================================================
## 06_inference.R -- how strong is the evidence with 44 classrooms?
##
## (a) Design. With teacher fixed effects the treatment coefficients are
##     identified by comparing classrooms of the same teacher. Tabulate the
##     teacher-by-arm structure of the main sample and of the sample that
##     includes the six honors classrooms.
## (b) Partial leverage: each classroom's share of the variation that
##     identifies a coefficient, and the effective number of clusters.
## (c) Re-test the baseline coefficients (practice score, exam score, and the
##     practice-minus-exam gap) with procedures designed for few clusters: the
##     wild cluster bootstrap (p-value and 95% confidence interval by test
##     inversion), randomization inference, and the cluster jackknife (CR3),
##     next to the conventional CR1 test. Also record how often the
##     conventional test rejects in placebo re-assignments.
## (d) Leave-one-classroom-out and leave-one-teacher-out estimates, and the
##     figure of leave-one-out estimates against leverage.
## (e) The GPT Base exam effect under alternative specifications, including
##     the sample with honors classrooms.
## (f) The practice-exam gap: equality of the two arms, and a version without
##     controls.
##
## Input : data/final_data.csv
## Output: output/tables/tab_design.tex       (report Table 2)
##         output/tables/tab_inference.tex    (report Table 3)
##         output/tables/tab_sensitivity.tex  (report Table 4)
##         output/figures/fig_leaveout.pdf    (report Figure 1)
##         output/logs/inference.rds
## =============================================================================

source(file.path("R", "00_setup.R"))
has_controls <- function(x) x[complete.cases(x[, c("gpa_prev", "Grader")]), ]
df <- load_sample()
d  <- has_controls(df)                           # estimation sample, main
dh <- has_controls(load_sample(include_honors = TRUE))   # estimation sample incl. honors
ARMS    <- c("GPTBase", "GPTTutor")
ARM_LAB <- c(GPTBase = "GPT Base", GPTTutor = "GPT Tutor")
OUTS    <- c(Part2Tot = "Practice score", Part3Tot = "Exam score", gap = "Practice minus exam")
G       <- length(unique(d$Class))
SAMPLES <- list(main = d, honors = dh)

## ---- (a) Teacher-by-arm structure ---------------------------------------------------------

#' Classroom-level description of a sample: for every classroom, how many
#' classrooms its teacher has in the sample and whether any of them is in
#' another arm. A classroom whose teacher has no classroom in another arm does
#' not help to identify the arm coefficients once teacher effects are included.
#'
#' @return list(classes = one row per classroom, counts = classrooms by arm,
#'   teachers = number of teachers, both = teachers with both a GPT Base and a
#'   control classroom, cells_both = teacher-by-grade cells with both).
design_summary <- function(s) {
  cls <- unique(s[, c("Class", "grade", "teacher", "arm", "Honors")])
  stopifnot(!anyDuplicated(cls$Class))
  cls$teacher  <- as.character(cls$teacher)
  arms_of      <- lapply(split(as.character(cls$arm), cls$teacher), unique)
  cls$n_classes <- as.numeric(table(cls$teacher)[cls$teacher])
  cls$single    <- cls$n_classes == 1
  cls$no_other_arm <- sapply(cls$teacher, function(t) length(arms_of[[t]]) == 1)
  cls$has_control  <- sapply(cls$teacher, function(t) "Control" %in% arms_of[[t]])
  has_both   <- function(a) all(c("Control", "GPT Base") %in% a)
  cell_arms  <- lapply(split(as.character(cls$arm), paste(cls$teacher, cls$grade)), unique)
  counts <- rbind(
    classrooms   = table(cls$arm),
    no_other_arm = tapply(cls$no_other_arm, cls$arm, sum),
    single       = tapply(cls$single, cls$arm, sum),
    base_with_control = c(NA, sum(cls$arm == "GPT Base" & cls$has_control), NA))
  rownames(cls) <- cls$Class
  list(classes = cls, counts = counts, teachers = length(arms_of),
       both = sum(sapply(arms_of, has_both)), cells_both = sum(sapply(cell_arms, has_both)))
}
design <- lapply(SAMPLES, design_summary)
for (nm in names(design)) {
  x <- design[[nm]]
  cat("\n=== Design,", nm, "sample:", nrow(x$classes), "classrooms,", x$teachers, "teachers ===\n")
  print(x$counts)
  cat("Teachers with both a Control and a GPT Base classroom:", x$both, "\n")
  cat("Teacher-by-grade cells with both a Control and a GPT Base classroom:", x$cells_both, "\n")
}
## The two definitions coincide in the main sample (no teacher has several
## classrooms that are all in one arm); they differ once honors are included.
stopifnot(all(design$main$counts["no_other_arm", ] == design$main$counts["single", ]))

## What including the honors classrooms changes for the single-classroom
## teachers of the main sample
cm <- design$main$classes; ch <- design$honors$classes
single_base_teachers <- cm$teacher[cm$single & cm$arm == "GPT Base"]
hon <- ch[ch$Honors == 1, c("Class", "teacher", "arm")]
hon$teacher_in_main <- ifelse(hon$teacher %in% cm$teacher,
                              ifelse(hon$teacher %in% cm$teacher[cm$single], "single classroom", "several classrooms"),
                              "none")
hon$main_arm <- sapply(hon$teacher, function(t) paste(unique(as.character(cm$arm[cm$teacher == t])), collapse = " + "))
cat("\nHonors classrooms, their arm, and their teacher's classrooms in the main sample:\n")
print(hon, row.names = FALSE)
hon_sb <- hon[hon$teacher %in% single_base_teachers, ]
cat("Single-classroom GPT Base teachers of the main sample:", length(single_base_teachers),
    "| of these also teach an honors classroom:", nrow(hon_sb),
    "| honors classroom is Control:", sum(hon_sb$arm == "Control"),
    "| is GPT Base:", sum(hon_sb$arm == "GPT Base"), "\n")
stopifnot(design$honors$both - design$main$both == sum(hon_sb$arm == "Control"))
## In the larger sample, a within-teacher GPT Base vs control comparison of a
## regular with an honors classroom:
cat("Teachers whose only GPT Base vs Control contrast is regular vs honors:",
    sum(hon_sb$arm == "Control"), "of", design$honors$both, "teachers with both arms\n")

## How unusual is the concentration of single-classroom teachers in GPT Base?
## Reference distribution: the 13 GPT Base classrooms are a simple random draw
## from the 44 classrooms of the main sample, ignoring teachers and grades. The
## number of the 7 single-teacher classrooms that fall in GPT Base is then
## hypergeometric. This describes the realized design; it is not a model of the
## authors' assignment procedure, which balanced observables under scheduling
## constraints and also assigned arms to the honors classrooms.
n_single      <- sum(cm$single)
n_single_base <- sum(cm$single & cm$arm == "GPT Base")
n_base        <- sum(cm$arm == "GPT Base")
p_hyper <- phyper(n_single_base - 1, n_base, G - n_base, n_single, lower.tail = FALSE)
stopifnot(abs(p_hyper - sum(dhyper(n_single_base:n_single, n_base, G - n_base, n_single))) < 1e-12)
cat(sprintf("\nSingle-classroom teachers: %d, of which in GPT Base: %d. P(at least %d of %d in GPT Base | %d of %d classrooms drawn at random) = %.4f\n",
            n_single, n_single_base, n_single_base, n_single, n_base, G, p_hyper))

## ---- (b) Partial leverage -------------------------------------------------------------------

#' Partial leverage of each classroom for one arm coefficient.
#'
#' By the Frisch-Waugh-Lovell theorem the coefficient on an arm dummy D equals
#' sum(Dt * y) / sum(Dt^2), where Dt is the residual from regressing D on all
#' other regressors. A classroom's share of sum(Dt^2) is therefore its share of
#' the variation that identifies the coefficient: its partial leverage
#' (MacKinnon, Nielsen and Webb 2023). The shares sum to one.
#'
#' The effective number of clusters reported here is the inverse Herfindahl
#' index of the shares, 1 / sum(share^2): it equals the number of classrooms
#' when all have the same share and 1 when a single classroom carries all of
#' the identifying variation.
#'
#' @param s      estimation sample.
#' @param target the arm dummy of interest ("GPTBase" or "GPTTutor").
#' @return list(share = named vector by classroom, eff = effective number of
#'   clusters, G = number of classrooms).
partial_leverage <- function(s, target, controls = CONTROLS) {
  other <- setdiff(ARMS, target)
  C  <- model.matrix(as.formula(paste("~", other, "+", controls)), data = s)
  Dt <- qr.resid(qr(C), s[[target]])
  ## Check: the FWL formula reproduces the lm coefficient for the exam score
  b_lm <- coef(lm(as.formula(paste("Part3Tot ~", paste(ARMS, collapse = " + "), "+", controls)), data = s))[target]
  stopifnot(abs(sum(Dt * s$Part3Tot) / sum(Dt^2) - b_lm) < 1e-8)
  share <- rowsum(Dt^2, as.character(s$Class))[, 1] / sum(Dt^2)
  list(share = share, eff = 1 / sum(share^2), G = length(share))
}
lev <- lapply(SAMPLES, function(s) lapply(c(GPTBase = "GPTBase", GPTTutor = "GPTTutor"),
                                          function(a) partial_leverage(s, a)))
lev_by_arm <- function(nm, a) {                  # leverage shares summed by arm of the classroom
  cls <- design[[nm]]$classes; sh <- lev[[nm]][[a]]$share
  tapply(sh[cls$Class], cls$arm, sum)
}
lev_no_other <- function(nm, a) {                # ... held by classrooms with no other arm for the teacher
  cls <- design[[nm]]$classes; sh <- lev[[nm]][[a]]$share
  sum(sh[cls$Class[cls$no_other_arm]])
}
top3 <- function(nm, a) sort(lev[[nm]][[a]]$share, decreasing = TRUE)[1:3]
for (nm in names(SAMPLES)) for (a in ARMS) {
  cat(sprintf("\nPartial leverage, %s coefficient, %s sample (G = %d)\n", ARM_LAB[a], nm, lev[[nm]][[a]]$G))
  cat("  share by arm of the classroom (%):\n"); print(round(100 * lev_by_arm(nm, a), 1))
  cat(sprintf("  share of the %d classrooms whose teacher has no classroom in another arm: %.1f%%\n",
              sum(design[[nm]]$classes$no_other_arm), 100 * lev_no_other(nm, a)))
  cat("  three highest-leverage classrooms (%):", paste(names(top3(nm, a)), collapse = ", "), "=",
      paste(round(100 * top3(nm, a), 1), collapse = ", "),
      sprintf("| together %.1f%%\n", 100 * sum(top3(nm, a))))
  cat(sprintf("  effective number of clusters: %.1f of %d\n", lev[[nm]][[a]]$eff, lev[[nm]][[a]]$G))
}
## Leverage of the GPT Base classrooms that have a control classroom of the same teacher
bwc <- cm$Class[cm$arm == "GPT Base" & cm$has_control]
cat(sprintf("\nMain sample: %d GPT Base classrooms share a teacher with a control classroom (%s); their leverage for the GPT Base coefficient: %.1f%%\n",
            length(bwc), paste(bwc, collapse = ", "), 100 * sum(lev$main$GPTBase$share[bwc])))
cat("Leverage for the GPT Base coefficient in the honors sample of the regular/honors pairs (%):\n")
pair_cls <- ch$Class[ch$teacher %in% hon_sb$teacher[hon_sb$arm == "Control"]]
print(round(100 * lev$honors$GPTBase$share[pair_cls], 1))
cat(sprintf("  together %.1f%%\n", 100 * sum(lev$honors$GPTBase$share[pair_cls])))

## ---- (c) Baseline coefficients under different inference procedures ------------------------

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

#' Cluster jackknife (CR3): re-estimate dropping one classroom (or teacher) at a time.
#' @return matrix of the two arm coefficients, one row per dropped unit.
jackknife <- function(yname, drop_var = "Class") {
  f   <- as.formula(paste(yname, "~", BASE_RHS))
  ids <- unique(as.character(d[[drop_var]]))
  est <- t(sapply(ids, function(g) coef(lm(f, data = d[as.character(d[[drop_var]]) != g, ]))[ARMS]))
  est
}

## Rule of thumb for the minimum detectable effect at 5% size and 80% power:
## (z_0.975 + z_0.80) standard errors, with the standard error implied by the
## half-width of the bootstrap interval (half-width / z_0.975).
MDE_FACTOR <- (qnorm(0.975) + qnorm(0.80)) / qnorm(0.975)

inference <- list(); loo <- list(); lot <- list()
for (y in names(OUTS)) {
  fit <- lm(as.formula(paste(y, "~", BASE_RHS)), data = d)
  b   <- coef(fit)[ARMS]
  se1 <- sqrt(diag(vcovCL(fit, cluster = d$Class)))[ARMS]
  loo[[y]] <- jackknife(y)                                    # G x 2
  lot[[y]] <- jackknife(y, "teacher")
  se3 <- sqrt((G - 1) / G * colSums(sweep(loo[[y]], 2, b)^2))   # centred on the full-sample estimate
  for (a in ARMS) {
    ri <- ri_test(d, y, target = ARM_LAB[a])
    stopifnot(abs(ri$est - b[a]) < 1e-8)                      # FWL reproduces the lm estimate
    wb <- wild_coef(fit, d, a)
    ci <- wild_ci(fit, d, a)
    stopifnot(ci$p0 == wb$p)                                  # same test, same seed
    inference[[paste(y, a)]] <- c(
      est      = unname(b[a]),
      se_cr1   = unname(se1[a]),
      t_cr1    = unname(b[a] / se1[a]),
      p_paper  = unname(2 * pt(-abs(b[a] / se1[a]), df = df.residual(fit))),  # as in the paper
      p_tG     = unname(2 * pt(-abs(b[a] / se1[a]), df = G - 1)),
      se_cr3   = unname(se3[a]),
      p_cr3    = unname(2 * pt(-abs(b[a] / se3[a]), df = G - 1)),
      p_wild   = wb$p,
      ci_lo    = ci$lo,                     # wild bootstrap 95% interval (test inversion)
      ci_hi    = ci$hi,
      t_crit_wild = sqrt(wb$crit95),        # bootstrap 5% critical value for |t|
      p_ri     = ri$p,
      t_crit_ri   = ri$crit95,              # randomization 5% critical value for |t|
      placebo_rej = ri$reject_conv          # how often the conventional 5% test rejects under the null
    )
  }
}
inf_tab <- do.call(rbind, inference)
cat("\nBaseline coefficients under alternative inference procedures (N =", nrow(d), ", G =", G, "):\n")
print(round(inf_tab[, c("est", "se_cr1", "t_cr1", "p_tG", "p_wild", "ci_lo", "ci_hi", "p_ri", "se_cr3", "p_cr3")], 4))
cat("\nCritical values and placebo rejection rates:\n")
print(round(inf_tab[, c("p_paper", "t_crit_wild", "t_crit_ri", "placebo_rej")], 4))
cat("p_paper = CR1 p-value with the t(n-k) reference used in the paper's code; six decimals:\n")
print(round(inf_tab[, "p_paper"], 6))
cat("Conventional 5% critical value for |t|, t(G-1):", round(qt(0.975, G - 1), 3), "\n")
conv_ci <- cbind(lo = inf_tab[, "est"] - qt(0.975, G - 1) * inf_tab[, "se_cr1"],
                 hi = inf_tab[, "est"] + qt(0.975, G - 1) * inf_tab[, "se_cr1"])
cat("Conventional 95% intervals (CR1 standard error, t(G-1)):\n"); print(round(conv_ci, 4))
cat("placebo_rej = share of placebo re-assignments in which the conventional 5% test rejects\n")
cat("Ratio of jackknife to CR1 standard error:\n"); print(round(inf_tab[, "se_cr3"] / inf_tab[, "se_cr1"], 2))

## What the bootstrap intervals rule out, in units of the control mean
ctrl_mean <- sapply(names(OUTS), function(y) mean(df[[y]][df$arm == "Control"]))
cat("\nControl means (main sample):\n"); print(round(ctrl_mean, 3))
bound <- t(sapply(rownames(inf_tab), function(r) {
  y <- strsplit(r, " ")[[1]][1]; x <- inf_tab[r, ]
  hw <- (x["ci_hi"] - x["ci_lo"]) / 2
  c(est_pct = 100 * x["est"] / ctrl_mean[y], lo_pct = 100 * x["ci_lo"] / ctrl_mean[y],
    hi_pct = 100 * x["ci_hi"] / ctrl_mean[y], half_width = hw, mde80 = MDE_FACTOR * hw,
    mde80_pct = 100 * MDE_FACTOR * hw / ctrl_mean[y])
}))
colnames(bound) <- c("est_pct", "lo_pct", "hi_pct", "half_width", "mde80", "mde80_pct")
cat("Estimate and wild bootstrap 95% interval in % of the control mean; half-width of the interval;\n",
    "rule-of-thumb minimum detectable effect (80% power) = ", round(MDE_FACTOR, 3), " x half-width:\n", sep = "")
print(round(bound[grep("Part", rownames(bound)), ], 3))

## ---- (d) Leave-one-out estimates --------------------------------------------------------------
cat("\nLeave-one-classroom-out range of the estimates:\n")
loo_range <- lapply(loo, function(m) apply(m, 2, range)); print(lapply(loo_range, round, 4))
cat("Leave-one-teacher-out range of the estimates:\n")
lot_range <- lapply(lot, function(m) apply(m, 2, range)); print(lapply(lot_range, round, 4))
infl <- loo$Part3Tot[order(loo$Part3Tot[, "GPTBase"]), "GPTBase"]
cat("Most influential classrooms for the GPT Base exam effect (estimate when dropped):\n")
print(round(c(head(infl, 3), tail(infl, 3)), 4))
single_cls <- cm$Class[cm$single]
cat("GPT Base exam estimate when a single-teacher classroom is dropped: range",
    paste(formatC(range(loo$Part3Tot[single_cls, "GPTBase"]), format = "f", digits = 4), collapse = " to "), "\n")

## ---- (e) The GPT Base exam effect under alternative specifications --------------------------
## Each row re-estimates the effect of GPT Base on the exam score and reports the
## conventional, wild-bootstrap and randomization p-values for that specification.
## Rows 1-7 compare GPT Base with control classrooms directly (classrooms of the
## same teacher, or all classrooms when teacher effects are dropped). The last
## row is a diagnostic: with teacher-by-grade effects no cell contains both a
## GPT Base and a control classroom, so the contrast is identified only through
## cells that pair each of them with GPT Tutor.
no_teacher <- "gpa_prev + Session + Grader + Year"
pair       <- d[d$arm != "GPT Tutor", ]                 # GPT Base and control classrooms only
sens_specs <- list(
  "Baseline (paper's specification)"          = list(data = d,    controls = CONTROLS),
  "No teacher effects"                        = list(data = d,    controls = no_teacher),
  "Grade $\\times$ session effects added"     = list(data = d,    controls = paste(CONTROLS, "+ Year:Session")),
  "GPT Base and control classrooms only"      = list(data = pair, controls = CONTROLS),
  "\\quad without teacher effects"            = list(data = pair, controls = no_teacher),
  "Honors classrooms included"                = list(data = dh,   controls = CONTROLS),
  "\\quad with an honors indicator"           = list(data = dh,   controls = paste(CONTROLS, "+ Honors")),
  "Teacher $\\times$ grade effects"           = list(data = d,    controls = "gpa_prev + teacher:Year + Session + Grader")
)
N_DIRECT <- 7                                    # rows that identify the contrast directly
sens <- lapply(sens_specs, function(s) {
  trt <- if (any(s$data$arm == "GPT Tutor")) "GPTBase + GPTTutor" else "GPTBase"
  fit <- lm(as.formula(paste("Part3Tot ~", trt, "+", s$controls)), data = s$data)
  tab <- cl_table(fit, s$data, keep = "GPTBase")
  ri  <- ri_test(s$data, "Part3Tot", s$controls, target = "GPT Base")
  stopifnot(abs(ri$est - tab$est) < 1e-8)
  c(est = tab$est, se = tab$se, p_tG = tab$p, p_wild = wild_coef(fit, s$data, "GPTBase")$p,
    p_ri = ri$p, N = nobs(fit), G = attr(tab, "G"),
    honors_coef = if ("Honors" %in% names(coef(fit))) unname(coef(fit)["Honors"]) else NA)
})
sens_tab <- do.call(rbind, sens)
stopifnot(abs(sens_tab[1, "est"] - inf_tab["Part3Tot GPTBase", "est"]) < 1e-12,
          sens_tab[1, "p_wild"] == inf_tab["Part3Tot GPTBase", "p_wild"])
cat("\nThe GPT Base exam effect under alternative specifications:\n"); print(round(sens_tab, 4))
direct <- sens_tab[seq_len(N_DIRECT), ]
cat("Range over the", N_DIRECT, "specifications that compare GPT Base with control directly:",
    sprintf("%.3f (%s) to %.3f (%s)\n", min(direct[, "est"]), rownames(direct)[which.min(direct[, "est"])],
            max(direct[, "est"]), rownames(direct)[which.max(direct[, "est"])]))
cat("In % of the control mean:", paste(round(100 * range(direct[, "est"]) / ctrl_mean["Part3Tot"], 1), collapse = " to "), "\n")

## ---- (f) The practice-exam gap -------------------------------------------------------------
## Stacking practice and exam scores with student-by-session fixed effects and
## interacting a practice indicator with every regressor is numerically the same as
## regressing (practice - exam) on the regressors. The baseline version is in
## the inference table above. Here: the test that the two tools inflate practice
## performance equally, and a version with session effects only, which keeps the
## observations with missing controls.
gap_specs <- list(
  "Baseline controls" = list(rhs = BASE_RHS, data = d),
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
## The gap coefficients equal the practice coefficients minus the exam coefficients
stopifnot(max(abs(gap[[1]]$tab$est - (inf_tab[paste("Part2Tot", ARMS), "est"] - inf_tab[paste("Part3Tot", ARMS), "est"]))) < 1e-10,
          max(abs(gap[[1]]$tab$est - inf_tab[paste("gap", ARMS), "est"])) < 1e-12)
for (nm in names(gap)) {
  cat("\nGap regression:", nm, " N =", gap[[nm]]$N, "\n"); print(round(gap[[nm]]$tab, 4))
  cat("  GPT Base = GPT Tutor: p =", signif(gap[[nm]]$diff_p, 3), "| wild p =", round(gap[[nm]]$diff_wild_p, 4), "\n")
}
cat("Control mean of the gap:", round(ctrl_mean["gap"], 3), "\n")

## ---- Tables ------------------------------------------------------------------------------------

## Table: design (teacher-by-arm structure and leverage), main sample and with honors
pct  <- function(x) formatC(100 * x, format = "f", digits = 1)
six  <- function(f) paste(c(f("main"), f("honors")), collapse = " & ")
span <- function(f) paste0("\\multicolumn{3}{c}{", f("main"), "} & \\multicolumn{3}{c}{", f("honors"), "}")
lines <- c(
  "\\begin{tabular}{lcccccc}",
  "\\toprule",
  " & \\multicolumn{3}{c}{Main sample} & \\multicolumn{3}{c}{With honors classrooms} \\\\",
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
  " & Control & Base & Tutor & Control & Base & Tutor \\\\",
  "\\midrule",
  "\\multicolumn{7}{l}{\\emph{Panel A: number of classrooms}} \\\\",
  paste0("Classrooms & ", six(function(nm) paste(design[[nm]]$counts["classrooms", ], collapse = " & ")), " \\\\"),
  paste0("Teacher has no classroom in another arm & ",
         six(function(nm) paste(design[[nm]]$counts["no_other_arm", ], collapse = " & ")), " \\\\"),
  paste0("Teachers with GPT Base and control classrooms & ",
         span(function(nm) paste(design[[nm]]$both, "of", design[[nm]]$teachers)), " \\\\"),
  "\\addlinespace",
  "\\multicolumn{7}{l}{\\emph{Panel B: partial leverage for the GPT Base coefficient}} \\\\",
  paste0("Leverage share by arm of the classroom (\\%) & ",
         six(function(nm) paste(pct(lev_by_arm(nm, "GPTBase")), collapse = " & ")), " \\\\"),
  paste0("Leverage share, teacher has no other arm (\\%) & ",
         span(function(nm) pct(lev_no_other(nm, "GPTBase"))), " \\\\"),
  paste0("Leverage share, three largest classrooms (\\%) & ",
         span(function(nm) pct(sum(top3(nm, "GPTBase")))), " \\\\"),
  paste0("Effective number of clusters & ",
         span(function(nm) paste(pct(lev[[nm]]$GPTBase$eff / 100), "of", lev[[nm]]$GPTBase$G)), " \\\\"),
  "\\addlinespace",
  "\\multicolumn{7}{l}{\\emph{Panel C: partial leverage for the GPT Tutor coefficient}} \\\\",
  paste0("Effective number of clusters & ",
         span(function(nm) paste(pct(lev[[nm]]$GPTTutor$eff / 100), "of", lev[[nm]]$GPTTutor$G)), " \\\\"),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_design")

## Table: baseline coefficients under the inference procedures
irow <- function(y, a) {
  x <- inf_tab[paste(y, a), ]
  paste0("\\quad ", ARM_LAB[a], " & ", neg(fmt(x["est"])), " & ", fmt(x["se_cr1"]), " & ", fmt(x["se_cr3"]), " & ",
         fmtp(x["p_tG"]), " & ", fmtp(x["p_wild"]), " & ", fmtp(x["p_ri"]), " & ", fmtp(x["p_cr3"]), " & ",
         fmt_ci(x["ci_lo"], x["ci_hi"]), " \\\\")
}
lines <- c(
  "\\begin{tabular}{lcccccccc}",
  "\\toprule",
  " & & \\multicolumn{2}{c}{Standard error} & \\multicolumn{4}{c}{$p$-value} & Wild bootstrap \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-8}",
  " & Estimate & CR1 & Jackknife & CR1 & Wild & Random. & Jackknife & 95\\% interval \\\\",
  "\\midrule",
  unlist(lapply(names(OUTS), function(y) c(
    sprintf("\\multicolumn{9}{l}{\\emph{%s} (control mean %s)} \\\\", OUTS[y], neg(fmt(ctrl_mean[y]))),
    irow(y, "GPTBase"), irow(y, "GPTTutor")))),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_inference")

## Table: the GPT Base exam effect under alternative specifications
srow <- function(r) {
  x <- sens_tab[r, ]
  paste0(r, " & ", neg(fmt(x["est"])), " & ", fmt(x["se"]), " & ", fmtp(x["p_tG"]), " & ",
         fmtp(x["p_wild"]), " & ", fmtp(x["p_ri"]), " & ", fmt_n(x["N"]), " & ", x["G"], " \\\\")
}
rn <- rownames(sens_tab)
lines <- c(
  "\\begin{tabular}{lccccccc}",
  "\\toprule",
  " & & & \\multicolumn{3}{c}{$p$-value} & & \\\\",
  "\\cmidrule(lr){4-6}",
  " & Estimate & SE & CR1 & Wild & Random. & Obs. & $G$ \\\\",
  "\\midrule",
  "\\multicolumn{8}{l}{\\emph{GPT Base compared with control classrooms directly}} \\\\",
  sapply(rn[seq_len(N_DIRECT)], srow),
  "\\addlinespace",
  "\\multicolumn{8}{l}{\\emph{Diagnostic: comparisons within teacher and grade only}} \\\\",
  sapply(rn[-seq_len(N_DIRECT)], srow),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_sensitivity")

## ---- Figure: leave-one-classroom-out exam estimates against partial leverage ---------------------
## One point per classroom: horizontal position = the classroom's partial
## leverage for the coefficient, vertical position = the estimate when that
## classroom is dropped. Colour and shape give the arm of the classroom; open
## symbols mark classrooms whose teacher has no other classroom in the main
## sample. The horizontal axis is on a square-root scale, which separates the
## many classrooms with little leverage. Both panels share both scales.
full <- inf_tab[c("Part3Tot GPTBase", "Part3Tot GPTTutor"), "est"]
key_of <- c("Control" = "control", "GPT Base" = "base", "GPT Tutor" = "tutor")
colk   <- c(control = unname(COL["muted"]), base = unname(COL["base"]), tutor = unname(COL["tutor"]))
ylim   <- range(c(loo$Part3Tot, 0)) + c(-0.006, 0.008)
xticks <- c(0, 0.25, 1, 2, 4, 6, 8, 10)                     # leverage share in %
stopifnot(100 * max(sapply(lev$main, function(l) max(l$share))) < 11)
lab_pos <- list(GPTBase  = c("10H" = 1, "9N" = 3, "11Y" = 3),   # side of the point for each label
                GPTTutor = c("9R" = 1, "10N" = 4, "10S" = 3))
pdf(file.path(FIG_DIR, "fig_leaveout.pdf"), width = 7.2, height = 3.2)
par(mfrow = c(1, 2), mar = c(3.6, 3.9, 2.2, 0.6), mgp = c(2.3, 0.6, 0), tcl = -0.25,
    cex.axis = 0.8, cex.lab = 0.85, family = "sans")
for (i in 1:2) {
  a   <- ARMS[i]
  sh  <- 100 * lev$main[[a]]$share[cm$Class]
  est <- loo$Part3Tot[cm$Class, a]
  k   <- key_of[as.character(cm$arm)]
  plot(NA, xlim = sqrt(c(0, 11)), ylim = ylim, xaxt = "n", yaxt = "n", bty = "n",
       xlab = "Leverage share (%, square-root scale)",
       ylab = "Estimate without the classroom")
  abline(h = pretty(ylim), col = COL["grid"], lwd = 0.8)
  abline(h = 0, col = COL["ink"], lwd = 1)
  abline(h = full[i], col = COL["ink"], lwd = 1, lty = 2)
  axis(1, at = sqrt(xticks), labels = xticks, col = NA, col.ticks = COL["muted"])
  axis(2, las = 1, col = NA, col.ticks = COL["muted"])
  filled <- !cm$single
  points(sqrt(sh[filled]), est[filled], pch = PCH[k[filled]], col = adjustcolor(colk[k[filled]], 0.8), cex = 0.95)
  points(sqrt(sh[!filled]), est[!filled], pch = PCH_OPEN[k[!filled]], col = colk[k[!filled]], cex = 1.2, lwd = 1.3)
  ## label the three classrooms with the highest leverage for this coefficient
  lab <- names(top3("main", a))
  stopifnot(setequal(lab, names(lab_pos[[a]])))
  m <- match(lab, cm$Class)
  text(sqrt(sh[m]), est[m], lab, pos = lab_pos[[a]][lab], offset = 0.4, cex = 0.7, col = COL["ink"], xpd = NA)
  title(main = paste0(LETTERS[i], ". ", ARM_LAB[a], " coefficient"), adj = 0, cex.main = 0.95,
        font.main = 1, col.main = COL["ink"])
  if (i == 2)
    legend("bottomleft", inset = c(0.02, 0.02), bty = "n", cex = 0.78, text.col = COL["ink"],
           title = "Arm of the dropped classroom", title.adj = 0,
           legend = c("Control", "GPT Base", "GPT Tutor", "open symbol: teacher's only classroom",
                      "dashed line: full-sample estimate"),
           pch = c(PCH[c("control", "base", "tutor")], PCH_OPEN["base"], NA),
           lty = c(NA, NA, NA, NA, 2), col = c(colk[c("control", "base", "tutor")], colk["base"], COL["ink"]),
           pt.cex = c(0.95, 0.95, 0.95, 1.2, 1), pt.lwd = c(1, 1, 1, 1.3, 1))
}
invisible(dev.off())

save_results(list(design = design, honors_classrooms = hon, p_hyper = p_hyper, leverage = lev,
                  inf_tab = inf_tab, bound = bound, ctrl_mean = ctrl_mean, loo = loo, lot = lot,
                  loo_range = loo_range, lot_range = lot_range, sens_tab = sens_tab, gap = gap,
                  G = G), "inference")
