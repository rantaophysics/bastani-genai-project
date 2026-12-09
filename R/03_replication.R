## =============================================================================
## 03_replication.R -- replicate Table 1 of Bastani et al. (2025) and check how
##                     the estimates respond to the specification
##
## Baseline (the paper's Eq. 1):
##   y_ics = b1 GPTBase_c + b2 GPTTutor_c + g gpa_i
##           + teacher FE + session FE + grader FE + grade FE + e_ics
## with standard errors clustered by classroom.
##
## Input : data/final_data.csv
## Output: output/tables/tab_replication.tex
##         output/logs/replication.rds
## =============================================================================

source(file.path("R", "00_setup.R"))
df <- load_sample()
G  <- length(unique(df$Class))

## Published point estimates (PNAS, Table 1) for comparison
PUBLISHED <- list(Part2Tot = c(GPTBase = 0.137, GPTTutor = 0.361),
                  Part3Tot = c(GPTBase = -0.054, GPTTutor = -0.004))

## ---- Specifications ---------------------------------------------------------------
is_noncomp <- paste(df$Class, df$Session) %in% paste(NONCOMPLIERS$Class, NONCOMPLIERS$Session)
specs <- list(
  baseline   = list(label = "Baseline",          rhs = BASE_RHS, data = df),
  no_teacher = list(label = "No teacher FE",
                    rhs = "GPTBase + GPTTutor + gpa_prev + Session + Grader + Year", data = df),
  grade_sess = list(label = "Grade $\\times$ session FE",
                    rhs = paste(BASE_RHS, "+ Year:Session"), data = df),
  compliers  = list(label = "Excl. non-compliers", rhs = BASE_RHS, data = df[!is_noncomp, ]),
  honors     = list(label = "Incl. honors",        rhs = BASE_RHS, data = load_sample(TRUE))
)

run_spec <- function(y, spec) {
  fit <- lm(as.formula(paste(y, "~", spec$rhs)), data = spec$data)
  tab <- cl_table(fit, spec$data, keep = c("GPTBase", "GPTTutor", "gpa_prev"))
  wp  <- sapply(c("GPTBase", "GPTTutor"), function(v) wild_coef(fit, spec$data, v)$p)
  list(tab = tab, wild_p = wp, N = nobs(fit), G = attr(tab, "G"),
       r2 = summary(fit)$r.squared)
}
res <- lapply(c(Part2Tot = "Part2Tot", Part3Tot = "Part3Tot"),
              function(y) lapply(specs, function(s) run_spec(y, s)))

## ---- Console report -----------------------------------------------------------------
for (y in names(res)) {
  cat("\n=====", y, "=====\n")
  for (s in names(specs)) {
    r <- res[[y]][[s]]
    cat(sprintf("%-12s N=%d G=%d  Base %.4f (%.4f) p=%.4f wild p=%.4f | Tutor %.4f (%.4f) p=%.4f wild p=%.4f\n",
                s, r$N, r$G, r$tab["GPTBase", "est"], r$tab["GPTBase", "se"], r$tab["GPTBase", "p"],
                r$wild_p["GPTBase"], r$tab["GPTTutor", "est"], r$tab["GPTTutor", "se"],
                r$tab["GPTTutor", "p"], r$wild_p["GPTTutor"]))
  }
}
ctrl_mean <- sapply(c("Part2Tot", "Part3Tot"), function(y) mean(df[[y]][df$arm == "Control"]))
pct <- sapply(c("Part2Tot", "Part3Tot"), function(y)
  100 * res[[y]]$baseline$tab[c("GPTBase", "GPTTutor"), "est"] / ctrl_mean[y])
rownames(pct) <- c("GPTBase", "GPTTutor")
cat("\nControl means:\n"); print(round(ctrl_mean, 3))
cat("Baseline effects in % of control mean:\n"); print(round(pct, 1))

## Check against the published estimates (to three decimals)
for (y in names(PUBLISHED)) {
  mine <- round(res[[y]]$baseline$tab[c("GPTBase", "GPTTutor"), "est"], 3)
  stopifnot(all(abs(mine - PUBLISHED[[y]]) < 1e-9))
}
cat("\nBaseline estimates match the published Table 1 to three decimals.\n")

## ---- LaTeX table ------------------------------------------------------------------
panel <- function(y, title, ctrl) {
  cells <- lapply(specs_names <- names(specs), function(s) {
    r <- res[[y]][[s]]
    b <- est_se(r$tab["GPTBase", "est"], r$tab["GPTBase", "se"], r$tab["GPTBase", "p"])
    t <- est_se(r$tab["GPTTutor", "est"], r$tab["GPTTutor", "se"], r$tab["GPTTutor", "p"])
    c(b$est, b$se, paste0("[", fmtp(r$wild_p["GPTBase"]), "]"),
      t$est, t$se, paste0("[", fmtp(r$wild_p["GPTTutor"]), "]"),
      fmt_n(r$N), r$G)
  })
  m <- do.call(cbind, cells)
  labs <- c("GPT Base", "", "", "GPT Tutor", "", "", "Observations", "Classrooms")
  c(sprintf("\\multicolumn{6}{l}{\\emph{%s} (control mean %s)} \\\\", title, fmt(ctrl)),
    paste0(labs, " & ", apply(m, 1, paste, collapse = " & "), " \\\\"))
}
lines <- c(
  "\\begin{tabular}{lccccc}",
  "\\toprule",
  " & (1) & (2) & (3) & (4) & (5) \\\\",
  paste0(" & ", paste(sapply(specs, `[[`, "label"), collapse = " & "), " \\\\"),
  "\\midrule",
  panel("Part2Tot", "Panel A: practice score, Part 2", ctrl_mean["Part2Tot"]),
  "\\addlinespace",
  panel("Part3Tot", "Panel B: exam score, Part 3", ctrl_mean["Part3Tot"]),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_replication")
save_results(list(res = res, ctrl_mean = ctrl_mean, pct = pct, G = G), "replication")
