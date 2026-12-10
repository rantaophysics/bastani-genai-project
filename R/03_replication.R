## =============================================================================
## 03_replication.R -- replicate Table 1 of Bastani et al. (2025) and record how
##                     all four coefficients respond to the specification
##
## Baseline (the paper's Eq. 1):
##   y_ics = b1 GPTBase_c + b2 GPTTutor_c + g gpa_i
##           + teacher FE + session FE + grader FE + grade FE + e_ics
## with standard errors clustered by classroom.
##
## The script stops if the baseline estimates do not match the published ones.
## It writes no table: the baseline estimates are tabulated, with every
## inference procedure, by 06_inference.R (report Table 3), and the
## specification checks for the GPT Base exam effect are in report Table 3.
## The log of this script is the source of the sentences in the report about
## the practice effects and the GPT Tutor exam effect across specifications and
## about the non-compliant classroom-sessions.
##
## Input : data/final_data.csv
## Output: output/logs/03_replication.log (console output, via run_all.R)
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

## ---- Range of each coefficient across the five specifications -------------------------
rng <- sapply(c(Part2Tot = "Part2Tot", Part3Tot = "Part3Tot"), function(y)
  sapply(c(GPTBase = "GPTBase", GPTTutor = "GPTTutor"), function(a) {
    e <- sapply(res[[y]], function(r) r$tab[a, "est"])
    sprintf("%.3f to %.3f", min(e), max(e))
  }))
cat("\nRange of the point estimates across the specifications above:\n"); print(rng)

## ---- Why excluding the non-compliant classroom-sessions cannot matter ---------------
## A teacher dummy absorbs the score level of a classroom whose teacher has no
## other classroom in the sample. Dropping some sessions of such a classroom
## can then change the pooled arm coefficients only through the other
## coefficients (GPA slope, session and grader effects).
cls <- unique(df[, c("Class", "teacher", "arm")])
nc  <- NONCOMPLIERS[NONCOMPLIERS$Class %in% cls$Class, ]
nc$arm <- as.character(cls$arm[match(nc$Class, cls$Class)])
nc$classrooms_of_teacher <- as.numeric(table(cls$teacher)[as.character(cls$teacher[match(nc$Class, cls$Class)])])
cat("\nNon-compliant classroom-sessions in the main sample:\n"); print(nc, row.names = FALSE)
cat("All of them in classrooms whose teacher has no other classroom in the main sample:",
    all(nc$classrooms_of_teacher == 1), "\n")
shift <- sapply(c("Part2Tot", "Part3Tot"), function(y)
  res[[y]]$compliers$tab[c("GPTBase", "GPTTutor"), "est"] - res[[y]]$baseline$tab[c("GPTBase", "GPTTutor"), "est"])
rownames(shift) <- c("GPTBase", "GPTTutor")
cat("Change in the estimates when they are dropped (max. absolute change",
    formatC(max(abs(shift)), format = "f", digits = 4), "):\n"); print(round(shift, 4))

save_results(list(res = res, ctrl_mean = ctrl_mean, pct = pct, G = G, range = rng,
                  noncompliers = nc, noncomplier_shift = shift), "replication")
