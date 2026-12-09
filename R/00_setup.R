## =============================================================================
## 00_setup.R -- shared settings and helper functions
##
## Sourced by every analysis script. Defines paths, loads packages, builds the
## analysis sample, and provides the inference helpers (cluster-robust tests,
## wild cluster bootstrap, table writers) used throughout the project.
##
## Nothing in this file writes output; it only defines objects.
## =============================================================================

suppressPackageStartupMessages({
  library(sandwich)   # cluster-robust covariance matrices
  library(lmtest)     # coeftest()
  library(quantreg)   # quantile regression
})

## ---- Paths (all relative to the repository root) ---------------------------
DATA_FILE <- file.path("data", "final_data.csv")
TAB_DIR   <- file.path("output", "tables")
FIG_DIR   <- file.path("output", "figures")
LOG_DIR   <- file.path("output", "logs")
for (d in c(TAB_DIR, FIG_DIR, LOG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## ---- Global constants -------------------------------------------------------
SEED    <- 5200      # one seed for every simulation-based procedure
B_WILD  <- 9999      # wild cluster bootstrap replications
B_RI    <- 4999      # randomization-inference permutations
B_QR    <- 999       # cluster-bootstrap replications for quantile regression

## Baseline right-hand side: Eq. (1) of Bastani et al. (2025)
CONTROLS <- "gpa_prev + teacher + Session + Grader + Year"
BASE_RHS <- paste("GPTBase + GPTTutor +", CONTROLS)

## Figure colours (validated as colour-blind safe); shapes carry the same
## identity so no figure relies on colour alone.
COL <- c(base = "#d2622a", tutor = "#2a78d6", ink = "#222222", muted = "#8a8a8a",
         grid = "#e6e6e6")
PCH <- c(base = 16, tutor = 17)

## Class-sessions that teachers/staff reported as non-compliant (from the
## authors' main_analysis.R); used only in robustness checks. Classes 10A and
## 10B are honors classes, so only three of the five are in the main sample.
NONCOMPLIERS <- data.frame(
  Class   = c("11S", "11S", "10A", "9J", "10B"),
  Session = c(2, 4, 2, 1, 3)
)

## ---- Data -------------------------------------------------------------------

#' Load the analysis sample.
#'
#' Follows the paper: honors classrooms are excluded (they were not populated
#' randomly). Adds factor versions of the fixed-effect variables, an arm label,
#' the practice-minus-exam gap, and prior-GPA terciles.
#'
#' @param include_honors keep honors classrooms (robustness only).
#' @return data.frame with one row per student x session.
load_sample <- function(include_honors = FALSE) {
  if (!file.exists(DATA_FILE)) {
    stop("data/final_data.csv not found. Run R/01_get_data.R first.")
  }
  df <- read.csv(DATA_FILE, check.names = FALSE, encoding = "UTF-8")
  names(df)[names(df) == "Student ID"]    <- "student"
  names(df)[names(df) == "Treatment arm"] <- "arm_raw"
  if (!include_honors) df <- df[df$Honors == 0, ]

  arm_labels <- c(control = "Control", vanilla = "GPT Base", augmented = "GPT Tutor")
  df$arm       <- factor(arm_labels[df$arm_raw], levels = arm_labels)
  df$session_n <- as.integer(df$Session)          # numeric copy, 1-4
  df$grade     <- df$Year                         # numeric copy, 9-11
  df$teacher   <- factor(df$teacher)
  df$Session   <- factor(df$Session)
  df$Year      <- factor(df$Year)
  df$Grader    <- factor(df$Grader)
  df$gap       <- df$Part2Tot - df$Part3Tot       # assisted minus unassisted score

  ## Prior-GPA terciles, cut at the student level so each student counts once
  stu  <- df[!duplicated(df$student), ]
  cuts <- quantile(stu$gpa_prev, c(1 / 3, 2 / 3), na.rm = TRUE)
  df$gpa_terc <- cut(df$gpa_prev, c(-Inf, cuts, Inf), labels = c("Low", "Middle", "High"))
  attr(df, "gpa_cuts") <- cuts
  df
}

## ---- Cluster-robust inference -----------------------------------------------

#' Coefficient table with classroom-clustered (CR1) standard errors.
#'
#' p-values use a t distribution with G - 1 degrees of freedom (G = number of
#' clusters), the conventional small-sample reference for clustered data.
#'
#' @param fit  an lm object.
#' @param data the data used to fit it (must contain the cluster variable).
#' @param keep character vector of coefficient names to return (NULL = all).
cl_table <- function(fit, data, keep = NULL, cluster = "Class") {
  cl  <- data[rownames(model.frame(fit)), cluster]
  G   <- length(unique(cl))
  V   <- vcovCL(fit, cluster = cl)
  b   <- coef(fit)
  ok  <- !is.na(b)
  se  <- sqrt(diag(V))[names(b)[ok]]
  out <- data.frame(est = b[ok], se = se, t = b[ok] / se)
  out$p  <- 2 * pt(-abs(out$t), df = G - 1)
  out$lo <- out$est - qt(0.975, G - 1) * out$se
  out$hi <- out$est + qt(0.975, G - 1) * out$se
  attr(out, "G") <- G
  attr(out, "N") <- nobs(fit)
  if (!is.null(keep)) out <- out[keep, , drop = FALSE]
  out
}

#' Cluster-robust Wald test of H0: R b = 0, reported as F(q, G - 1).
cl_wald <- function(fit, data, R, cluster = "Class") {
  cl <- data[rownames(model.frame(fit)), cluster]
  G  <- length(unique(cl))
  b  <- coef(fit); b <- b[!is.na(b)]
  V  <- vcovCL(fit, cluster = cl)[names(b), names(b)]
  Rb <- R %*% b
  q  <- nrow(R)
  Fs <- as.numeric(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb) / q
  c(F = Fs, q = q, df2 = G - 1, p = pf(Fs, q, G - 1, lower.tail = FALSE))
}

#' Restriction matrix for "these coefficients are all equal".
equal_R <- function(coef_names, which) {
  R <- matrix(0, length(which) - 1, length(coef_names), dimnames = list(NULL, coef_names))
  for (i in seq_len(length(which) - 1)) { R[i, which[1]] <- 1; R[i, which[i + 1]] <- -1 }
  R
}

#' Wild cluster bootstrap Wald test with the null imposed (WCR, Rademacher).
#'
#' Tests H0: R b = 0 in y = X b + u with errors clustered by `cluster`
#' (Cameron, Gelbach and Miller 2008). The restricted model is supplied through
#' its design matrix `Xr`, whose column space must be the subspace of X that
#' satisfies the null (e.g. X without column j for H0: b_j = 0).
#'
#' Because bootstrap errors are sign flips of restricted residuals by cluster,
#' every bootstrap statistic is a function of G x G (or q x G) summaries, so the
#' procedure never re-estimates the regression and B = 9,999 takes seconds.
#'
#' @return list(stat = cluster-robust Wald/q, p = bootstrap p-value,
#'   crit95 = bootstrap 5% critical value of the statistic, B, G).
wild_wald <- function(y, X, Xr, R, cluster, B = B_WILD, seed = SEED) {
  cluster <- as.integer(factor(cluster))
  G <- max(cluster); n <- nrow(X); k <- ncol(X); q <- nrow(R)
  XtXi <- chol2inv(chol(crossprod(X)))
  A    <- XtXi %*% t(X)                     # k x n : b = A y
  RA   <- R %*% A                           # q x n : R b = RA y
  cfac <- (G / (G - 1)) * ((n - 1) / (n - k))   # CR1 small-sample factor

  wald <- function(Rb, Z) {                 # Z = q x G matrix of cluster scores
    as.numeric(t(Rb) %*% solve(cfac * tcrossprod(Z), Rb)) / q
  }

  ## Observed statistic
  e_hat  <- y - X %*% (A %*% y)
  Z_obs  <- sapply(seq_len(G), function(g) RA[, cluster == g, drop = FALSE] %*% e_hat[cluster == g])
  Z_obs  <- matrix(Z_obs, nrow = q)
  stat   <- wald(RA %*% y, Z_obs)

  ## Restricted residuals; M u^(h) = residual-maker applied to cluster h's residuals
  u_r <- as.numeric(y - Xr %*% solve(crossprod(Xr), crossprod(Xr, y)))
  U   <- matrix(0, n, G); U[cbind(seq_len(n), cluster)] <- u_r   # column h = u^(h)
  MU  <- U - X %*% (A %*% U)                                      # n x G
  L   <- RA %*% U                                                 # q x G : R b* = L w
  Tarr <- array(0, c(q, G, G))                                    # Z*[, g] = Tarr[, g, ] w
  for (g in seq_len(G)) {
    idx <- cluster == g
    Tarr[, g, ] <- RA[, idx, drop = FALSE] %*% MU[idx, , drop = FALSE]
  }

  set.seed(seed)
  W <- matrix(sample(c(-1, 1), G * B, replace = TRUE), G, B)
  stat_b <- numeric(B)
  if (q == 1) {                              # fully vectorised scalar case
    num <- as.numeric(L %*% W)
    Zb  <- matrix(Tarr, G, G) %*% W          # G x B
    stat_b <- num^2 / (cfac * colSums(Zb^2))
  } else {
    Tmat <- matrix(Tarr, q * G, G)
    for (b in seq_len(B)) {
      w  <- W[, b]
      Zb <- matrix(Tmat %*% w, q, G)
      stat_b[b] <- wald(L %*% w, Zb)
    }
  }
  list(stat = stat, p = mean(stat_b >= stat), crit95 = unname(quantile(stat_b, 0.95)), B = B, G = G)
}

#' Convenience wrapper: wild bootstrap p-value for a single coefficient of an lm.
wild_coef <- function(fit, data, name, cluster = "Class", ...) {
  mf <- model.frame(fit)
  X  <- model.matrix(fit)
  X  <- X[, !is.na(coef(fit)), drop = FALSE]
  j  <- match(name, colnames(X))
  R  <- matrix(0, 1, ncol(X)); R[1, j] <- 1
  out <- wild_wald(model.response(mf), X, X[, -j, drop = FALSE], R,
                   data[rownames(mf), cluster], ...)
  ## Check: the observed statistic must equal the squared cluster-robust t from lm
  t_lm <- coef(fit)[name] / sqrt(vcovCL(fit, cluster = data[rownames(mf), cluster])[name, name])
  stopifnot(abs(out$stat - t_lm^2) < 1e-6 * max(1, t_lm^2))
  out
}

## ---- Small formatting helpers for LaTeX tables -------------------------------
fmt  <- function(x, d = 3) {                    # fixed decimals; never prints "-0.000"
  s <- formatC(round(x, d), format = "f", digits = d)
  sub("^-(0\\.0+)$", "\\1", s)
}
fmtp <- function(p) ifelse(p < 0.001, "$<$0.001", formatC(p, format = "f", digits = 3))
fmt_n <- function(x) formatC(x, format = "d", big.mark = "{,}")
## Tables report standard errors and, where computed, wild-bootstrap p-values.
## They deliberately carry no significance stars: conventional clustered t-tests
## over-reject in this design (see R/06_inference.R), so stars would mislead.
est_se <- function(est, se, d = 3) {
  list(est = gsub("-", "$-$", fmt(est, d)), se = paste0("(", fmt(se, d), ")"))
}
neg <- function(s) gsub("-", "$-$", s, fixed = TRUE)

#' Write a LaTeX tabular fragment (a character vector of lines) to output/tables.
write_tex <- function(lines, name) {
  path <- file.path(TAB_DIR, paste0(name, ".tex"))
  writeLines(lines, path)
  invisible(path)
}

#' Save key numbers as a named list, so the report can be checked against them.
save_results <- function(x, name) saveRDS(x, file.path(LOG_DIR, paste0(name, ".rds")))
