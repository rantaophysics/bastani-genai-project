## =============================================================================
## 02_descriptives.R -- sample sizes, descriptive statistics, balance, attendance
##
## Input : data/final_data.csv
## Output: output/tables/tab_descriptives.tex   (report Table 1)
##         output/logs/descriptives.rds
## =============================================================================

source(file.path("R", "00_setup.R"))
df  <- load_sample()
stu <- df[!duplicated(df$student), ]          # one row per student
arms <- levels(df$arm)

## ---- Sample sizes ------------------------------------------------------------
n_class <- tapply(df$Class, df$arm, function(x) length(unique(x)))
n_stu   <- table(stu$arm)
n_obs   <- table(df$arm)
cat("Observations:", nrow(df), "| students:", nrow(stu),
    "| classrooms:", length(unique(df$Class)), "\n")
print(rbind(classrooms = n_class, students = n_stu, observations = n_obs))
cat("\nObservations by session and arm:\n"); print(table(df$Session, df$arm))

## ---- Outcomes by arm -----------------------------------------------------------
mean_sd <- function(v, data) {
  m <- tapply(data[[v]], data$arm, mean, na.rm = TRUE)
  s <- tapply(data[[v]], data$arm, sd, na.rm = TRUE)
  list(m = m, s = s)
}
outcomes <- c(Part2Tot = "Practice score (Part 2)", Part3Tot = "Exam score (Part 3)")

## ---- Balance on pre-treatment covariates (student level) ------------------------
## p-value: joint F test that the two arm dummies are zero, clustered by classroom.
## The two ordinal survey items are labelled with the range of codes observed in
## the data, so the table shows their scale.
code_range <- function(v) paste0(min(stu[[v]], na.rm = TRUE), "--", max(stu[[v]], na.rm = TRUE))
stopifnot(all(stu$education_parent %% 1 == 0, na.rm = TRUE), all(stu$chatgpt_use %% 1 == 0, na.rm = TRUE))
covs <- c(gpa_prev = "Prior GPA (normalized)", female = "Female",
          private_tutorship = "Private tutoring",
          n_weekday_study_hours = "Weekday study hours",
          education_parent = paste0("Parental education (index, ", code_range("education_parent"), ")"),
          chatgpt_use = paste0("Prior ChatGPT use (scale, ", code_range("chatgpt_use"), ")"))
cat("\nCodes of the ordinal survey items (students in the main sample):\n")
cat("  education_parent:", code_range("education_parent"), "| chatgpt_use:", code_range("chatgpt_use"), "\n")
balance_p <- sapply(names(covs), function(v) {
  d  <- stu[!is.na(stu[[v]]), ]
  f1 <- lm(as.formula(paste(v, "~ arm")), data = d)
  R  <- cbind(0, diag(2))
  cl_wald(f1, d, R)["p"]
})
names(balance_p) <- names(covs)
cat("\nBalance p-values (clustered joint test):\n"); print(round(balance_p, 3))
cat("Raw outcome means by arm:\n")
print(round(sapply(names(outcomes), function(v) mean_sd(v, df)$m), 3))
cat("Share of exam scores equal to zero:", round(mean(df$Part3Tot == 0), 3), "\n")
cat("Teachers in the main sample:", length(unique(df$teacher)), "\n")

## ---- Attendance: sessions attended per student, by arm --------------------------
stu$n_sessions <- as.numeric(table(df$student)[as.character(stu$student)])
att_fit <- lm(n_sessions ~ arm, data = stu)
att_p   <- cl_wald(att_fit, stu, cbind(0, diag(2)))["p"]
att_m   <- tapply(stu$n_sessions, stu$arm, mean)
cat("\nMean sessions attended by arm:\n"); print(round(att_m, 3))
cat("Joint test of equal attendance, p =", round(att_p, 3), "\n")

## ---- Classroom-sessions with no data ------------------------------------------
cs <- table(df$Class, df$Session)
missing_cs <- which(cs == 0, arr.ind = TRUE)
missing_tab <- data.frame(Class = rownames(cs)[missing_cs[, 1]], Session = colnames(cs)[missing_cs[, 2]])
missing_tab$arm <- as.character(df$arm[match(missing_tab$Class, df$Class)])
cat("\nClassroom-sessions with no observations:\n"); print(missing_tab, row.names = FALSE)

## ---- Missing controls -----------------------------------------------------------
n_miss_gpa    <- sum(is.na(df$gpa_prev))
n_miss_grader <- sum(is.na(df$Grader))
cat("\nRows with missing prior GPA:", n_miss_gpa, "| missing grader:", n_miss_grader, "\n")
cat("Rows with all baseline controls observed:",
    sum(complete.cases(df[, c("gpa_prev", "Grader")])), "\n")
cat("Honors classrooms excluded from the main sample:",
    length(unique(load_sample(TRUE)$Class)) - length(unique(df$Class)), "\n")

## ---- LaTeX table -----------------------------------------------------------------
row_ms <- function(label, v, data, p = NULL) {
  x <- mean_sd(v, data)
  paste0(label, " & ", paste(sprintf("%s (%s)", fmt(x$m), fmt(x$s)), collapse = " & "),
         " & ", if (is.null(p)) "" else fmt(p), " \\\\")
}
lines <- c(
  "\\begin{tabular}{lcccc}",
  "\\toprule",
  " & Control & GPT Base & GPT Tutor & Balance $p$ \\\\",
  "\\midrule",
  "\\multicolumn{5}{l}{\\emph{Sample}} \\\\",
  paste0("Classrooms & ", paste(n_class, collapse = " & "), " & \\\\"),
  paste0("Students & ", paste(n_stu, collapse = " & "), " & \\\\"),
  paste0("Student-session observations & ", paste(fmt_n(n_obs), collapse = " & "), " & \\\\"),
  paste0("Sessions attended per student & ", paste(fmt(att_m, 2), collapse = " & "),
         " & ", fmt(att_p), " \\\\"),
  "\\addlinespace",
  "\\multicolumn{5}{l}{\\emph{Outcomes (student-session level), mean (SD)}} \\\\",
  row_ms(outcomes[1], "Part2Tot", df),
  row_ms(outcomes[2], "Part3Tot", df),
  "\\addlinespace",
  "\\multicolumn{5}{l}{\\emph{Pre-treatment covariates (student level), mean (SD)}} \\\\",
  sapply(names(covs), function(v) row_ms(covs[v], v, stu, balance_p[v])),
  "\\bottomrule",
  "\\end{tabular}"
)
write_tex(lines, "tab_descriptives")

save_results(list(
  n_obs = nrow(df), n_stu = nrow(stu), n_class = length(unique(df$Class)),
  by_arm = rbind(classrooms = n_class, students = n_stu, observations = n_obs),
  obs_by_session = table(df$Session, df$arm),
  means = sapply(names(outcomes), function(v) mean_sd(v, df)$m),
  sds   = sapply(names(outcomes), function(v) mean_sd(v, df)$s),
  balance_p = balance_p, attendance_mean = att_m, attendance_p = att_p,
  n_miss_gpa = n_miss_gpa, n_miss_grader = n_miss_grader, missing_class_sessions = missing_tab,
  share_exam_zero = mean(df$Part3Tot == 0), gpa_cuts = attr(df, "gpa_cuts")
), "descriptives")
