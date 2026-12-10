# How sure can we be that unrestricted AI tutoring harms learning?

Code for my STAT 5200 final project (Ran Tao, Fall 2026). The project replicates
the main result of

> Bastani, H., Bastani, O., Sungu, A., Ge, H., Kabakcı, Ö., and Mariman, R. (2025).
> "Generative AI without guardrails can harm learning: Evidence from high school
> mathematics." *PNAS* 122(26), e2422633122.

and asks how strong the evidence is once inference accounts for the small number
of classrooms that identify the effects. It measures each classroom's leverage,
re-tests the main coefficients with a wild cluster bootstrap (p-values and
confidence intervals), randomization inference and the cluster jackknife, and
then looks at the practice-exam gap, at the effects session by session, and at
the effects across the score and prior-GPA distributions.

## How to run

Requirements: R (4.3 or later) with the packages `sandwich`, `lmtest` and
`quantreg`, and internet access for the one-time data download.

```r
install.packages(c("sandwich", "lmtest", "quantreg"))
```

From the repository root:

```sh
Rscript run_all.R
```

This downloads the data (unless `data/final_data.csv` is already there), runs
every script in order, and rewrites everything in `output/`. It takes about four
minutes: most of that is the cluster bootstrap for the quantile regressions, and
about a minute is the randomization inference and the bootstrap confidence
intervals. Each script can also be run by itself from the repository root, for
example `Rscript R/03_replication.R`.

## What is in the repository

| Path | Purpose | Report output |
|---|---|---|
| `run_all.R` | Runs the whole project and records `sessionInfo()` | |
| `R/00_setup.R` | Paths, constants, the analysis sample, and the inference helpers (cluster-robust tests, wild cluster bootstrap tests and confidence intervals, table writers). Sourced by every other script | |
| `R/01_get_data.R` | Downloads `final_data.csv` from the authors' repository at a pinned commit and verifies its checksum | |
| `R/02_descriptives.R` | Sample sizes, descriptive statistics, balance and attendance | Table 1 |
| `R/03_replication.R` | Replicates the paper's Table 1 and stops if the estimates do not match; logs all four coefficients under alternative specifications and the check on non-compliant classroom-sessions | numbers quoted in Section 4 (no table) |
| `R/04_dynamics.R` | Effects by session, equality and trend tests, robustness | numbers in Section 4; Figure 2A-B |
| `R/05_distribution.R` | Quantile regressions, effects by prior-GPA tercile, linear probability models for two points of the exam-score distribution | numbers in Section 4; Figure 2C-D |
| `R/06_inference.R` | Teacher-by-arm structure with and without honors classrooms, partial leverage and effective number of clusters; the baseline coefficients for the practice score, the exam score and their gap under four inference procedures, with wild-bootstrap confidence intervals; leave-one-out estimates; the GPT Base exam effect under alternative specifications | Tables 2-3, numbers in Sections 2 and 4, Figure 1 |
| `R/07_figures.R` | Draws both figures from the results saved by scripts 04-06 | Figures 1-2 |
| `data/` | Empty until `01_get_data.R` runs; see `data/README.md` for the variables | |
| `output/tables/` | LaTeX table fragments: the three tables of the report and four supplementary tables it cites | |
| `output/figures/` | PDF figures, one per figure in the report | |
| `output/logs/` | Console output of each script and the R session information. Every number in the text of the report is taken from these logs or from the tables | |

| Report item | File | Script |
|---|---|---|
| Table 1: sample and descriptive statistics | `output/tables/tab_descriptives.tex` | `02` |
| Table 2: baseline estimates under alternative inference procedures | `output/tables/tab_inference.tex` | `06` |
| Table 3: GPT Base exam effect under alternative specifications | `output/tables/tab_sensitivity.tex` | `06` |
| Figure 1: leave-one-out estimates against leverage | `output/figures/fig_leverage.pdf` | `07` |
| Figure 2: effects by session, score quantile and prior GPA | `output/figures/fig_effects.pdf` | `07` |
| Supplementary: teacher-by-arm structure and leverage | `output/tables/tab_design.tex` | `06` |
| Supplementary: effects by session | `output/tables/tab_sessions.tex` | `04` |
| Supplementary: quantile regressions | `output/tables/tab_quantile.tex` | `05` |
| Supplementary: effects by tercile of prior GPA | `output/tables/tab_terciles.tex` | `05` |

## Data

The data are the authors' public replication file (one row per student and
session; 2,899 observations on 839 students in 44 classrooms after excluding
honors classes, as in the paper). They are not redistributed here:
`R/01_get_data.R` fetches them from
<https://github.com/obastani/GenAICanHarmLearning> at commit `2f63dae` and stops
if the checksum differs, so the results cannot change silently if the source
file is updated.

## Coding conventions

- **One command reproduces everything.** No number in the report is typed by
  hand from an interactive session: tables and figures are written by the
  scripts, and `03_replication.R` stops with an error if the baseline estimates
  stop matching the published ones.
- **Relative paths only**, always from the repository root.
- **Raw data are never modified.** All sample restrictions and derived variables
  are created in one function, `load_sample()`.
- **Shared code lives in one place.** Functions used by more than one script are
  in `R/00_setup.R` and are documented where they are defined.
- **Randomness is seeded.** Every bootstrap and permutation procedure uses the
  seed and the replication counts set at the top of `R/00_setup.R`.
- **Scripts are numbered in run order** and each begins with a header stating its
  purpose, inputs and outputs.
- **Checks are in the code.** The fast wild-bootstrap and randomization routines,
  the bootstrap confidence intervals and the leverage calculation are compared
  with the corresponding `lm()` results on every run (`stopifnot`), and each
  confidence interval is checked against the bootstrap test it inverts.
- **No significance stars.** Conventional clustered tests over-reject in this
  design (see `R/06_inference.R`), so tables report standard errors and
  bootstrap *p*-values instead.
- **Figures do not rely on colour alone.** GPT Base is orange with diamonds,
  GPT Tutor blue with circles, control grey with triangles (`FIG_COL`,
  `FIG_PCH` in `R/00_setup.R`). All figures are drawn in one script from saved
  results, so their style can be changed without re-running the analysis.

## Methods implemented in `R/00_setup.R` and `R/06_inference.R`

- `cl_table()`, `cl_wald()`: classroom-clustered (CR1) standard errors and Wald
  tests with a *t*(G − 1) or *F*(q, G − 1) reference distribution.
- `wild_wald()`, `wild_coef()`: wild cluster bootstrap with the null imposed and
  Rademacher weights (Cameron, Gelbach and Miller 2008) for one or several
  linear restrictions. Bootstrap statistics are computed from G × G summaries,
  so 9,999 replications take seconds.
- `wild_ci()`: wild cluster bootstrap confidence interval for one coefficient by
  test inversion. It steps outwards from the estimate until the bootstrap test
  rejects and then bisects to a tolerance of 0.00001; the same seed is used for
  every candidate value.
- `design_summary()`: the teacher-by-arm structure of a sample (classrooms whose
  teacher has no classroom in another arm, teachers with both a GPT Base and a
  control classroom), for the main sample and with honors classrooms; the
  hypergeometric probability of the observed concentration of single-classroom
  teachers in GPT Base under a simple random draw of classrooms.
- `partial_leverage()`: each classroom's share of the residual variation in an
  arm indicator after the other regressors are partialled out, and the
  effective number of clusters (the inverse of the sum of squared shares).
- `ri_test()`: randomization inference for one arm. It re-draws, within grade,
  which of the classrooms in that arm or in the control arm are treated and uses
  the cluster-robust *t* statistic. It also returns the share of re-draws in
  which the conventional 5% test rejects (the placebo rejection rate).
- `jackknife()`: leave-one-classroom-out (CR3) and leave-one-teacher-out
  estimates.

## Use of AI tools

I used Claude (Anthropic) to help write and check the R code and to draft the
report.
