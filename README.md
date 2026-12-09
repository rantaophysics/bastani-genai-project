# Who is hurt by unrestricted AI tutoring, and how sure can we be?

Code for my STAT 5200 final project (Ran Tao, Fall 2026). The project replicates
the main result of

> Bastani, H., Bastani, O., Sungu, A., Ge, H., Kabakcı, Ö., and Mariman, R. (2025).
> "Generative AI without guardrails can harm learning: Evidence from high school
> mathematics." *PNAS* 122(26), e2422633122.

and extends it in three directions: whether the effects change across the four
sessions, where in the score and prior-GPA distributions they fall, and how
strong the evidence is once inference accounts for the small number of
classrooms.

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

This downloads the data, runs every script in order, and rewrites everything in
`output/`. It takes about four minutes; nearly all of that is the cluster
bootstrap for the quantile regressions. Each script can also be run by itself
from the repository root, for example `Rscript R/03_replication.R`.

## What is in the repository

| Path | Purpose |
|---|---|
| `run_all.R` | Runs the whole project and records `sessionInfo()` |
| `R/00_setup.R` | Paths, constants, the analysis sample, and the inference helpers (cluster-robust tests, wild cluster bootstrap, table writers). Sourced by every other script |
| `R/01_get_data.R` | Downloads `final_data.csv` from the authors' repository at a pinned commit and verifies its checksum |
| `R/02_descriptives.R` | Sample sizes, descriptive statistics, balance and attendance (Table 1) |
| `R/03_replication.R` | Replicates the paper's Table 1 and varies the specification (Table 2) |
| `R/04_dynamics.R` | Extension 1: effects by session, equality and trend tests (Table 3, Figure 1, Table A1) |
| `R/05_distribution.R` | Extension 2: quantile regressions, prior-GPA terciles, distribution points (Tables 4-5, Figure 2) |
| `R/06_inference.R` | Extension 3: sources of identification, few-cluster inference, leave-one-out estimates, the practice-exam gap (Tables 6-9, Figure 3) |
| `data/` | Empty until `01_get_data.R` runs; see `data/README.md` for the variables |
| `output/tables/` | LaTeX table fragments, one per table in the report |
| `output/figures/` | PDF figures |
| `output/logs/` | Console output of each script and the R session information |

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
- **Checks are in the code.** The fast wild-bootstrap and randomization routines
  are compared with the corresponding `lm()` results on every run.
- **No significance stars.** Conventional clustered tests over-reject in this
  design (see `R/06_inference.R`), so tables report standard errors and
  bootstrap *p*-values instead.

## Methods implemented in `R/00_setup.R` and `R/06_inference.R`

- `cl_table()`, `cl_wald()`: classroom-clustered (CR1) standard errors and Wald
  tests with a *t*(G − 1) or *F*(q, G − 1) reference distribution.
- `wild_wald()`: wild cluster bootstrap with the null imposed and Rademacher
  weights (Cameron, Gelbach and Miller 2008) for one or several linear
  restrictions. Bootstrap statistics are computed from G × G summaries, so 9,999
  replications take seconds.
- `ri_test()`: randomization inference for one arm. It re-draws, within grade,
  which of the classrooms in that arm or in the control arm are treated and uses
  the cluster-robust *t* statistic.
- `jackknife()`: leave-one-classroom-out (CR3) and leave-one-teacher-out
  estimates.

## Use of AI tools

I used Claude (Anthropic) to help write and check the R code and to draft the
report.
