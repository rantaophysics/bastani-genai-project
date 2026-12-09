# Data

This folder is filled by `R/01_get_data.R`, which downloads `final_data.csv`
from the authors' replication repository
(<https://github.com/obastani/GenAICanHarmLearning>, commit `2f63dae`) and
checks its MD5 checksum. The file is not redistributed in this repository.

`final_data.csv` has one row per student and session. The variables used here:

| Variable | Description |
|---|---|
| `Student ID` | Student identifier |
| `Class` | Classroom identifier (the unit of randomization) |
| `Year` | Grade (9, 10, 11) |
| `Session` | Experiment session (1-4) |
| `Grader` | Identifier of the grader(s) who scored the session |
| `Part2Tot` | Normalized score on the assisted practice problems (0-1) |
| `Part3Tot` | Normalized score on the unassisted exam (0-1) |
| `gpa_prev` | Normalized prior-year GPA |
| `GPTBase`, `GPTTutor` | Treatment-arm indicators |
| `Treatment arm` | `control`, `vanilla` (GPT Base) or `augmented` (GPT Tutor) |
| `teacher` | Teacher identifier |
| `Honors` | Honors classroom (excluded from the main sample) |
| `female`, `private_tutorship`, `n_weekday_study_hours`, `education_parent`, `chatgpt_use` | Baseline survey covariates used in the balance table |

The full data dictionary is in the authors' README.
