# EXTEND PPE Study: Paper 1 model code

Implementation of a stochastic, discrete-time state-transition model in R (version 4.6.0 (2026)) that simulates self-contamination dynamics of healthcare personnel during PPE donning, use and doffing.

## Files

| File | Purpose |
|---|---|
| `paper1_functions.R` | All functions and constants (engines, calibration objectives, shift extension, Sobol', figure helpers). Sourced by both Rmd files; runs nothing by itself. |
| `Paper_1_simulations.Rmd` | Runs the parameter calibration and every simulation; writes the results to `output/`. |
| `Paper_1_figures.Rmd` | Loads `output/` and draws Figures 3-4 and eFigures 8-11. Runs no simulation. |

## How to run

1. Set `PROJECT_ROOT` in the `setup` chunk of both Rmd files to this folder.
2. Install the packages: `data.table`, `stringr`, `lubridate`, `zoo`, `future`, `future.apply`, `GA`, `doParallel`, `doRNG`, `sensobol`, `ggplot2`, `binom`, `rmarkdown`.
3. Knit `Paper_1_simulations.Rmd`, then `Paper_1_figures.Rmd`.

The `RUN_*` flags in `Paper_1_simulations.Rmd` let you run sections in separate sessions (calibration and Sobol' take hours). Outputs accumulate in `output/`; the RDS files shipped in this folder are never overwritten.

## Settings in `Paper_1_simulations.Rmd`

- `SEED <- 20261120L`: master seed; every stochastic block, the GA and the Sobol' design points are seeded from it.
- `EVENTS_FILE <- "events_dt2_published.RDS"`: the event log used for the published fit. `events_dt2.RDS` is the same log with same-minute events reordered so that hand hygiene follows glove removal.
- `APPLY_OBS_TIME_CORRECTIONS <- FALSE`: corrections to 17 recorded swab times are defined (`OBS_TIME_CORRECTIONS`) but switched off.
- `RUN_SOBOL_PUBLISHED`: optional exact re-run of the published eFigure 9 (old event log, engine before the reuse fix, seed 20240924).

## Input data (this folder)

| File | Content |
|---|---|
| `events_dt2_published.RDS`, `events_dt2.RDS` | Observed PPE event logs (one row per action, 97 shifts). |
| `obs_timepoints.RDS` | Swab clock times t1-t4 per shift. |
| `contamination_data.RDS` | Fluorescent-marker results per shift and swab time. |
| `pars.RDS` | Published calibrated parameters (p_PPE, p_Self, p_cross, r_T). |
| `all_preds*.RDS`, `efig10_11_prevalence.RDS`, `p1_combined_res_published.RDS` | Cached outputs of the published analysis. |

## Dates and times

The files carry arbitrary date stamps (the day each was parsed). At load, every observed event and swab clock time is put on one reference date (2000-01-01) after checking that no shift crosses midnight (`check_one_day()`). Elapsed times are always computed from full date-times, so shifts extended to 8 h or 12 h that run past midnight continue onto the next date correctly. Events are matched to swabs on time of day; `align_to_obs()` stops if a shift crosses midnight.

## Outputs (`output/`)

`pars.RDS`, `parameter_ga_ensemble.RDS`, `ga_runs.RDS` (calibration); `all_sims*.RDS`, `all_preds*.RDS` (Scenario 1: contaminated mask and eye protection at the start; Scenario 2: clean PPE, environment contaminated with probability 0.5); `efig10_11_prevalence.RDS`; `p1_combined_res.RDS` and `p1_combined_res_cl.RDS` (Sobol', Scenarios 1 and 2); `obs_contamination_data.RDS` (observed data as used).

In `Paper_1_figures.Rmd`, `SOBOL_FILE` selects the eFigure 9 table (default: Scenario 2, as in the paper).
