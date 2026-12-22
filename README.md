# Temperature-related dementia mortality in eastern China

Main analyses for Figures 1–5. The scripts start with matched mortality records and prepared climate and population inputs. They do not include data preparation, sensitivity analyses or plotting.

| Module | Analysis | Figure |
| --- | --- | --- |
| 01 | Conditional logistic regression with distributed lags of 0–13 days. Cumulative odds ratios at the 2.5th and 97.5th temperature percentiles. | 1A–C |
| 02 | Attributable deaths and fractions in 2014–2024, with 1,000 coefficient draws for empirical intervals. | 1D |
| 03 | Decadal projections for combinations of climate (C), population size (P) and age structure (A) under the SSP2 population pathway. 0 holds a driver at 2010s conditions and 1 allows it to change. | 2 |
| 04 | Contributions averaged over all six orders of updating the drivers. Each percentage uses the net change as its denominator. | 3 |
| 05 | Attributable and avoided deaths for 0%, 10%, 50% and 90% reductions in heat-related excess risk from 2020. | 4 |
| 06 | Projections for population pathways SSP1–SSP5. | 5 |

## Running the analysis

The archive contains code only. Individual mortality records are restricted. Contact the corresponding authors about access. Reproducing the numerical results requires authorised access to the prepared study inputs.

From this directory run `Rscript --vanilla 00_Run.R`. The first section sets the paths. CSV results and two intermediate RDS files are written to `results/`. Modules 02, 03 and 06 read the models from 01. Modules 04–06 use the projections from 03.

Tested with R 4.6.0, data.table 1.18.4, dlnm 2.4.10, survival 3.8-9, splines 4.6.0 and MASS 7.3-65.

## Inputs in data/

- `data_dementia.rds` — one row per case or referent day. Each matched set (`ID`) contains one case day (`event = 1`) and referent days (`event = 0`) in the same year and month on the same weekday. Fields include `deathdate` (row date), `ICD`, `holiday`, `temp_lag0` to `temp_lag13` (°C) and `RH_lag0` to `RH_lag13` (%).
- `baseline_mortality_SSP2_2014_2024.csv` — annual per-person rates by `county_code`. Combine prefixes `DE`, `AD` and `nonAD` with suffixes `_under75` and `_75plus`.
- `population_2010_2100.csv` — `county_code`, `county_name`, `year`, `population_path`, `population_total`, `population_under75` and `population_75plus`.
- `CMIP6_Hempel_calibrated_<scenario>_list_by_county.rds` — one file for each of `ssp126`, `ssp245`, `ssp370` and `ssp585`. Each list is keyed by 95 county codes. Each table contains daily `date` and nine `tmean_<model>` columns (°C) covering 2010–2100 in chronological order, excluding 29 February.

## Reading the results

AN denotes attributable deaths and AF the attributable fraction (%). Projections cover complete decades from the 2010s to the 2090s. Within each climate model and scenario the 2010s equal 100. Subtract 100 from `relative_to_2010s_percent` for percentage change. Projection intervals span the 2.5th to 97.5th percentiles across nine climate models.
