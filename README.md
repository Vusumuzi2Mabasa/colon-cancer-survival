# Overall survival in resected colon cancer

Secondary analysis of the public `survival::colon` extract from a historical adjuvant chemotherapy trial in stage B/C colon cancer. Source records are loaded directly from the R package. This repository contains the analysis script, aggregate tables, and figure. [Dataset documentation](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/colon.html) · [Historical randomized trial report](https://pubmed.ncbi.nlm.nih.gov/2778478/)

## Analysis population and endpoint

The analysis included all 929 participants with a death-endpoint record (`etype = 2`), one per participant. Overall survival used the recorded time in days to death (`status = 1`) or right-censoring (`status = 0`). The package documentation does not specify the exact time origin or reasons for censoring. Curves and tabulations present years using 365.25 days per year.

## Overall survival results

| Trial arm | Analyzed, N | Deaths, n | Censored, n | 3-year OS, % (95% CI) | 5-year OS, % (95% CI) |
|---|---:|---:|---:|---:|---:|
| Observation | 315 | 168 | 147 | 65.3 (59.8 to 70.3) | 52.6 (46.9 to 57.9) |
| Levamisole | 310 | 161 | 149 | 62.9 (57.3 to 68.0) | 53.5 (47.8 to 58.9) |
| Levamisole + 5-FU | 304 | 123 | 181 | 74.3 (69.0 to 78.9) | 63.4 (57.7 to 68.5) |

Arm-specific overall survival (OS) was estimated by Kaplan–Meier, with pointwise log-log confidence intervals for the landmark estimates. Risk counts are for the start of each displayed time point. Plus signs identify censoring. The figure displays follow-up through year 8. The Cox model used all available follow-up.

![Kaplan–Meier overall survival by trial arm with annual numbers at risk](outputs/kaplan_meier_overall_survival.png)

| Cox model comparison | Hazard ratio (95% CI) | Nominal p-value |
|---|---:|---:|
| Levamisole vs observation | 0.97 (0.78 to 1.21) | 0.809 |
| Levamisole + 5-FU vs observation | 0.69 (0.55 to 0.87) | 0.0017 |

The treatment-only Cox model used observation as the reference and Efron's method for ties. For levamisole plus 5-FU, the estimated hazard of death was lower than for observation. The interval for levamisole alone included 1. The global Schoenfeld residual test gave p = 0.477 and detected no departure from proportional hazards. Confidence intervals and p-values are nominal with no multiplicity adjustment. These estimates describe the public extract and this analysis specification.

[Landmark estimates](outputs/km_landmarks.csv) · [Numbers at risk](outputs/numbers_at_risk.csv) · [Cox estimates](outputs/cox_overall_survival.csv) · [Proportional hazards diagnostic](outputs/cox_ph_diagnostic.csv)

## Reproduce

Install `survival`, `ggplot2`, and `patchwork` from CRAN if needed. From the repository root, run `Rscript --vanilla run_survival.R`. The reported run used R 4.5.1.
