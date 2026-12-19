# Real-data application 2: Clival scaffold sizing

This folder contains a self-contained R implementation of the medical device application in the manuscript *A statistical and computational approach to sizing system design through geometric coverage of highest density regions*. Four anatomical lengths from 163 adults are used to construct a fitted four-dimensional Student's t HDR. The design objective is geometric HDR coverage, with fixed-size fit regions and an independent assessment of both geometric coverage and population accommodation.

## Requirements

Use a fresh R session and set the working directory to this folder before running the scripts. All paths are relative to this directory. The scripts do not install packages or change the working directory.

| Script | R packages |
| --- | --- |
| 00 Descriptive statistics and synthetic data | `rsdv`, `synthpop` |
| 01 Sizing | `MASS`, `qrng`, `dfoptim`, `dplyr` |
| 02 Analysis | `dplyr`, `tidyr`, `ggplot2` |
| 03 Supplementary geometry | `ggplot2`, `patchwork` |
| 04 Student t diagnostics | `MASS`, `ggplot2` |

Install the required packages using `install.packages()` if necessary.

## Data

The sole input file is `data/Clivus_16.csv`, containing 163 rows and the 16 anatomical measurements reported in Supplementary Table S2. Identifiers and all other columns have been removed. The original measurement values, row order and units are retained to preserve numerical reproducibility. See [data/README.md](data/README.md) for the column order and units.

All descriptive statistics and both synthetic samples are generated directly from this CSV. Only four anatomical lengths are used for HDR estimation, prototype placement and accommodation evaluation. No externally prepared synthetic datasets or precomputed numerical results are required. The data file is provided separately for authorized use.

## Running the scripts

After placing the input CSV in `data/`:

```r
source("00_Synthetic_Data.R")
source("01_Sizing.R")
source("02_Analysis.R")
source("03_SizingSystem_2D.R")
source("04_Student_t_Diagnostics.R")
```

- `StudentT_HDR.R`: location, scale and common degrees of freedom estimated by maximum likelihood; conditional fitting uses `MASS::cov.trob()`, with the original profile likelihood search and explicit Gaussian limit. Also defines HDR construction, membership, sampling and Sobol discretization. The t scale matrix is not its covariance matrix.
- `SizingSystem_Core.R`: common geometric objective, greedy initialization, Hooke–Jeeves refinement, nearest compatible prototype assignment and fit metrics. Identical to the core used in the other studies.
- `00_Synthetic_Data.R`: calculates all descriptive statistics for Supplementary Table S2, prints the table with the published anatomical labels and decimal precision, exports the numerical values and selection flags to CSV, and generates 100,000 profiles with each of the original `rsdv` and `synthpop` methods using all 16 measurements in the documented order. The four sizing columns of each generated sample are saved for subsequent performance evaluation.
- `01_Sizing.R`: fit the HDR, construct sizing systems and independently evaluate each winning configuration. The default settings reproduce the study: gamma = 0.95, tau = 0.99, four 10 mm sides, ten randomized Sobol discretizations of 2^15 bounding-box points, three starts, 150 greedy candidates, K from 10 to 25. Stop in each replicate at the first K meeting the discretization target. The 100,000-point uniform HDR sample and fitted-model sample are fixed across replicates. The selected K* is a heuristic first crossing, not a certified global minimum.
- `02_Analysis.R`: main performance figure and numerical summaries at each replicate's own K*. The two fixed synthetic samples are evaluated on the archived winning centers only. Means are across available replicates; `complete_replicates_only <- TRUE` restricts this to K available in all replicates. Set `show_sd <- TRUE` to display mean ± one between-replicate SD. Set `include_synthetic <- FALSE` to analyze only the observed and fitted-model samples when synthetic samples are unavailable (four curves instead of the six in the paper).
- `03_SizingSystem_2D.R`: six pairwise coordinate projections of the selected sizing system from replicate 1 (Supplementary Figure S7), plus physical prototype dimensions (Supplementary Table S3). Modify `geometry_replicate` to display another selected system. The HDR and fit regions are projected from four dimensions; accommodation is always evaluated in all four coordinates.
- `04_Student_t_Diagnostics.R`: Gaussian vs Student t AIC/BIC, profile likelihood, and parametric bootstrap radial diagnostics with 500 reference and 1,999 calibration replicates, all parameters refitted in every replicate. Produces the two panels of Supplementary Figure S6. This script can be run independently of sizing optimization using the same observed CSV (selecting the four sizing measurements).

## Reproducing the reported results

| Manuscript or supplementary result | Script | Output |
| --- | --- | --- |
| Performance vs K, main manuscript | 02 | `figures/Clivus_performance.pdf`, PNG, `Performance_by_K.csv` |
| Estimated df, K range and selected-system performance, including overlap | 02 | `figures/Study_summary.csv`, `Selected_systems_summary.csv`, `Selected_systems_by_replicate.csv` |
| Supplementary Table S2: descriptive statistics | 00 | `figures/Clivus_descriptives.csv` |
| Supplementary Figure S6: Q-Q plot and profile likelihood | 04 | `figures/Clivus_supp_QQ.pdf`, `Clivus_supp_profile.pdf` and PNG |
| Gaussian vs t, bootstrap tests | 04 | `figures/Gaussian_vs_t.csv`, `Bootstrap_tests.csv`, `Student_t_fit.csv` |
| Supplementary Figure S7 | 03 | `figures/Clivus_supp_geometry.pdf` and PNG |
| Supplementary Table S3: physical dimensions | 03 | `figures/Illustrative_prototypes.csv` |

Supplementary Figure S5 is an anatomical illustration based on CT images, not a computational figure produced by these scripts.

In the manuscript, the fitted degrees of freedom are 10.26; AIC and BIC are 16.9 and 13.8 points lower for the t model, and the primary bootstrap p-value is 0.894. Selected K* ranges from 19 to 20, mean independent geometric coverage is 99.0%, overall observed accommodation is 97.4% and observed within-HDR accommodation is 99.9%. Mean fitted-t, rsdv and synthpop accommodation rates are 97.7%, 99.1% and 97.2%, respectively. Observed overlap is 91.2%. These are rounded benchmarks from the manuscript, not hard-coded analysis results.

## Prototype dimensions

For the Clivus application, a prototype must be at least as large as the anatomical measurements, with a maximum admissible excess of 10 mm in every dimension. The optimization uses centers of hypercubic fit regions. The physical dimensions equal each center plus half the side length (5 mm in every dimension). Accommodation is assessed using the centers and side lengths, not by treating physical dimensions as centers.

The observed sample was used to fit the model. The model-based and synthetic samples provide complementary sensitivity evaluations, not validation on independent patients.

## Output and reproducibility

The `results/` directory contains:

- `Clivus_rsdv.rds`, `Clivus_synthpop.rds`: the four sizing measurements in the two generated 100,000-profile samples.
- `synthetic_generation_session.rds`: input checksum, RNG settings and package versions for the generators.
- `simulation_full.rds`: fitted model and HDR, measurements, evaluation samples, seeds, all Sobol discretizations, initial and final centers and objective counts for all starts, winning solutions, independent performance measures, optimization/evaluation times and session information. Updated after each completed replicate.
- `best_by_K.csv`: winning solution and its evaluation at each K and replicate.
- `Kstar.csv`: selected K*, or NA if the target was not reached.
- `HDR_by_replicate.csv`: exact and discretization-based HDR volumes.
- `student_t_diagnostics.rds`: bootstrap reference and calibration ensembles, diagnostics and profile likelihood.

The `figures/` directory contains PDF and PNG figures and the numerical summaries used to reproduce them. Intermediate archives may contain individual-level measurements or generated profiles; review before sharing. Neither intermediate archives nor generated samples need to be distributed.

The original seed 20261116 and deterministic offsets for samples, discretizations and optimization starts are retained. The original synthetic-generation seeds are 20261118 and 20261119. The original profile-EM estimator and the MASS-based implementation were compared on the observed data and all 2,499 bootstrap replicates: the four bootstrap p-values agreed exactly, with negligible numerical differences in the fitted HDR and simultaneous Q-Q envelope. For numerical replication, use the original row and column order and the same R, RNG and package versions whenever available. Permuting observations can change the synthetic samples even with the same seed. Regression checks against the original analysis confirmed equivalent prototype configurations, independent evaluation metrics, synthetic-sample accommodation counts and rates, illustrative prototype dimensions and Student t diagnostics. All 64 descriptive statistics in Supplementary Table S2 also agree at the published precision. Small differences in numerical optimization and graphics are possible across platforms.

An existing sizing archive is not overwritten. To repeat the construction, back up and move the previous results, or remove them. There is no automatic checkpoint recovery; an interrupted run may leave an archive containing only the completed replicates. Scripts 02 and 03 require a completed run.
