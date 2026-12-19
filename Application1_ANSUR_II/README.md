# Real-data application 1: ANSUR II anthropometric sizing

This folder contains a self-contained R implementation of the anthropometric sizing application in the manuscript *A statistical and computational approach to sizing system design through geometric coverage of highest density regions*. The example concerns male pants sizing using waist circumference and crotch height from ANSUR II.

A bivariate Gaussian model fitted to the training sample defines the target HDR. The numerical optimization uses equally weighted discretization points; accommodation is assessed separately, including on held-out subjects. The reconstructed Brantley grid provides a comparison of two different sizing objectives.

## Requirements

Use a fresh R session and set the working directory to this folder before running the scripts. All paths are relative to this directory. The scripts do not install packages or change the working directory.

| Script | R packages |
| --- | --- |
| `01_Sizing.R` | `qrng`, `dfoptim`, `dplyr` |
| `02_Analysis.R` | `dplyr`, `tidyr`, `ggplot2` |
| `03_SizingSystem_2D.R` | `ggplot2` |
| `04_Gaussian_Diagnostics.R` | `ggplot2` |

Install missing packages with `install.packages()` before running the scripts.

## Data

`01_Sizing.R` downloads the [original ANSUR II male working database](https://tools.openlab.psu.edu/publicData/ANSUR_II_MALE_Public.csv) directly from the OPEN Design Lab at Penn State if it is not already available locally. The file is saved at:

```
data/ANSUR_II_MALE_Public.csv
```

An existing local copy is reused; an internet connection is needed only for the initial download. Alternatively, download the file manually and place it at the path above. The original file checksum is checked before the analysis.

The sources cited in the manuscript are the [ANSUR II dataset page at Penn State](https://www.openlab.psu.edu/datasets/ansur2/) and the [U.S. Army anthropometric database](https://ph.health.mil/topics/workplacehealth/ergo/Pages/Anthropometric-Database.aspx) (public release, 2017). See [data/README.md](data/README.md) for the expected file structure and checksum. The dataset is not redistributed in this code archive.

The original file contains 4,082 male subjects. Its row order is retained to reproduce the random split into 2,857 training and 1,225 test observations. The columns used are `subjectid`, `waistcircumference` and `crotchheight`; measurements are expressed in mm.

## Running the scripts

```r
source("01_Sizing.R")
source("02_Analysis.R")
source("03_SizingSystem_2D.R")
source("04_Gaussian_Diagnostics.R")  # Optional additional diagnostics
```

- `Gaussian_HDR.R`: Gaussian HDR estimation, membership, sampling, Sobol discretization and the two-dimensional HDR boundary.
- `SizingSystem_Core.R`: the same geometric coverage, initialization, refinement, assignment and evaluation routines used in the other studies.
- `Brantley_Grid.R`: reconstruction and frequency ranking of the rectangular grid described by Brantley (2020), including the published accommodation curve.
- `01_Sizing.R`: data download (if needed), fixed training/test split, HDR estimation, optimization and evaluation. This script may take considerable time. The setup is gamma = 0.95, tau = 0.99, fit-region side lengths 76.2 and 50.8 mm, five randomized Sobol discretizations of 2^15 bounding-box points, three optimization starts, 150 greedy candidates and K = 20 to 45. All replicates use the same fitted HDR and independent 100,000-point uniform HDR sample. A 100,000-point sample from the fitted Gaussian model provides a separate model-based evaluation. The search continues at least through K = 38, even if the discretization target is reached earlier. The selected K* is the first K reaching the discretization target; this is not a certified global minimum.
- `02_Analysis.R`: selected-system summaries and both full-sample and held-out numerical comparisons with Brantley. The default figure uses the held-out test sample (`comparison_sample <- "test"`); use `"full"` for the descriptive comparison. Only K values available in all replicates are compared. Set `show_sd <- TRUE` for mean ± one between-replicate SD bands (bounded to 0–100% for display).
- `03_SizingSystem_2D.R`: geometric comparison with the full-sample Brantley grid, by default at K = 26 in replicate 1 (`geometry_sample <- "full"`). The same observations, HDR and spatial scale appear in both panels. Set `geometry_sample <- "test"` to display the test observations and a grid ranked on training data.
- `04_Gaussian_Diagnostics.R`: additional Monte Carlo Mahalanobis diagnostics using the archived training sample. The original 2,000 reference and 10,000 calibration simulations are retained, with a simultaneous 95% null envelope and upper-tail diagnostics. This step is optional for reproducing the manuscript and may require substantial memory and time. It does not change the sizing system.

## Reproducing the reported results

| Manuscript or supplementary result | Script | Output (in `figures/`) |
| --- | --- | --- |
| Spatial arrangement of 26 prototypes (main manuscript) | 03 | `ANSUR_Brantley_geometry_full_rep01_K26.pdf` and PNG |
| Supplementary Figure S4: held-out performance comparison | 02 | `ANSUR_Brantley_comparison_test.pdf` and PNG |
| Training/test sample sizes, HDR area and selected K range | 02 | `Study_summary.csv` |
| Geometric coverage, overall and within-HDR accommodation, and prototype overlap at each replicate's K* | 02 | `Selected_systems_by_replicate.csv`, `Selected_systems_summary.csv` |
| Descriptive full-sample comparison at K = 26 and held-out comparison at the same K | 02 | `K26_comparison.csv` |
| All numerical values in the performance comparison and plotted coordinates | 02 | `Comparison_full.csv`, `Comparison_test.csv`, `ANSUR_Brantley_comparison_test_summary.csv`, `ANSUR_Brantley_comparison_test_plot_data.csv` |
| Rectangles, HDR contour, observations and rates of the illustrated replicate | 03 | CSV files accompanying the geometric figure |

The file `Selected_prototypes.csv` provides the centers and fit-region bounds (mm) at the selected K* for each replicate reaching the target. To assign new observations to a selected sizing system, use `sizing_assign()` with the chosen center matrix, the fit-region side lengths and measurements in the original order (waist circumference, crotch height). The full center matrices are also stored in `simulation_full.rds`.

The reported selected K* ranges from 34 to 35. Mean independent geometric HDR coverage at K* is 99.3%; mean overall and within-HDR test accommodation are 96.3% and 99.7%, respectively. The mean fraction of test subjects compatible with at least two prototypes is 27.5%. At K = 26 the full-sample mean proposed accommodation and geometric coverage are 90.9% and 92.2%; the reconstructed Brantley values round to 95.5% and 90.8%. These are benchmarks from the manuscript (rounded, not values hard-coded into the proposed method). The illustrated replicate is not an average of the five prototype configurations.

### Comparison with Brantley's method

The grid is reconstructed using waist intervals of three inches and crotch-height intervals of two inches, with a fixed base cell defined by waist 36–39 in and crotch height 32–34 in. The grid uses half-open cells, ranked by descending observed counts (ties by cell indices). The proposed method instead uses freely positioned, potentially overlapping fit rectangles with the same side lengths. Both geometric coverage estimates use the same uniform HDR sample. The full-sample ranking is descriptive; in the held-out analysis both methods use training information only to construct their sizing systems. The accommodation rates in Brantley's original report are retained separately from the reconstructed rates.

Reference: Brantley, D. (2020). *New Standard Army Anthropometric Sizing System for Clothing and Equipment*. Memorandum for Record, FCDD-SCO-PA, AD1100615, U.S. Army Combat Capabilities Development Command Soldier Center, Natick, MA.

## Output and reproducibility

The `results/` directory contains:

- `simulation_full.rds`: configuration, fitted HDR, original split and measurement vectors, independent samples, HDR membership flags, Sobol points, seeds, initial and final prototype centers and coverage counts for all starts, winning solutions, evaluation metrics, optimization times, input checksum and session information. Updated after each completed replicate.
- `best_by_K.csv`: best solution and its evaluation for each K and replicate.
- `Kstar.csv`: selected K*, target status and maximum K evaluated in each replicate.
- `HDR_by_replicate.csv`: analytic HDR area and discretization-based area estimates.
- `gaussian_diagnostics.rds` (optional): full reference and calibration ensembles and diagnostic outputs.

The `figures/` directory contains the figures (PDF and PNG) and numerical tables. The optional diagnostic script also writes the Monte Carlo test results, simultaneous Q-Q envelope, upper-tail figure and extreme-observation table.

The original seeds 20261116 (construction and Gaussian diagnostics) and 20261125 (training/test split), together with the deterministic offsets for samples, discretizations and optimization starts, are retained. For numerical replication, use the original dataset in its original row order and the same R version, RNG settings and package versions whenever available. Platform-dependent differences in numerical optimization and graphics are possible.

An existing sizing archive is not overwritten. To repeat the analysis, move the previous results or remove the archive after backing up the results you wish to retain. There is no automatic checkpoint recovery; an interrupted run may leave only the completed replicates. Both figure scripts require a completed sizing run.
