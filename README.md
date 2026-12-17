# A statistical and computational approach to sizing system design through geometric coverage of highest density regions
# Simulation study 1: Multivariate p-generalized normal distributions

Integrating statistical modelling of population variability with geometric optimization of prototype placement.
This folder contains a self-contained R implementation of the first simulation study in the sizing system paper. The analytic highest density region (HDR) is constructed independently of the geometric optimization. The optimization uses equally weighted HDR discretization points; population accommodation and geometric coverage are assessed on separate evaluation samples.

---
## Requirements

## Overview
Use a fresh R session and set the working directory to this folder before running the scripts. All paths are relative to this directory. The scripts do not install packages or change the working directory.

The development of sizing systems is a fundamental problem in the design
of products that must accommodate individual morphological variability
while remaining suitable for standardized manufacturing.
R packages:

Existing sizing methods typically seek to maximize population accommodation
or minimize aggregate fit loss using a limited number of product sizes.
However, a high accommodation rate may coexist with substantial uncovered
portions of the measurement space.
| Script | Packages |
| --- | --- |
| Simulation | `qrng`, `dfoptim`, `dplyr` |
| Performance analysis | `dplyr`, `tidyr`, `ggplot2`, `scales` |
| Interactive 3D sizing system | `plotly`, `htmlwidgets` |
| Four-HDR figure | `rgl`, `magick` |

This project introduces an alternative design perspective in which sizing
system design is formulated as a geometric coverage problem.
Install the required packages beforehand using `install.packages()` if necessary. The interactive Plotly figure is saved as HTML; static image export is left to the user. No Python environment is required for this script. The four-HDR figure uses an active RGL/OpenGL display; on macOS, an appropriate OpenGL/X11 setup may be necessary. The snapshot-based figure is not designed for a headless session.

## Methodological framework
## Running the scripts

The proposed approach uses a highest density region (HDR) with prescribed
probability content to define the target region of the sizing system.
Numerical optimization is then used to determine the number and spatial
configuration of prototypes required to achieve a specified level of
geometric coverage.
```r
source("01_Simulation.R")
source("02_Analysis.R")
source("03_SizingSystem_3D.R")
source("04_HDR_Figure.R")
```

A distinctive feature of the framework is the role assigned to the
population distribution. Once the target region has been identified,
equal volumes within it contribute equally to the geometric coverage
criterion, regardless of their local probability density.
The first script may take considerable time. The remaining scripts do not repeat the optimization. `04_HDR_Figure.R` is independent of the simulation outputs and may be run separately.

The framework separates two methodological components:
- `GenNormal_HDR.R`: analytic HDR, population sampling, uniform HDR sampling and discretization.
- `SizingSystem_Core.R`: geometric coverage, greedy initialization, Hooke–Jeeves refinement, nearest-compatible-prototype assignment and performance evaluation.
- `01_Simulation.R`: simulation settings and execution for the four shape parameters. To run only selected scenarios, edit `p_values`. The default settings reproduce the supplied simulation design: gamma = 0.95, tau = 0.99, cube side = 2, ten randomized Sobol discretizations of 2^15 bounding-box points, three optimization starts, 150 greedy candidates, and K from 2 to 30. A randomized regular grid is also available as an alternative. The independent test and uniform HDR samples (100,000 points each) are fixed within each scenario across its ten replicates. The descriptive sample of 3,000 observations is not used to estimate the analytic HDR. The search stops at the first K meeting the discretization-based target by default; this is the selected K*, not a certified global minimum.
- `02_Analysis.R`: performance curves and summaries at each replicate's own K*. Curves use only K values available in all replicates of a scenario. Set `show_sd <- TRUE` for mean ± one between-replicate SD bands (bounded to 0–100% for display). If running a subset of scenarios, use the same `p_values` here.
- `03_SizingSystem_3D.R`: illustrative sizing system, by default p = 0.75 and replicate 1 at its selected K*. The interactive legend toggles HDR, cube surfaces, edges, centers, discretization points, observations and assignment segments. The default view shows the HDR, wireframes, and accommodated/non-accommodated observations. Display subsampling does not affect the estimates. `open_browser` controls automatic browser opening in interactive R sessions. To save a PNG, adjust the view and visible traces in the browser, then use the camera icon in the Plotly toolbar.
- `04_HDR_Figure.R`: four analytic HDR surfaces with a common spatial scale and viewpoint, assembled without resizing the individual surfaces. The PDF contains the same raster image as the PNG.

- **Statistical modelling:** characterization of population variability
  and construction of the target region using parametric or nonparametric
  methods.
## Outputs

- **Geometric optimization:** identification of the number and spatial
  configuration of prototypes required to satisfy the prescribed
  geometric coverage criterion.
For each shape parameter, `results/p<value>/` contains:

This separation makes the framework applicable to non-Gaussian and
multimodal populations without imposing a specific distributional
assumption.
- `simulation_full.rds`: configuration, analytic HDR, data, discretizations, initial and final centers and coverage counts for each start, selected solutions and performance metrics. Updated after each completed replicate.
- `best_by_K.csv`: selected solution and independent evaluation at each K and replicate.
- `Kstar.csv`: first K reaching the target in each replicate (`NA` if not reached).

## Geometric illustration
An existing scenario archive is not overwritten. To repeat a scenario, move its previous outputs or delete the archive after backing up any results you wish to retain. There is no automatic checkpoint recovery. An interrupted run may leave an archive with fewer than the prescribed number of replicates; `02_Analysis.R` requires completed scenarios.

<p align="center">
  <img src="images/Figure_3.png" width="48%" alt="Nonparametrically estimated highest density region">
  <img src="images/Figure_S2.png" width="48%" alt="Geometric coverage of the HDR by prototype fit regions">
</p>
The `figures/` directory contains the performance plot, the selected-system table (`Selected_systems.csv`), the per-K and per-replicate numerical summaries, and the 3D illustrations. The performance plot and the four-HDR figure are exported in PDF and PNG. The interactive 3D sizing system is exported as HTML (keep its accompanying dependency directory with the HTML file); static images can be saved manually.

<p align="center">
  <em>
    Left: nonparametrically estimated HDR for a mixture of two multivariate Student's t distributions.<br>
    Right: an illustrative sizing system constructed using the proposed geometric coverage approach.
  </em>
</p>
## Reproducibility

## Main features
The supplied original script uses seed 20261101, with deterministic offsets for population samples, randomized discretizations and optimization starts. These offsets are retained. The RDS archive records `sessionInfo()` and the RNG kind of the execution. For numerical replication, use the same R version, RNG settings and package versions as the original run whenever available. Platform-dependent differences in numerical optimization and graphics are possible. The refactored script retains the original geometric objective, candidate selection and tie-breaking rules. Independent evaluation is performed only for the winning start at each K; the evaluation samples do not participate in selection.

- Geometric coverage of statistically defined target regions.
- Parametric and nonparametric HDR construction.
- User-defined probability content and geometric coverage requirements.
- Multidimensional prototype fit regions.
- Randomized quasi-Monte Carlo discretization.
- Multi-start optimization combining greedy initialization
  and Hooke–Jeeves direct search.
- Independent evaluation of geometric coverage and population
  accommodation.

## Simulation studies and applications

The methodological framework is investigated through two simulation
studies and two real-data applications.

| Study | Description |
|---|---|
| Simulation study 1 | Multivariate generalized Gaussian distributions |
| Simulation study 2 | Mixture of multivariate Student's t distributions and nonparametric HDR estimation |
| Anthropometric application | Sizing system design using the ANSUR II database |
| Medical device application | Sizing system design for adaptable scaffolds for clival reconstruction |

## Software and reproducibility

The framework is implemented in R.

This repository is intended to provide the computational implementation,
simulation scripts, real-data analysis scripts, figure generation code,
and accompanying documentation required to reproduce the results
reported in the associated manuscript.

## Repository status

The repository is currently under development.

The complete R implementation and reproducibility materials will be
made publicly available upon publication of the associated manuscript.

## Citation

The manuscript associated with this repository is currently under review at *Scientific Reports*.

---

HDR-Sizing · Statistical methodology and geometric optimization
