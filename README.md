# A statistical and computational approach to sizing system design through geometric coverage of highest density regions

Integrating statistical modelling of population variability with geometric optimization of prototype placement.

## Authors of the associated manuscript

Marika Vezzoli, Marco Sandri, Stefano Renzetti, Marco Ravanelli, Francesco Tengattini, Marco M. Fontanella, Davide Mattavelli, Francesco Doglietto, and Stefano Calza.

Marika Vezzoli and Marco Sandri contributed equally to the manuscript.

## Overview

The development of sizing systems is a fundamental problem in the design of products that must accommodate individual morphological variability while remaining suitable for standardized manufacturing.

Existing sizing methods typically seek to maximize population accommodation or minimize aggregate fit loss using a limited number of product sizes. However, a high accommodation rate may coexist with substantial uncovered portions of the measurement space.

This project introduces an alternative design perspective in which sizing system design is formulated as a geometric coverage problem.

## Methodological framework

The proposed approach uses a highest density region (HDR) with prescribed probability content to define the target region of the sizing system. Numerical optimization is then used to determine the number and spatial configuration of prototypes required to achieve a specified level of geometric coverage.

A distinctive feature of the framework is the role assigned to the population distribution. Once the target region has been identified, equal volumes within it contribute equally to the geometric coverage criterion, regardless of their local probability density.

The framework separates two methodological components:

- **Statistical modelling:** characterization of population variability and construction of the target region using parametric or nonparametric methods.
- **Geometric optimization:** identification of the number and spatial configuration of prototypes required to satisfy the prescribed geometric coverage criterion.

This separation makes the framework applicable to non-Gaussian and multimodal populations without imposing a specific distributional assumption.

## Geometric illustration

<p align="center">
  <img src="images/Figure_3.png" width="48%" alt="Nonparametrically estimated highest density region">
  <img src="images/Figure_S2.png" width="48%" alt="Geometric coverage of the HDR by prototype fit regions">
</p>

<p align="center">
  <em>
    Left: nonparametrically estimated HDR for a mixture of two multivariate Student's t distributions.<br>
    Right: an illustrative sizing system constructed using the proposed geometric coverage approach.
  </em>
</p>

## Main features

- Geometric coverage of statistically defined target regions.
- Parametric and nonparametric HDR construction.
- User-defined probability content and geometric coverage requirements.
- Multidimensional prototype fit regions.
- Randomized quasi-Monte Carlo discretization.
- Multi-start optimization combining greedy initialization and Hooke–Jeeves direct search.
- Independent evaluation of geometric coverage and population accommodation.

## Simulation studies and applications

The methodological framework is investigated through two simulation studies and two real-data applications.

| Study | Description |
|---|---|
| [Simulation study 1](Simulation1_GenNormal/) | Multivariate p-generalized normal distributions |
| [Simulation study 2](Simulation2_tMixturel/) | Mixture of multivariate Student's t distributions and nonparametric HDR estimation |
| [Anthropometric application](Application1_ANSUN_II/) | Sizing system design using the ANSUR II database |
| [Medical device application](Application2_Clivus/) | Sizing system design for adaptable scaffolds for clival reconstruction |

## Software and reproducibility

The framework is implemented in R. Each study directory is designed to be self-contained, with its own copy of `SizingSystem_Core.R` and a dedicated README describing the required packages, scripts and outputs.

The repository is intended to provide the computational implementation, simulation scripts, real-data analysis scripts, figure generation code, and accompanying documentation required to reproduce the results reported in the associated manuscript.

## Repository status

The repository is currently under development. The reproducibility scripts for Simulation study 1 are available in the corresponding directory. The remaining materials will be added as they are finalized.

## Citation

The manuscript associated with this repository is currently under review at *Scientific Reports*. Full bibliographic details will be added upon publication.

## Contact

For questions about the R implementation, reproducibility of the analyses, or suggestions for improvements, please use the [GitHub Issues](https://github.com/HDR-Sizing/sizing-system-design/issues) section of this repository, if enabled.

---

HDR-Sizing · Statistical methodology and geometric optimization
