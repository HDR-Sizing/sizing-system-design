# Clivus input data

The only input required for this application is `Clivus_16.csv`, containing the 16 anatomical measurements of 163 adults described in Supplementary Table S2. Place the authorized CSV in this directory.

No precomputed results, synthetic samples, tables or figures are distributed. All are generated locally by running the R scripts in the parent directory.

## Data format

The CSV must contain 163 rows and the following 16 numeric columns, in this order, with a header, comma separators and decimal points:

```text
INTERCLINOID_LENGHT
INTERCLINOID_CURVE
SELLAR_FLOOR_LENGHT
SELLAR_FLOOR_CURVE
INTERLACERUM_LENGHT
INTERLACERUM_CURVE
INTERJUGULAR_LENGHT
INTERJUGULAR_CURVE
INTERHYPOGLOSSAL_LENGHT
INTERHYPOGLOSSAL_CURVE
INTERCONDYLAR_LENGHT
INTERCONDYLAR_CURVE
INTRACRANIAL_CLIVUS_LENGHT
SAGITTAL_UPPER_CLIVUS_CURVE
SAGITTAL_MIDDLE_CLIVUS_CURVE
SAGITTAL_LOWER_CLIVUS_CURVE
```

The original column names, measurement values and row order are retained. No identifiers or other variables are included. Lengths are recorded in centimetres and converted to millimetres by the analysis scripts. Curve measurements retain their original units.

The MD5 checksum of the original CSV is `896b9c1e5d91856aa6a8928b2f9e0915` (line endings may affect the checksum). Preserve the original row and column order for numerical reproducibility.

## Reproducing the analysis

From the parent directory (`Application2_Clivus/`), run the scripts in the sequence described in [the application README](../README.md).

`00_Synthetic_Data.R` calculates the descriptive statistics for Supplementary Table S2 and generates two synthetic samples of 100,000 observations each using `rsdv` and `synthpop`. Both generators use all 16 original measurements. Only the four lengths selected for sizing are retained in the synthetic samples used for performance evaluation.

The generated numerical results and synthetic samples are saved in `results/`; tables and figures are saved in `figures/`, both relative to the parent directory. These folders are created by the scripts and are not supplied with the repository.

## Data access

Direct identifiers have been removed from the original measurements. Access and redistribution remain subject to the applicable data-sharing authorization.
