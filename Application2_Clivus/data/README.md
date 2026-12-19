# Clivus input files

Place the following files in this directory before running the application.

| File | Contents | Required for |
| --- | --- | --- |
| `Clivus.csv` | 163 observed rows, four numeric columns, header, comma separator, decimal point | Sizing, geometry and Student t diagnostics |
| `Clivus_rsdv.rds` | 100,000 synthetic profiles; four numeric columns in an R data frame | Complete performance figure |
| `Clivus_synthpop.rds` | 100,000 synthetic profiles; four numeric columns in an R data frame | Complete performance figure |
| `Clivus_descriptives.csv` | Rounded aggregate statistics for all 16 measurements (Supplementary Table S2) | Supplementary table; supplied separately from individual-level data |

The first three files must contain exactly the following measurements in the original order:

```text
INTERCLINOID_LENGHT,INTERLACERUM_LENGHT,INTERCONDYLAR_LENGHT,INTRACRANIAL_CLIVUS_LENGHT
```

The original spelling of the column names is retained. There is no ID column. Retain the original row order and unrounded measurement values. Values are in centimetres, and the analysis multiplies them by 10 to obtain millimetres. The extracted observed CSV has MD5 checksum `4ae9816c894b7473b8c5cda5be5dc3df` (line endings can affect this checksum).

## Preparing the synthetic files

The exact original synthetic samples were generated on the complete dataset of 16 measurements. To extract the four sizing measurements without regenerating anything, use `05_Synthetic_Data.R` with `generate <- FALSE` (default). Set `private_dir` to the directory containing the original files:

- `CLIVUS_SYNTHETIC_rsdv.rds`
- `CLIVUS_SYNTHETIC_synthpop.rds`

The script retains four columns only, in the original units and row order, without identifiers. RDS preserves numeric precision. Do not copy the original 16-column files into this repository.

If those samples are unavailable and you are authorized to access the full workbook `CLIVUS_DATA2.xlsx`, set `generate <- TRUE` and set `private_dir` to the folder containing the workbook. The original synthesis uses 16 variables in a fixed order; generating directly from the four-column CSV would not reproduce the original synthetic samples. Matching package versions and RNG settings are required for exact regeneration. Only the four selected columns of each output are exported, and the descriptive table is recomputed from the complete workbook.

Synthetic data are not independent clinical validation data. The unsmoothed CART synthesis samples observed values in terminal nodes, so synthetic data sharing should be reviewed according to the applicable data authorization as well.

The supplied aggregate descriptive table contains the same rounded values as Supplementary Table S2. Lengths are expressed in mm, curves in original units; SD uses the sample standard deviation, skewness and Pearson kurtosis are standardized empirical third and fourth central moments. No individual-level data for the other twelve variables are included.
