# ANSUR II input data

The original male ANSUR II dataset is automatically downloaded by
`01_Sizing.R` from the OPEN Design Lab at Penn State University
and saved in this directory.

Alternatively, the dataset can be downloaded manually from:

https://tools.openlab.psu.edu/publicData/ANSUR_II_MALE_Public.csv

## Input file

- Filename: `ANSUR_II_MALE_Public.csv`
- Format: CSV with column headers
- Number of observations: 4,082
- Population: Male ANSUR II participants

## Required variables

| Variable | Description | Unit |
|---|---|---|
| `subjectid` | Subject identifier | — |
| `waistcircumference` | Waist circumference | mm |
| `crotchheight` | Crotch height | mm |

The remaining variables in the original dataset are not used.

The original row order must be preserved to reproduce the
training/test split reported in the manuscript.

## File checksum

MD5 checksum of the original CSV file:

`97c30e4c9b67b57d2af186828b574f53`

The checksum can be verified in R using:

    tools::md5sum("data/ANSUR_II_MALE_Public.csv")

Differences in encoding or line endings may change the checksum
even when the data values and row order remain unchanged.
