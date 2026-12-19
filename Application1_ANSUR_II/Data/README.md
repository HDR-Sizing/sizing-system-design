# ANSUR II input data

Place the original male ANSUR II CSV in this directory as `ANSUR_II_MALE_Public.csv`. Do not reorder or filter the observations.

The file used in the original project contains 4,082 rows, excluding the header, and includes `subjectid`, `waistcircumference` and `crotchheight` (mm). The original file's MD5 checksum is:

```
97c30e4c9b67b57d2af186828b574f53
```

In R, the checksum can be checked using `tools::md5sum("data/ANSUR_II_MALE_Public.csv")`. Differences in CSV encoding or line endings may change the checksum even if the data values and row order are unchanged. See the application README for the data sources.
