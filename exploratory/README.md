# Exploratory analyses and secondary prognostic factors

## Analysis data

`data/analysis_rows.csv` contains all 1,579 T45 extraction rows from 211 reports, including rows with missing or non-analysable estimates. The full-text extraction workflow covered 261 reports. The other 50 reports have zero extraction rows and are represented in the repository's study catalogue. `Rec_ID` links each row to the study catalogue. After identifying the article, use the `Page` and `Table_Figure` fields to find the result and `Row_No` to identify its extraction entry. The data dictionary describes fields, effect measures and comparison codes.

The CSV preserves analysis values, quality-control flags and row order. The GRADE table identifies comparisons introduced by the local protocol amendment. [Analysis notes](../ANALYSIS_NOTES.md)

## Run in R

The exploratory script uses `metafor`, `dplyr`, `tidyr`, `ggplot2`, `writexl` and `svglite`. The primary cross-check uses `metafor` and `dplyr`.

```r
install.packages(c("metafor", "dplyr", "tidyr", "ggplot2", "writexl", "svglite"))
```

Run these commands from the repository root.

```bash
Rscript exploratory/code/run_exploratory.R
Rscript exploratory/code/check_primary_in_r.R
```

The scripts write to `exploratory/outputs/` by default. Each accepts an optional output directory as its first argument. The exploratory script creates the CSV tables, Excel summary and forest plots. The cross-check reads `main/reference/T43_treatment_per_study.csv` and `main/reference/T43_treatment_summary.csv` and writes `primary_r_vs_python.csv`. The T43 Python output supplies the primary manuscript results. The `EX_*` comparisons in the exploratory script reproduce the updated extraction's cross-checks.

Both scripts ran from a clean temporary directory using R 4.5.3, metafor 5.0.1, dplyr 1.2.1, tidyr 1.3.2, ggplot2 4.0.3, writexl 1.5.4 and svglite 2.2.2. All ten generated CSVs matched the reference tables cell for cell. The exploratory run also produced 38 SVG and 38 PNG figures.

## Reference tables

| CSV under `reference_results/` | Rows | Contents |
| --- | ---: | --- |
| `pooled.csv` | 156 | Pooled estimates across comparisons, measures and analysis layers |
| `study_estimates.csv` | 2,743 | Selected estimates for each study and analysis layer, including layers below the pooling threshold |
| `sensitivity.csv` | 99 | Sensitivity analyses produced by the historical script |
| `leave_one_out_summary.csv` | 30 | Summary of leave-one-out analyses |
| `leave_one_out_details.csv` | 814 | Refit results by omitted study |
| `egger.csv` | 19 | Egger test outputs |
| `qualitative_k_lt_3.csv` | 14 | Study estimates for overall layers below the pooling threshold |
| `robins_i_assessment.csv` | 843 | Rule-based risk-of-bias outputs |
| `grade_assessment.csv` | 46 | Rule-based certainty-of-evidence outputs |
| `primary_r_vs_python.csv` | 17 | R refits compared with the primary Python estimates |
