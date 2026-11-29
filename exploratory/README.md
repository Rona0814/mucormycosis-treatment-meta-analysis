# Exploratory analyses and secondary prognostic factors

## Analysis data

`data/analysis_rows.csv` contains all 1,579 T45 extraction rows from 211 reports, including rows with missing or non-analysable estimates. The full-text extraction workflow covered 261 reports. The other 50 reports have zero extraction rows and remain in the archived T45 study catalogue. `Rec_ID` links each row to that catalogue. After identifying the article, use the `Page` and `Table_Figure` fields to find the result and `Row_No` to identify its extraction entry. The data dictionary describes fields, effect measures and comparison codes. [Archived study catalogue](../archive/t43_python/studies.csv)

The CSV preserves analysis values, quality-control flags and row order. The GRADE table identifies comparisons introduced by the local protocol amendment. [Analysis notes](../ANALYSIS_NOTES.md)

## Reproduce the T45 baseline

The exploratory script uses `metafor`, `dplyr`, `tidyr`, `ggplot2`, `writexl` and `svglite`. The primary cross-check uses `metafor` and `dplyr`.

```r
install.packages(c("metafor", "dplyr", "tidyr", "ggplot2", "writexl", "svglite"))
```

Run these commands from the repository root.

```bash
Rscript exploratory/code/run_exploratory.R
Rscript exploratory/code/check_primary_in_r.R
```

The scripts write to `exploratory/outputs/` by default. Each accepts an optional output directory as its first argument. The exploratory script creates the CSV tables, Excel summary and forest plots. The cross-check reads the T43 per-study and summary tables in `archive/t43_python/reference/` and writes `primary_r_vs_python.csv`. The archived T43 Python output supplied the v1 primary results. The `EX_*` comparisons in the exploratory script reproduce the updated extraction's cross-checks.

Both scripts ran from a clean temporary directory using R 4.5.3, metafor 5.0.1, dplyr 1.2.1, tidyr 1.3.2, ggplot2 4.0.3, writexl 1.5.4 and svglite 2.2.2. All ten generated CSVs matched the reference tables cell for cell. The exploratory run also produced 38 SVG and 38 PNG figures.

## Exploratory comparisons added after the PROSPERO amendment

Supplementary Figure S1 includes 12 exploratory comparisons. Four comparisons incorporate reports identified by the November 2026 screening audit. The updated models use REML with Hartung–Knapp confidence intervals. The remaining eight comparisons retain the T45 pooled estimates.

Run from the repository root after installing the R and Python dependencies.

```bash
Rscript exploratory/s1.R
python3 exploratory/figS1.py
```

Both commands accept an optional output directory as their first argument. Use the same directory for both commands. The default is `exploratory/outputs/`. The R script writes `S1_update_results.csv` and `new.rds`. The Python script uses the generated CSV and creates PNG, PDF and TIFF files in the `fig/` subdirectory. It uses Inter when available and falls back to a sans-serif font.

### Source and validation

The first script reads the pre-audit T45 per-study estimates. The figure script also reads the pre-audit T45 pooled estimates for the eight unchanged comparisons. Both distributed input files come from public commit `8f38de7`. Their SHA-256 values differ from the internal source exports used to generate the S1 reference result. [Archived inputs](https://github.com/Rona0814/mucormycosis-treatment-meta-analysis/tree/8f38de713c541572da5719847388aa19c60c57f1/exploratory/reference_results)

| Input in `reference_results/` | Data rows | Internal source SHA-256 | Distributed SHA-256 |
| --- | ---: | --- | --- |
| `study_estimates.csv` | 2,743 | `ecdbd7630cc146edf5a9996b98b05bf7b13dbfea357b8202c04ca3d79c510a36` | `802a6058af14596a93e39b22f8de32ec55a92f4bb5d647bc3f8782800000a0b6` |
| `pooled.csv` | 156 | `62224ffba1028183cc134a5e7a752b735952b74ab780f0df88946fda8885a672` | `6c5c1631230acc487517bc1cc7d62a6be8e5d1ec92aab9bc2b68956a393e9547` |

The `Group` column contains the only value differences across columns shared by the earlier local release package and the distributed input files. The distributed per-study file also omits the local `Quote` column. The S1 scripts use neither field. With the distributed inputs, all 99 data cells matched the S1 reference CSV exactly.

The six records below enter the analysis from `s1.R`. The counts are reported as deaths/survivors before continuity correction. The two exenteration zero-cell records enter the sensitivity analysis with 0.5 added to each cell.

| Study | Comparison | Exposed deaths/survivors | Comparator deaths/survivors | Analysis |
| --- | --- | ---: | ---: | --- |
| Raj 2024 (CAN-00519) | Orbital exenteration vs none | 3/11 | 7/180 | Main exploratory pool |
| Raj 2024 (CAN-00519) | Retrobulbar amphotericin B (TRAMB) | 10/76 | 8/125 | Main exploratory pool |
| Kepenek Kurt 2026 (CAN-01214) | Endoscopic vs open surgery | 4/3 | 1/1 | Main exploratory pool |
| Kepenek Kurt 2026 (CAN-01214) | Step-down to oral azole | 5/4 | 3/1 | Main exploratory pool |
| Kepenek Kurt 2026 (CAN-01214) | Orbital exenteration vs none | 1/0 | 4/2 | Zero-cell sensitivity analysis |
| Kumari 2021 (CAN-01269) | Orbital exenteration vs none | 1/0 | 5/14 | Zero-cell sensitivity analysis |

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
| `S1_update_results.csv` | 11 | T45 baseline refits and updated results for four comparisons, with exenteration sensitivity analyses |
