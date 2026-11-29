# CID primary treatment analysis

The primary results use R metafor REML with Hartung–Knapp intervals and tests. I² uses Cochran's Q and 95% prediction intervals use `predict()`. The DerSimonian–Laird columns show comparison estimates. The inputs contain aggregate estimates from published reports. Some pooled estimates include hazard ratios and odds ratios. [Data dictionary](../dictionary/README.md)

| File | Role |
| --- | --- |
| `data/T43_treatment_per_study.csv` | Historical study-level estimates used as the baseline for both analysis modes |
| `data/T43_reextraction_combined.csv` | Baseline extraction and available source locators |
| `data/table1_updated.csv` | Table 1 for 49 studies, identical to the root study catalogue |
| `data/prisma_counts.csv` | PRISMA counts for the prior search and screening audit |
| `main.R` | Primary results and sensitivities. Added study rows and the zero-cell sensitivity inputs are recorded in the script |
| `reference/` | Six formal v3 result tables from Supplementary Table S3 |
| `prisma.py`, `forest.py` | Figure 1 PRISMA flow, Figure 2 pooled estimates, and Figure 3 study-level surgery estimates |

Install the dependencies in the [release README](../README.md). From the repository root, run the following commands.

```sh
Rscript main/main.R final
python3 main/prisma.py
python3 main/forest.py
```

The default output directory is `main/output/`. Set `MUCOR_MAIN_OUTPUT` to choose a different directory. `final` writes CSVs under `out_final/` and the figure scripts write outputs under `fig/`. For the historical ML cross-check and archived Python commands, see [Reproducing v1](REPRODUCING_v1.md).
