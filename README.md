# Mucormycosis treatment and mortality meta-analysis

This release accompanies the November 29, 2026 CID manuscript analysis. The systematic review includes 270 reports, comprising 261 reports from the earlier search and nine added after the screening audit. The primary treatment analyses draw on 49 reports. Four additional reports contribute only to primary zero-cell sensitivity analyses. [Table 1 study catalogue](studies.csv) · [PRISMA counts](main/data/prisma_counts.csv) · [Screening-audit sources](dictionary/screening_audit_sources.csv)

## Analysis and data provenance

The primary analyses cover surgery, combination antifungal therapy, and antifungal treatment timing. They use restricted maximum likelihood (REML) in R metafor, Hartung–Knapp confidence intervals and tests, Cochran's Q to calculate I², and `predict()` for 95% prediction intervals. The result tables retain the historical `OR` column name for pooled ratio estimates that can include odds ratios and hazard ratios. [Primary methods and data](main/README.md) · [Primary reference results](main/reference/)

For Lu 2024 (CAN-01247), the main combination-therapy analysis uses the up-front adjusted OR of 2.15. The univariable estimates in Table 2 conflict with the group counts in Table 1. The contrasts on the third row of Table 2 (1.29 = 1.55/1.20 and 1.49 = 2.15/1.44, rounded) support exchanging the Upfront and Salvage row labels. The sensitivity analysis uses the published label's estimate of 1.44.

Kajal 2022 (CAN-00087) was excluded. All 30 patients received liposomal amphotericin B monotherapy, 29 underwent surgery, and the mortality model did not converge. [Screening disposition](main/data/prisma_counts.csv)

**Exploratory comparisons added after the PROSPERO amendment** are reported separately. The S1 update loads T45 baseline data and incorporates six screening-audit observations in the analysis script. Four comparisons have revised results. The other eight retain their T45 estimates. [Exploratory methods and source counts](exploratory/README.md) · [S1 reference results](exploratory/reference_results/S1_update_results.csv)

AI-assisted extraction was used. The project lead confirmed second-reviewer verification of the reports added in the screening audit. [Verification scope](REVIEW_STATUS.md) · [Analysis notes](ANALYSIS_NOTES.md)

## Reproduce this release

Validation used Python 3.9.6, R 4.5.3, and metafor 5.0.1. Use Python 3.9–3.11 with the pinned dependencies. Run from the repository root in a Python environment with the dependencies installed. The R setup command preserves an existing metafor 5.0.1 installation and checks for jsonlite, used to generate Figure 3.

```sh
python3 -m pip install -r requirements.txt
Rscript -e 'if (!requireNamespace("metafor", quietly=TRUE) || as.character(packageVersion("metafor")) != "5.0.1") { if (!requireNamespace("remotes", quietly=TRUE)) install.packages("remotes", repos="https://cloud.r-project.org"); remotes::install_version("metafor", version="5.0.1", repos="https://cloud.r-project.org", upgrade="never") }; if (!requireNamespace("jsonlite", quietly=TRUE)) install.packages("jsonlite", repos="https://cloud.r-project.org")'
python3 verify.py --output-dir reproduced
```

The verifier checks the file hashes and study catalogue, runs the formal primary analysis, the historical ML cross-check, and the S1 update, and compares their CSV outputs against the reference tables. It also generates Figures 1–3 and S1 in PNG, PDF, and TIFF. Use an empty output directory. Figure rendering can vary with the available fonts. [Primary commands](main/README.md) · [Exploratory commands](exploratory/README.md) · [Data dictionary](dictionary/README.md)

## Historical analysis

The v1 T43 Python workflow is preserved in [the archive](archive/t43_python/). Its fitted between-study variance corresponds to the maximum likelihood (ML) implementation. The `check` mode of the new R entry point compares the archived T43 inputs and shared results using the documented tolerance. The archived prediction intervals, numerical precision, and table structure differ in the cases listed in the reproduction note. The first public release remains available at its fixed commit. [Reproducing v1](main/REPRODUCING_v1.md) · [Version history](CHANGELOG.md) · [v1 public snapshot](https://github.com/Rona0814/mucormycosis-treatment-meta-analysis/tree/8f38de713c541572da5719847388aa19c60c57f1)
