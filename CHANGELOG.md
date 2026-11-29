# Version history

## v2.0-cid-submission

- Updated the primary analysis from the T43 Python implementation to R metafor REML with Hartung–Knapp intervals and `predict()` prediction intervals.
- Added the November 2026 screening-audit data, updated the PRISMA flow to 270 included reports, and packaged the 49-report primary Table 1. Four further reports contribute only to primary zero-cell sensitivity analyses.
- Used an up-front adjusted OR of 2.15 for CAN-01247 after checking the Table 2 row labels. Retained 1.44 as a sensitivity analysis. Excluded CAN-00087 because the report provides no usable comparative effect estimate.
- Updated Figure S1 with the four changed exploratory comparisons, using the pre-audit T45 baseline and six new observations stored in the script. [Exploratory analysis guide](exploratory/README.md)
- Preserved the T43 Python inputs, code, and reference results under `archive/t43_python/`. The historical ML cross-check documents the tolerated differences in numerical precision, study order, prediction intervals, and table structure. [Reproducing v1](main/REPRODUCING_v1.md)
- Added public source identifiers for the nine screening-audit reports and recorded the project lead's confirmation of second-reviewer verification. [Review status](REVIEW_STATUS.md)

## v1, November 27, 2026

The first public snapshot contained the T43 Python primary analysis and the T45 exploratory results. The fixed commit remains accessible. [v1 public snapshot](https://github.com/Rona0814/mucormycosis-treatment-meta-analysis/tree/8f38de713c541572da5719847388aa19c60c57f1)
