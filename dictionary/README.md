# Data dictionary

[fields.csv](fields.csv) documents the exact header, type or unit, and definition of each column in the packaged data and reference tables. Table paths are relative to the repository root. The blank `column` entry for `archive/t43_python/reference/T43_study_characteristics.csv` represents its unnamed index header. [constructs.csv](constructs.csv) defines the T43 primary treatment constructs and the T45 comparison and prognostic-factor codes. Code definitions give the intended contrast. Use the study's `Exposure`, `Reference`, `Outcome` and `Timepoint` fields for the actual contrast.

## Record identifiers and missing values

- `Rec_ID` identifies a published report. Some reports describe nested populations or share patients. The analysis-specific overlap rules operate on report identifiers. [CID Table 1](../studies.csv) · [Historical catalogue](../archive/t43_python/studies.csv) · [Analysis notes](../ANALYSIS_NOTES.md)
- The historical T42 and T43 extraction tables also retain `S0648`, which was excluded from the final review as a literature-pooled case series. The historical catalogue covers the 261 pre-audit reports. The root Table 1 covers the 49 reports contributing to the CID primary analyses.
- `Rec_ID` plus `Row_No` identifies an exploratory input row. One report can contribute distinct estimates for a contrast, effect type, time point or population. Reference results can repeat a report across layers and measures.
- `N_mucor_roster`, `N_total_extracted` and `N_analysed` correspond to different levels of recording. Their denominators can differ. Counts from outcome-based sampling, such as the B17 cases and sampled survivors, do not estimate a source population's mortality risk.
- Empty fields and legacy `NA`, `NR`, or `NaN` denote unavailable, inapplicable, unreported or uncomputed information as applicable. A numeric zero records an observed count or a rounded display value as appropriate to the column.

## Effect scales and adjustment

- In the four-cell tables, `a_exp_died`, `b_exp_surv`, `c_ref_died`, and `d_ref_surv` count exposed deaths, exposed survivors, reference deaths, and reference survivors, respectively. Interpret these groups using the study's outcome definition. Some primary-analysis inputs treat discharge outcomes such as leaving against medical advice or hospice as part of the mortality endpoint.
- The primary-analysis `OR` header is historical. It labels an exponentiated ratio estimate from inputs that may include ORs and HRs. T45 uses `Effect_type` for the reported metric and `etype` for the software's effect family. Its grouped and per-increment results may include ORs, HRs and RRs. These metrics have distinct interpretations.
- T43 retains a two-estimate crude-only combination-treatment result with no prediction interval. T45 uses a three-estimate minimum for pooling.
- `yi` in the T45 input table stores the derived log ratio, standardized to the coded comparison. In T45 analytical output tables it can also hold a mean difference expressed as deaths minus survivors. Ratio-scale analyses have a null of 1 and mean differences have a null of 0. The T45 qualitative table uses `exp(yi)` for its legacy `ES` column regardless of measure. For any MD row, use `yi`.
- `Cont_unit` preserves the source unit. Age and albumin rescaling rely on recognizable source units. Creatinine units and unrecognized albumin increments can vary, and the size of a contrast such as delay depends on the study's time origin and increment.
- `tdays` ranks reported follow-up times for estimate selection. In-hospital or discharge outcomes are assigned 30 days for ranking. Calendar units can be approximate, and some labels that start with the word “day” have no derived value. `Timepoint` gives the reported endpoint window.
- A severity-adjusted estimate includes at least one qualifying variable from the following domains: ICU admission or mechanical ventilation, SOFA/qSOFA/APACHE/SAPS, disseminated or CNS disease or stage, organ failure/AKI/shock, or COVID-19 hypoxaemia or severity. An exposure that is itself a severity marker requires adjustment for another qualifying marker. The primary-analysis value `time-dependent` marks exposure modelling on the time axis. The severity-adjusted analysis layer selects estimates coded `Y`.

## Quality-control flags in the exploratory input

| Flag | Meaning |
| --- | --- |
| `QC_ci_inconsistent` | The reported effect falls outside the stated interval. |
| `QC_ci_asymmetric` | The stated interval is substantially asymmetric about the effect on the log scale. |
| `QC_flipped` | The sign of the log ratio was flipped to align the analysis direction. |
| `QC_unit_rescaled_x…` | The log ratio and its standard error were rescaled by the displayed factor. |
| `QC_2x2_vs_N` | The recorded cell sum differs from the relevant recorded sample size by more than the program threshold. |
| `QC_2x2_deaths_vs_study` | The recorded cell deaths differ from the study-level deaths by more than the program threshold when population totals align. |
| `QC_2x2_vs_reported_OR` | The count-derived crude OR and the reported crude OR differ by more than the program threshold. |
| `QC_zero_cell` | At least one recorded cell has a count of zero. |
| `QC_median_to_mean_Wan` | The program used or checked a median-and-quartile conversion in preparing a mean difference. |
| `QC_low_confidence` | The extractor coded the row as low confidence. |
| `QC_severity_flag_missing` | The preparation script could not find a Y/N severity code on an adjusted row. |
| `QC_covariates_missing` | The adjusted row has no extracted covariate text. |
| `QC_duplicate_row` | A previous row matched the preparation script's deduplication key. |

Flags record checks or transformations. For example, a row can have a direction flip without a numerical discrepancy. A blank flag field records no triggered check.

## PRISMA count keys

| Key | Definition |
| --- | --- |
| `pm1`, `pm2` | Initial and supplementary PubMed identification counts, respectively. |
| `oth` | Four-database search count, including PubMed, after within-branch deduplication. |
| `dup` | Records in the four-database branch duplicated in the prior PubMed set. |
| `pre_excl`, `pre_conf` | Records removed before screening by document type, and the subset of conference abstracts. |
| `scr_pm`, `scr_oth` | Records screened in the prior PubMed and four-database branches, respectively. |
| `ex_pm` | Prior PubMed title/abstract exclusions. |
| `ex_oth_kw`, `ex_oth_ta` | Four-database exclusions at keyword and title/abstract stages, respectively. |
| `sought_pm`, `sought_oth` | Reports sought for retrieval in each branch. |
| `notret_pm`, `notret_oth` | Reports not retrieved in each branch. |
| `ident`, `screened`, `excluded_ta` | Combined records identified, screened, and excluded at keyword or title/abstract screening, respectively. |
| `sought`, `notret`, `assessed` | Combined reports sought, not retrieved, and assessed in full text, respectively. |
| `ft_excl`, `ft_incl` | Total full-text exclusions and inclusions before overlap exclusion. The rows prefixed `FT exclusion:` list the individual reasons. |
| `overlap`, `review` | Overlapping reports removed after full-text inclusion, and reports in the review after this step. |
| `pooled`, `zerocell` | Reports in the main pooled treatment analyses and reports entering only the zero-cell sensitivity analysis, respectively. |

| Key | Screening-audit definition |
| --- | --- |
| `db_retained` | Number of reports retained before the screening audit. |
| `audit_identified`, `audit_identified_missed_before_fulltext`, `audit_identified_at_retrieval` | All audit records identified, with the stages where they had previously been missed. |
| `audit_removed_duplicate_or_included`, `audit_excluded_ta` | Audit records removed for duplication or prior inclusion, and records excluded by title or abstract, respectively. |
| `audit_sought`, `audit_notret`, `audit_assessed` | Audit reports sought, not retrieved, and assessed in full text, respectively. |
| `audit_ft_excl`, `audit_excl: …`, `audit_included` | Number excluded at full text, counts by reason, and number included, respectively. |
| `review`, `pooled`, `zerocell` | CID release totals of 270 in the review, 49 in the primary quantitative Table 1, and 4 additional reports used only in primary zero-cell sensitivity analyses. |

## Screening-audit provenance

[Screening-audit source list](screening_audit_sources.csv) records the nine audit reports from Supplementary Table S8 with bibliographic identifiers and their role in this release. Match the three audit reports in the primary Table 1 through `Rec_ID` and `Source`. The scripts retain the numerical inputs for these new reports and the screening-audit zero-cell estimates. Exploratory S1 observations are described alongside their analysis. [Primary code](../main/main.R) · [S1 source counts](../exploratory/README.md)
