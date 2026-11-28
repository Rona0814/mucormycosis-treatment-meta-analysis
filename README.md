# Mucormycosis treatment and mortality meta-analysis

This repository contains aggregate data and analysis code for a systematic review of surgery, combination antifungal therapy, and antifungal treatment timing in mucormycosis. The catalogue contains 261 reports. Of these, 46 contributed to the primary quantitative treatment analyses. The full-text re-extraction contains 1,579 rows across 211 reports. Multiple rows may come from the same study and represent different comparisons, models, or follow-up times. [Study catalogue](studies.csv)

This package reproduces the November 27, 2026 analysis snapshot. The analysis notes describe data provenance and considerations for interpreting the estimates. [Analysis notes](ANALYSIS_NOTES.md)

## Repository contents

| Location | Contents |
| --- | --- |
| [`studies.csv`](studies.csv) | Included-report catalogue with bibliographic metadata, extracted study characteristics, and links between analysis datasets through `Rec_ID` |
| [`dictionary/`](dictionary/) | Definitions of data fields, effect directions, comparison codes, and units |
| [`ANALYSIS_NOTES.md`](ANALYSIS_NOTES.md) | Data provenance and analytical limitations |
| [`main/`](main/) | Primary treatment-analysis inputs, Python code, and archived reference tables |
| [`exploratory/`](exploratory/) | Full-text re-extraction input, R code, exploratory reference tables, and the R cross-check of the primary analysis |
| [`verify.py`](verify.py) | Package integrity and reproduction checks |

The files contain summary-level data taken from published reports. The release copy retains source locators where they were recorded. See the individual analysis guides for column handling and input provenance. [Primary analysis guide](main/README.md) · [Exploratory analysis guide](exploratory/README.md)

## Reproduce the analyses

The primary workflow uses Python. The exploratory workflow and a separate software cross-check use R. Validation used Python 3.9 and R 4.5.3. Run the following from the repository root. The commands write regenerated results under `reproduced/`.

```sh
python3 -m pip install -r requirements.txt
Rscript -e 'install.packages(c("metafor", "dplyr", "tidyr", "ggplot2", "writexl", "svglite"))'

python3 verify.py
python3 main/run.py --output-dir reproduced/main
Rscript exploratory/code/check_primary_in_r.R reproduced/exploratory
Rscript exploratory/code/run_exploratory.R reproduced/exploratory
python3 verify.py --main reproduced/main --exploratory reproduced/exploratory
```

The R comparison refits the same study-level inputs used for the primary Python analyses. Reference results preserve numerical differences between the two implementations. Generated figure appearance can vary with available fonts and software versions. [Primary reference tables](main/reference/) · [R comparison table](exploratory/reference_results/primary_r_vs_python.csv)
