# T43 main treatment analyses

From the package root, run `python3 main/run.py`. Regenerated CSV and PNG files are written to `main/reproduced/`. Use `--output-dir` to select another directory. The archived inputs and results stay separate from the regenerated files.

The scripts were tested with Python 3.9, NumPy 1.26.4, pandas 2.3.3, SciPy 1.10.1, and matplotlib 3.9.4. `data/` contains the earlier T42 analysis inputs and fields required to regenerate the T43 tables. `reference/` contains the archived T43 analysis tables for comparison. The T43 combined extraction table is regenerated from the T42 inputs. `code/T37_treatment_meta.py` is the historical template used by `T43_analysis.py`.

The data include published study-level summary statistics and available table, page, or section locators. Coding and numeric analysis rules follow the archived T43 run.

The flow diagram is rendered from recorded aggregate counts. The 4,035-record branch represents the deduplicated four-database search, including a PubMed export. ROBINS-I and GRADE tables are rule-based assessments. [Analysis notes](../ANALYSIS_NOTES.md)

An isolated run matched all 14 archived CSV tables. The study-level estimates table had differences in printed floating-point digits only (219 rows; numerical comparison used relative and absolute tolerances of 10⁻¹²). The other 13 CSV files were byte-for-byte identical. The run also generated three PNG figures.
