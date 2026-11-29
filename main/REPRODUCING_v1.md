# Reproducing the T43 analysis

Run the following command from the repository root.

```sh
Rscript main/main.R check
```

This mode runs the T43 study set with maximum-likelihood (ML) estimation of τ² in metafor. The v1 Python script used the ML update equation for τ². Its function and comment labelled that calculation REML. The CID submission uses `Rscript main/main.R final` with REML and Hartung–Knapp inference.

The default output is `main/output/out_check/`. Set `MUCOR_MAIN_OUTPUT` to select an output root. The v1 comparison uses the [archived T43 reference tables](../archive/t43_python/reference/) from [commit 8f38de7](https://github.com/Rona0814/mucormycosis-treatment-meta-analysis/tree/8f38de713c541572da5719847388aa19c60c57f1). The archived Python workflow can also regenerate the historical results.

Run the archived Python entry point from the repository root.

```sh
python3 archive/t43_python/run.py
```

The entry point writes to `archive/t43_python/reproduced/` by default. Pass `--output-dir` to write elsewhere. Install the Python packages in [requirements.txt](../requirements.txt). The paths in the [archived README](../archive/t43_python/README.md) reflect the v1 repository layout. See the repository [analysis notes](../ANALYSIS_NOTES.md) for interpretation limits.

## Acceptance criteria

Align shared rows by construct, analysis or layer, and omitted study for leave-one-out analyses. Match k exactly and compare included study IDs as sets, irrespective of ordering. For leave-one-out rows, derive the included set from the study-level layer after excluding the omitted study. The absolute difference for the pooled odds ratio, Hartung–Knapp (HK) and DerSimonian–Laird (DL) confidence limits, P values, I², and τ² must be at most 0.001 or agree at the recorded T43 precision.

Prediction intervals are documented separately. T43 used the unscaled inverse-variance standard error of the random-effects pooled estimate and t quantiles with k−2 degrees of freedom. The metafor implementation in the new script uses `predict()` with HK inference.

## Observed differences

The table shows the archived v1 value followed by the `check` result with R 4.5.3 and metafor 5.0.1. It records all non-prediction-interval numerical differences above 0.0001 in the shared rows. The largest absolute difference in this table is 0.0008021.

| Daily antifungal delay | k | HK lower 95% limit | HK upper 95% limit | HK P |
| --- | ---: | ---: | ---: | ---: |
| Pooled estimate | 4 | 0.9495 → 0.949284265154 | 1.0503 → 1.050463947438 | 0.9357 → 0.935087918593 |
| Leave out B10 | 3 | 0.9326 → 0.932466197722 | 1.0656 → 1.065800099574 | 0.8610 → 0.860320466494 |
| Leave out R070 | 3 | 0.8952 → 0.895092277978 | 1.1118 → 1.111965182303 | 0.9345 → 0.934239562561 |
| Leave out R078 | 3 | 0.9535 → 0.952832755958 | 1.0548 → 1.055602060393 | 0.8306 → 0.830352325391 |
| Leave out S1295 | 3 | 0.8793 → 0.878905303731 | 1.1248 → 1.125263729896 | 0.8655 → 0.865057797797 |

These five estimates are close to the τ² = 0 boundary. The default metafor run estimated τ² between approximately 6.98 × 10⁻⁷ and 7.93 × 10⁻⁶. In a diagnostic run with a convergence threshold of 1 × 10⁻¹⁰ and a maximum of 1,000 iterations, τ² was between approximately 1.4 × 10⁻¹² and 5.6 × 10⁻¹¹. The diagnostic HK limits and P values then agreed with the archived values at four decimal places. The release script uses the original metafor defaults.

| Other differences | Archived v1 and metafor check |
| --- | --- |
| Categorical antifungal delay (adjusted if available), k = 5 | The DL 95% upper limit is 6.147 → 6.146840886451. The Python calculation used 1.96 and R uses `qnorm(.975)`. |
| Combination antifungal summary | The adjusted, non-severity-adjusted row with k = 0 appears in the T43 archive. |
| Sensitivity analyses | The new script also reports surgery without R070 (k = 39) and combination antifungal therapy without CAN-01247 (k = 8 for the T43 study set). |
| Sensitivity table columns | T43 includes a `Note` column. |
| Surgery zero-cell sensitivity | The study set is identical. The new output lists B04, B12 and B28 at the end. |
