# Refit the primary T43 estimates in R and compare with the archived Python results.
# Run: Rscript exploratory/code/check_primary_in_r.R [output-directory]
# This cross-check does not replace the primary results.
suppressPackageStartupMessages({library(metafor); library(dplyr)})
if (!l10n_info()$`UTF-8`) for (loc in c("en_US.UTF-8", "C.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
analysis_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one argument, the output directory.")
output_dir <- if (length(args)) args[[1L]] else file.path(analysis_dir, "outputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
primary_ref <- file.path(dirname(analysis_dir), "archive", "t43_python", "reference")
P <- read.csv(file.path(primary_ref, "T43_treatment_per_study.csv"), fileEncoding = "UTF-8-BOM")
S <- read.csv(file.path(primary_ref, "T43_treatment_summary.csv"), fileEncoding = "UTF-8-BOM")
out <- P %>% group_by(Construct, Layer) %>% group_modify(function(d, k) {
  if (nrow(d) < 2) return(data.frame(k_R = nrow(d)))
  m  <- rma(yi = yi, sei = se, data = d, method = "REML", test = "knha")
  md <- rma(yi = yi, sei = se, data = d, method = "DL")
  pr <- if (nrow(d) >= 3) predict(m, transf = exp) else NULL
  data.frame(k_R = nrow(d), OR_R = exp(coef(m)), HK_lo_R = exp(m$ci.lb), HK_hi_R = exp(m$ci.ub), HK_P_R = m$pval,
             DL_OR_R = exp(coef(md)), DL_lo_R = exp(md$ci.lb), DL_hi_R = exp(md$ci.ub), I2_R = m$I2, tau2_R = m$tau2,
             PI_lo_R = if (is.null(pr)) NA else pr$pi.lb, PI_hi_R = if (is.null(pr)) NA else pr$pi.ub)
}) %>% ungroup()
cmp <- S %>% select(Construct, Layer, k, OR, HK_lo, HK_hi, HK_P, DL_OR, I2, tau2, PI_lo, PI_hi) %>% inner_join(out, by = c("Construct", "Layer")) %>%
  mutate(diff_OR = abs(OR - OR_R), diff_lo = abs(HK_lo - HK_lo_R), diff_hi = abs(HK_hi - HK_hi_R), diff_I2 = abs(I2 - I2_R),
         diff_PI_lo = abs(PI_lo - PI_lo_R), match_2dp = round(OR, 2) == round(OR_R, 2) & round(HK_lo, 2) == round(HK_lo_R, 2) & round(HK_hi, 2) == round(HK_hi_R, 2))
write.csv(cmp, file.path(output_dir, "primary_r_vs_python.csv"), row.names = FALSE)
print(cmp %>% transmute(Construct, Layer, k, Py = sprintf("%.2f (%.2f-%.2f)", OR, HK_lo, HK_hi), R = sprintf("%.2f (%.2f-%.2f)", OR_R, HK_lo_R, HK_hi_R),
                        I2py = round(I2, 1), I2R = round(I2_R, 1), PIpy = sprintf("%.2f-%.2f", PI_lo, PI_hi), PIR = sprintf("%.2f-%.2f", PI_lo_R, PI_hi_R), match_2dp), width = 200)
cat("max |diff OR| =", max(cmp$diff_OR, na.rm = TRUE), " max |diff CI| =", max(c(cmp$diff_lo, cmp$diff_hi), na.rm = TRUE), "\n")
