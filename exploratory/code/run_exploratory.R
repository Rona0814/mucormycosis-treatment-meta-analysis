# Exploratory analyses and secondary prognostic factors (T45).
# Run: Rscript exploratory/code/run_exploratory.R [output-directory]
# Analysis inputs and implementation details are documented in exploratory/README.md.
suppressPackageStartupMessages({library(metafor); library(dplyr); library(tidyr); library(ggplot2); library(writexl)})
set.seed(1)
if (!l10n_info()$`UTF-8`) for (loc in c("en_US.UTF-8", "C.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
analysis_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one argument, the output directory.")
output_dir <- if (length(args)) args[[1L]] else file.path(analysis_dir, "outputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
figure_dir <- file.path(output_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
A <- read.csv(file.path(analysis_dir, "data", "analysis_rows.csv"), fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE, na.strings = c("", "NA"))
for (v in c("analysable", "zero_cell", "uncertain_overlap")) A[[v]] <- as.logical(A[[v]])
for (v in c("Covariates", "Variable_selection", "QC_flags", "Severity_adjusted")) A[[v]] <- ifelse(is.na(A[[v]]), "", A[[v]])
if ("Use" %in% names(A)) A <- A %>% filter(is.na(Use) | Use != "N")
A <- A %>%
  mutate(QC_flags = ifelse(is.na(QC_flags), "", QC_flags), N_analysed = suppressWarnings(as.numeric(N_analysed)),
         sev = ifelse(kind == "adj" & Severity_adjusted == "Y", "Y", "N"),
         prio = case_when(kind == "adj" & sev == "Y" ~ 1, kind == "adj" ~ 2, TRUE ~ 3),
         tdist = ifelse(is.na(tdays), 1e6, abs(tdays - 90)))
KMIN <- 3
DROP_MAIN <- c("R005")                              # subset of S1195 (pulmonary layer only)
PAIR_DROP <- list(c(drop = "S1466", keep = "R136")) # same cohort: keep R136 when both report a code
EXISTING <- c("EX_SURG", "EX_COMB", "EX_TIME_DAY", "EX_TIME_CAT")
D2_SERIOUS <- c("SURG_EARLY", "SURG_REPEAT", "AF_STEPDOWN", "HOST_GLYC", "HOST_IMMUNO")

pick <- function(d) {  # one estimate per study: priority, time point closest to 90 days, largest N
  d %>% arrange(Rec_ID, prio, tdist, desc(N_analysed)) %>% group_by(Rec_ID) %>% slice(1) %>% ungroup()
}
drop_overlap <- function(d, keep_R005 = FALSE) {
  if (!keep_R005) d <- d %>% filter(!Rec_ID %in% DROP_MAIN)
  for (p in PAIR_DROP) if (all(c(p["drop"], p["keep"]) %in% d$Rec_ID)) d <- d %>% filter(Rec_ID != p["drop"])
  d
}
fit <- function(d, yi = "yi", se = "se", measure = "GEN") {
  y <- d[[yi]]; s <- d[[se]]; k <- length(y)
  if (k < KMIN) return(NULL)
  m <- tryCatch(rma(yi = y, sei = s, method = "REML", test = "knha", control = list(stepadj = 0.5, maxiter = 1000)), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  dl <- rma(yi = y, sei = s, method = "DL"); pr <- predict(m)
  tr <- if (measure == "MD") identity else exp
  data.frame(k = k, est = tr(as.numeric(coef(m))), lo = tr(m$ci.lb), hi = tr(m$ci.ub), p = m$pval, dl_est = tr(as.numeric(coef(dl))),
             dl_lo = tr(dl$ci.lb), dl_hi = tr(dl$ci.ub), dl_p = dl$pval, I2 = m$I2, tau2 = m$tau2, pi_lo = tr(pr$pi.lb), pi_hi = tr(pr$pi.ub),
             studies = paste(d$Rec_ID, collapse = " "))
}
evalue <- function(or, lim) {  # common outcome: RR ~ sqrt(OR)
  f1 <- function(rr) { if (is.na(rr)) return(NA); if (rr < 1) rr <- 1/rr; rr + sqrt(rr*(rr - 1)) }
  rr <- sqrt(or); rl <- sqrt(lim)
  c(E_point = f1(rr), E_CI = if ((or < 1 && lim >= 1) || (or > 1 && lim <= 1)) 1 else f1(rl))
}

B <- A %>% filter(analysable | !is.na(md))
codes <- sort(unique(B$Code))
res <- list(); per <- list(); sens <- list(); loo <- list(); egg <- list(); qual <- list()
for (cd in codes) for (ms in c("binary", "per_unit", "MD")) {
  d0 <- B %>% filter(Code == cd)
  d0 <- if (ms == "MD") d0 %>% filter(!is.na(md)) %>% mutate(yi = md, se = md_se, prio = 3) else d0 %>% filter(measure == ms, !is.na(yi), !zero_cell)
  if (nrow(d0) == 0) next
  lab <- d0$Label[1]; grp <- d0$Group[1]
  base <- drop_overlap(d0)
  layers <- list(`all` = pick(base), `adjusted` = pick(base %>% filter(kind == "adj")), `severity-adjusted` = pick(base %>% filter(kind == "adj", sev == "Y")),
                 `crude` = pick(base %>% filter(kind == "crude")))
  allp <- pick(drop_overlap(d0, keep_R005 = TRUE))
  for (s in c("pulmonary", "ROCM", "mixed")) layers[[paste0("site: ", s)]] <- allp %>% filter(site == s) %>% { if (s != "pulmonary") filter(., !Rec_ID %in% DROP_MAIN) else . }
  for (ly in names(layers)) {
    d <- layers[[ly]]; if (nrow(d) == 0) next
    per[[length(per) + 1]] <- d %>% mutate(Layer = ly, Measure = ms) %>% select(Rec_ID, Study_label, Code, Label, Group, Measure, Layer, Exposure, Reference, Effect_type, kind, sev, etype, yi, se, Timepoint, N_analysed, site, uncertain_overlap, QC_flags, Page)
    r <- fit(d, measure = ms)
    if (is.null(r)) { if (ly == "all") qual[[length(qual) + 1]] <- d %>% mutate(Measure = ms, k_layer = nrow(d)); next }
    res[[length(res) + 1]] <- data.frame(Group = grp, Code = cd, Label = lab, Measure = ms, Layer = ly, r)
  }
  d <- layers[["all"]]
  if (nrow(d) >= KMIN) {
    S1 <- list(`OR estimates only` = d %>% filter(etype == "OR"),
               `without possibly overlapping cohorts` = d %>% filter(!uncertain_overlap),
               `Supplementary: excluding rows with specified QC flags` = pick(base %>% filter(!grepl("QC_ci_inconsistent|QC_2x2|QC_low|QC_duplicate", QC_flags))))
    if (ms == "binary") {
      zc <- B %>% filter(Code == cd, measure == "binary", zero_cell, !is.na(yi_cc)) %>% mutate(yi = yi_cc, se = se_cc)
      if (nrow(zc)) S1[["plus zero-cell studies (+0.5)"]] <- pick(drop_overlap(bind_rows(base, zc)))
    }
    for (sn in names(S1)) { r <- fit(S1[[sn]], measure = ms); if (!is.null(r)) sens[[length(sens) + 1]] <- data.frame(Code = cd, Label = lab, Measure = ms, Analysis = sn, r) }
    for (i in seq_len(nrow(d))) { r <- fit(d[-i, ], measure = ms); if (!is.null(r)) loo[[length(loo) + 1]] <- data.frame(Code = cd, Measure = ms, Dropped = d$Rec_ID[i], r) }
    if (nrow(d) >= 10) { m <- rma(yi = d$yi, sei = d$se, method = "REML"); rt <- regtest(m, model = "lm", predictor = "sei")
      egg[[length(egg) + 1]] <- data.frame(Code = cd, Label = lab, Measure = ms, k = nrow(d), intercept = unname(coef(rt$fit)[1]), p = rt$pval) }
  }
}
R <- bind_rows(res); PS <- bind_rows(per); SE <- bind_rows(sens); LO <- bind_rows(loo); EG <- bind_rows(egg); QL <- bind_rows(qual)
if (nrow(R)) {
  ev <- t(mapply(function(o, l, h, m) if (m == "binary") evalue(o, if (o < 1) h else l) else c(E_point = NA, E_CI = NA), R$est, R$lo, R$hi, R$Measure))
  R <- cbind(R, ev)
}
LOS <- if (nrow(LO)) LO %>% group_by(Code, Measure) %>% summarise(k_each = first(k), est_min = min(est), est_max = max(est), p_max = max(p),
                                                                  n_nonsig = sum(p >= 0.05), .groups = "drop") else data.frame()

# ---------- ROBINS-I (treatment) / QUIPS-informed (secondary): Rule-based assessment by report and comparison in the overall layer
U <- PS %>% filter(Layer == "all")
cov2x2 <- A %>% group_by(Rec_ID, Code) %>% summarise(n2 = suppressWarnings(max(suppressWarnings(as.numeric(a_exp_died) + as.numeric(b_exp_surv) + as.numeric(c_ref_died) + as.numeric(d_ref_surv)), na.rm = TRUE)), .groups = "drop")
RB <- U %>% left_join(cov2x2, by = c("Rec_ID", "Code")) %>% left_join(A %>% distinct(Rec_ID, Code, Variable_selection, Covariates) %>% group_by(Rec_ID, Code) %>% slice(1), by = c("Rec_ID", "Code")) %>%
  mutate(trt = !grepl("^S\\d", Code),
         D1 = case_when(kind == "adj" & sev == "Y" ~ "Moderate", kind == "adj" ~ "Serious", TRUE ~ ifelse(trt, "Critical", "Serious")),
         D2 = ifelse(trt, ifelse(Code %in% D2_SERIOUS, "Serious", "Moderate"), "Low"),
         D3 = ifelse(Code %in% c("SURG_EARLY", "EX_TIME_DAY", "EX_TIME_CAT", "SURG_COMPLETE"), "Moderate", "Low"), D4 = "Low",
         cover = ifelse(is.finite(n2) & !is.na(N_analysed) & N_analysed > 0, n2 / N_analysed, NA),
         D5 = case_when(is.na(cover) ~ "NI", cover >= 0.95 ~ "Low", cover >= 0.80 ~ "Moderate", TRUE ~ "Serious"), D6 = "Low",
         D7 = ifelse(kind == "adj" & (Variable_selection %in% c("univariable_screen", "stepwise") | Covariates == ""), "Moderate", "Low"))
lv <- c(Low = 1, Moderate = 2, Serious = 3, Critical = 4)
RB$Overall <- names(lv)[apply(RB[, c("D1", "D2", "D3", "D4", "D5", "D6", "D7")], 1, function(x) max(lv[x[x != "NI"]]))]

# ---------- Rule-based GRADE assessment for the overall and severity-adjusted pooled estimates
G <- R %>% filter(Layer %in% c("all", "severity-adjusted")) %>% rowwise() %>% mutate(
  rob = { ids <- strsplit(studies, " ")[[1]]; o <- RB$Overall[RB$Code == Code & RB$Rec_ID %in% ids]; mean(o %in% c("Serious", "Critical")) },
  trt = !grepl("^S\\d", Code),
  d_rob = ifelse(rob > 0.5, -1, 0),
  d_inc = ifelse(I2 > 50 & !is.na(pi_lo) & ((Measure != "MD" & pi_lo < 1 & pi_hi > 1) | (Measure == "MD" & pi_lo < 0 & pi_hi > 0)), -1, 0),
  d_imp = ifelse((Measure != "MD" & lo < 1 & hi > 1) | (Measure == "MD" & lo < 0 & hi > 0), -1, 0),
  d_ind = ifelse(Code %in% c("SURG_EARLY", "EX_TIME_DAY", "EX_TIME_CAT"), -1, 0),
  d_pub = { e <- EG[EG$Code == Code & EG$Measure == Measure, ]; ifelse(nrow(e) && e$p[1] < 0.10, -1, 0) },
  up = ifelse(Measure == "binary" && d_rob == 0 && d_imp == 0 && (sqrt(est) < 0.5 || sqrt(est) > 2), 1, 0),
  start = 4, score = max(1, min(4, start + d_rob + d_inc + d_imp + d_ind + d_pub + up)),
  Certainty = c("Very low", "Low", "Moderate", "High")[score],
  Label_note = ifelse(trt & !Code %in% EXISTING, "Exploratory comparison added in the local protocol amendment", "")) %>% ungroup()

# ---------- figures
theme_f <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), axis.title.y = element_blank())
save2 <- function(p, name, w, h) { ggsave(file.path(figure_dir, paste0(name, ".svg")), p, width = w, height = h); ggsave(file.path(figure_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white") }
for (i in seq_len(nrow(R))) {
  r <- R[i, ]; if (r$Layer != "all") next
  d <- PS %>% filter(Code == r$Code, Measure == r$Measure, Layer == "all")
  tr <- if (r$Measure == "MD") identity else exp
  d <- d %>% mutate(es = tr(yi), l = tr(yi - 1.96*se), h = tr(yi + 1.96*se), lab = paste0(Study_label, "  (", Effect_type, ifelse(sev == "Y", ", severity-adj", ""), ")")) %>% arrange(es)
  sv <- R %>% filter(Code == r$Code, Measure == r$Measure, Layer == "severity-adjusted")
  pooled <- bind_rows(data.frame(lab = sprintf("Pooled, all (k=%d, I²=%.0f%%)", r$k, r$I2), es = r$est, l = r$lo, h = r$hi),
                      if (nrow(sv)) data.frame(lab = sprintf("Pooled, severity-adjusted (k=%d)", sv$k), es = sv$est, l = sv$lo, h = sv$hi))
  all <- bind_rows(d %>% mutate(type = "study"), pooled %>% mutate(type = "pooled")) %>% mutate(y = rev(seq_len(n())), txt = sprintf("%.2f (%.2f–%.2f)", es, l, h))
  p <- ggplot(all, aes(x = es, y = y)) + geom_vline(xintercept = ifelse(r$Measure == "MD", 0, 1), linetype = 2, colour = "grey50") +
    geom_errorbarh(data = subset(all, type == "study"), aes(xmin = l, xmax = h), height = 0.2) + geom_point(data = subset(all, type == "study"), shape = 15, size = 1.8) +
    geom_point(data = subset(all, type == "pooled"), shape = 18, size = 4, colour = "#1d4e89") + geom_errorbarh(data = subset(all, type == "pooled"), aes(xmin = l, xmax = h), height = 0.3, colour = "#1d4e89") +
    scale_y_continuous(breaks = all$y, labels = all$lab, sec.axis = dup_axis(labels = all$txt)) +
    labs(x = ifelse(r$Measure == "MD", "Mean difference (died − survived)", "OR/HR for death (REML, Hartung–Knapp 95% CI)"),
         title = paste0(r$Label, ifelse(r$Measure == "binary", "", paste0(" [", r$Measure, "]"))),
         subtitle = ifelse(grepl("^S\\d", r$Code) | r$Code %in% EXISTING, "", "Exploratory treatment comparison")) + theme_f
  if (r$Measure != "MD") p <- p + scale_x_log10()
  save2(p, paste0("T45_forest_", r$Code, "_", r$Measure), 7.5, 0.28*nrow(all) + 1.4)
}
mk_summary <- function(sel, name, title) {
  d <- R %>% filter(Layer %in% c("all", "severity-adjusted"), Measure != "MD", sel(Code)) %>%
    mutate(lab = paste0(Label, ifelse(Measure == "per_unit", " (per unit)", ""), " — ", Layer, " (k=", k, ")")) %>% arrange(Group, Label, Measure, Layer) %>% mutate(y = rev(seq_len(n())), txt = sprintf("%.2f (%.2f–%.2f)", est, lo, hi))
  if (!nrow(d)) return(invisible())
  p <- ggplot(d, aes(est, y, colour = Layer)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) + geom_point(shape = 18, size = 3) +
    scale_x_log10() + scale_y_continuous(breaks = d$y, labels = d$lab, sec.axis = dup_axis(labels = d$txt)) + scale_colour_manual(values = c(all = "#1d4e89", `severity-adjusted` = "#b45309")) +
    labs(x = "Pooled OR/HR for death (REML, Hartung–Knapp 95% CI)", title = title, colour = NULL) + theme_f + theme(legend.position = "bottom")
  save2(p, name, 9, 0.28*nrow(d) + 1.6)
}
mk_summary(function(x) grepl("^(SURG|AF|ADJ|HOST)_", x), "T45_summary_forest_new_treatments", "New treatment comparisons (exploratory)")
mk_summary(function(x) grepl("^S\\d", x), "T45_summary_forest_secondary_factors", "Secondary prognostic factors")
mk_summary(function(x) x %in% EXISTING, "T45_summary_forest_primary_comparisons", "Primary treatment comparisons in the full-text re-extraction")

# ---------- write
fmt <- function(x) mutate(x, across(where(is.numeric), ~ signif(.x, 4)))
out <- list(`说明` = data.frame(说明 = c("探索性治疗比较、次要预后因素和主要比较的重提取结果。", "REML + Hartung–Knapp（metafor rma, test='knha'）；DL、I²、τ²、95% PI 同时报告；k≥3 才合并；新增比较均为探索性（本地方案修订后新增）。",
              "Measure: binary = 二分类暴露的比值效应（OR、HR 或 RR）；per_unit = 每单位（年龄按每 1 岁，白蛋白按每 1 g/dL；方向已统一为效应>1=死亡更多）；MD = 死亡组减存活组的均值差。", "EX_* 为主要治疗比较在全文重提取中的对应分析。主要结果见 T43。")),
            `合并结果` = fmt(R), `敏感性分析` = fmt(SE), `留一法汇总` = fmt(LOS), `留一法明细` = fmt(LO), `Egger` = fmt(EG), `定性汇总_k小于3` = QL %>% select(Rec_ID, Code, Label, Measure, Exposure, Reference, Effect_type, yi, se, Timepoint, QC_flags, Page) %>% mutate(ES = exp(yi)) %>% fmt(),
            `逐研究估计` = fmt(PS), `ROBINS-I规则评价` = RB %>% select(Rec_ID, Code, Label, kind, sev, D1, D2, D3, D4, D5, D6, D7, Overall), `GRADE规则评价` = fmt(G))
write_xlsx(out, file.path(output_dir, "exploratory_results.xlsx"))
csv_names <- c(
  `合并结果` = "pooled", `敏感性分析` = "sensitivity",
  `留一法汇总` = "leave_one_out_summary", `留一法明细` = "leave_one_out_details",
  `Egger` = "egger", `定性汇总_k小于3` = "qualitative_k_lt_3",
  `逐研究估计` = "study_estimates", `ROBINS-I规则评价` = "robins_i_assessment",
  `GRADE规则评价` = "grade_assessment"
)
stopifnot(identical(names(out)[-1], names(csv_names)))
for (n in names(csv_names)) {
  write.csv(out[[n]], file.path(output_dir, paste0(csv_names[[n]], ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}
cat(sprintf("pooled layers: %d; sensitivity rows: %d; qualitative (k<3) study rows: %d\n",
            nrow(R), nrow(SE), nrow(QL)))
