# CID 主分析更新（T43 + 补检纳入研究）2026-11-29 v3：CAN-01247 联合用药主分析取 2.15（Table 2 行标签互换已核实），1.44 作敏感性分析
# 方法：metafor REML + Hartung-Knapp；I2 按 Cochran Q（与 T43 一致）；95% PI 按 metafor predict；DL 作对照
# MODE=check 时用 ML 并只用 T43 数据，用于确认本脚本复现 T43 归档结果（T43 Python 实现实际等同 ML 估计 tau2）
args <- commandArgs(TRUE); MODE <- ifelse(length(args)>0, args[1], "final")
suppressMessages(library(metafor))
EST <- if (MODE=="check") "ML" else "REML"
script_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork=TRUE))
T43 <- file.path(script_dir, "data", "")
output_root <- Sys.getenv("MUCOR_MAIN_OUTPUT", unset=file.path(script_dir, "output"))
P <- read.csv(paste0(T43,"T43_treatment_per_study.csv"), fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
X <- read.csv(paste0(T43,"T43_reextraction_combined.csv"), fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
lor <- function(a,b,c,d) c(log(a*d/(b*c)), sqrt(1/a+1/b+1/c+1/d))
lr  <- function(e,l,h) c(log(e), (log(h)-log(l))/(2*qnorm(.975)))
row <- function(id, v, kind, sev, et, expo, site, cons, layers) do.call(rbind, lapply(layers, function(L)
  data.frame(Rec_ID=id, yi=v[1], se=v[2], kind=kind, sev=sev, usable="Y", etype=et, exposure=expo, site=site,
             rank=ifelse(kind=="crude",1,0), Construct=cons, Layer=L, ES=exp(v[1]), lo=exp(v[1]-1.96*v[2]), hi=exp(v[1]+1.96*v[2]))))
A <- "all (adjusted if available)"; ADJ <- "adjusted estimates only"; SEV <- "severity-adjusted only"; CR <- "crude only"
NOV <- "all, without uncertain-overlap studies"
new <- rbind(
 # CAN-01247 Kaur? 见 Table1；手术 aOR 0.44 (0.14-1.36)，粗 OR 0.49 (0.18-1.31)，Table 2
 row("CAN-01247", lr(0.44,0.14,1.36), "adj","Y","OR","surgery (multivariable)","other/mixed","surgery", c(A,ADJ,SEV,"site: other/mixed")),
 row("CAN-01247", lr(0.49,0.18,1.31), "crude","N","OR","surgery (univariable)","other/mixed","surgery", CR),
 row("CAN-00349", lor(1,11,7,28), "crude","N","OR","surgical treatment","pulmonary","surgery", c(A,CR,"site: pulmonary")),
 row("CAN-03920", lor(2,62,2,4), "crude","N","OR","surgical debridement","ROCM","surgery", c(A,CR,"site: ROCM",NOV)),
 # 联合：CAN-01247 up-front aOR 2.15 (0.61-7.66)。原文 Table 2 的 Upfront/Salvage 行标签互换：
 #   单因素 OR 与 Table 1 计数相反；upfront vs salvage 行 1.29 = 1.55/1.20、1.49 = 2.15/1.44 只在互换后成立。粗估用 Table 1 计数 15/29 vs 6/18
 row("CAN-01247", lr(2.15,0.61,7.66), "adj","Y","OR","up-front combination (multivariable)","other/mixed","combination_af", c(A,ADJ,SEV)),
 row("CAN-01247", lor(15,29,6,18), "crude","N","OR","up-front combination (Table 1 counts)","other/mixed","combination_af", CR),
 row("CAN-00349", lor(3,20,5,19), "crude","N","OR","combination antifungal","pulmonary","combination_af", c(A,CR)))
D <- if (MODE=="check") P else rbind(P, new)
fit <- function(d, label, cons, extra=list()) {
  d <- d[!is.na(d$yi),]; k <- nrow(d)
  if (k < 2) return(data.frame(Analysis=label, Construct=cons, Studies=paste(d$Rec_ID,collapse=" "), k=k, OR=NA,HK_lo=NA,HK_hi=NA,HK_P=NA,DL_OR=NA,DL_lo=NA,DL_hi=NA,DL_P=NA,I2=NA,tau2=NA,PI_lo=NA,PI_hi=NA))
  f <- rma(yi, sei=se, data=d, method=EST, test="knha"); g <- rma(yi, sei=se, data=d, method="DL"); p <- predict(f)
  I2 <- max(0, (f$QE-(k-1))/f$QE)*100
  data.frame(Analysis=label, Construct=cons, Studies=paste(d$Rec_ID,collapse=" "), k=k, OR=exp(f$b[1]), HK_lo=exp(f$ci.lb), HK_hi=exp(f$ci.ub), HK_P=f$pval,
    DL_OR=exp(g$b[1]), DL_lo=exp(g$ci.lb), DL_hi=exp(g$ci.ub), DL_P=g$pval, I2=I2, tau2=f$tau2, PI_lo=exp(p$pi.lb), PI_hi=exp(p$pi.ub))
}
L <- function(cons, lay) D[D$Construct==cons & D$Layer==lay,]
# ---- 1. 各分析层
lays <- unique(P[,c("Construct","Layer")])
SUM <- do.call(rbind, lapply(seq_len(nrow(lays)), function(i) fit(L(lays$Construct[i], lays$Layer[i]), lays$Layer[i], lays$Construct[i])))
names(SUM)[1] <- "Layer"
# ---- 2. 敏感性分析
sa <- L("surgery",A); cr <- L("surgery",CR); ad <- L("surgery",ADJ); sv <- L("surgery",SEV)
hr_rep <- do.call(rbind, lapply(seq_len(nrow(sa)), function(i) { r <- sa[i,]; if (r$etype!="HR") return(r)
  c2 <- cr[cr$Rec_ID==r$Rec_ID & cr$etype=="OR",]; if (nrow(c2)) c2[1,] else NULL }))
zc <- function(a,b,c,d) lor(a+.5,b+.5,c+.5,d+.5)
zrows <- data.frame(Rec_ID=c("B04","B12","B28"), yi=NA, se=NA)
z <- rbind(zc(0,4,22,4), zc(7,73,27,0), zc(10,18,2,0)); zrows$yi <- z[,1]; zrows$se <- z[,2]
if (MODE!="check") { zz <- zc(6,5,2,0); zrows <- rbind(zrows, data.frame(Rec_ID="CAN-01214", yi=zz[1], se=zz[2])) }
b14r <- cr; b14r$yi[b14r$Rec_ID=="B14"] <- -b14r$yi[b14r$Rec_ID=="B14"]
ca <- L("combination_af",A)
SEN <- rbind(
 fit(hr_rep, "Surgery, all, OR only (HR replaced by crude 2x2 OR where available)","surgery"),
 fit(sa[sa$etype!="HR",], "Surgery, all, OR only (studies reporting any HR removed)","surgery"),
 fit(ad[ad$etype=="OR",], "Surgery, adjusted only, aOR only","surgery"),
 fit(ad[ad$etype=="HR",], "Surgery, adjusted only, aHR only","surgery"),
 fit(sv[sv$etype=="OR",], "Surgery, severity-adjusted, aOR only","surgery"),
 fit(sv[sv$etype=="HR",], "Surgery, severity-adjusted, aHR only","surgery"),
 fit(cr[cr$etype=="OR",], "Surgery, crude only, OR only","surgery"),
 fit(sa[sa$Rec_ID!="B14",], "Surgery, all, without B14","surgery"),
 fit(ad[ad$Rec_ID!="B14",], "Surgery, adjusted only, without B14","surgery"),
 fit(cr[cr$Rec_ID!="B14",], "Surgery, crude only, without B14","surgery"),
 fit(b14r, "Surgery, crude only, B14 2x2 reversed (table labels taken literally)","surgery"),
 fit(sa[sa$Rec_ID!="R070",], "Surgery, all, without R070 (time-dependent analysis)","surgery"),
 fit(rbind(sa[,c("Rec_ID","yi","se")], zrows), "Surgery, all + zero-cell studies (0.5 continuity correction)","surgery"),
 fit(ca[ca$Rec_ID!="B09",], "Combination, all, without B09","combination_af"),
 fit(ca[ca$etype=="OR",], "Combination, all, OR only","combination_af"),
 fit(ca[ca$Rec_ID!="S0867",], "Combination, all, without S0867","combination_af"),
 fit(ca[ca$Rec_ID!="CAN-01247",], "Combination, all, without CAN-01247","combination_af"),
 fit(ca[!ca$Rec_ID %in% c("B09","S0867"),], "Combination, all, without S0867 and B09","combination_af"))
if (MODE!="check") {
  alt <- ca; v <- lr(1.44,0.29,7.23); alt$yi[alt$Rec_ID=="CAN-01247"] <- v[1]; alt$se[alt$Rec_ID=="CAN-01247"] <- v[2]
  cs <- L("combination_af",SEV); alt2 <- cs; alt2$yi[alt2$Rec_ID=="CAN-01247"] <- v[1]; alt2$se[alt2$Rec_ID=="CAN-01247"] <- v[2]
  SEN <- rbind(SEN,
   fit(sa[!sa$Rec_ID %in% new$Rec_ID,], "Surgery, all, gap-search studies removed (= T43 set)","surgery"),
   fit(sa[sa$Rec_ID!="CAN-03920",], "Surgery, all, without CAN-03920","surgery"),
   fit(alt, "Combination, all, CAN-01247 up-front aOR 1.44 (published row label)","combination_af"),
   fit(alt2, "Combination, severity-adjusted, CAN-01247 up-front aOR 1.44 (published row label)","combination_af"),
   fit(ca[!ca$Rec_ID %in% new$Rec_ID,], "Combination, all, gap-search studies removed (= T43 set)","combination_af"))
}
# ---- 3. 留一法
loo_l <- list(c("surgery",A),c("surgery",ADJ),c("surgery",SEV),c("surgery","site: ROCM"),c("combination_af",A),c("af_timing","per-day estimates"))
LOO <- do.call(rbind, lapply(loo_l, function(x) { d <- L(x[1],x[2]); do.call(rbind, lapply(d$Rec_ID, function(id) {
  r <- fit(d[d$Rec_ID!=id,], x[2], x[1]); names(r)[1] <- "Layer"; cbind(r[,1:2], Dropped=id, r[,4:16]) })) }))
# ---- 4. Egger
eg <- function(d, lab) { f <- rma(yi, sei=se, data=d, method="FE"); t <- regtest(f, model="lm"); m <- lm(I(d$yi/d$se) ~ I(1/d$se))
  data.frame(Layer=lab, k=nrow(d), Egger_intercept=round(coef(m)[1],3), SE=round(summary(m)$coef[1,2],3), P=round(summary(m)$coef[1,4],4)) }
EGG <- rbind(eg(sa,"Surgery, all (adjusted if available)"), eg(cr,"Surgery, crude only"), eg(ad,"Surgery, adjusted estimates only"))
if (nrow(ca) >= 10) EGG <- rbind(EGG, eg(ca, "Combination, all (adjusted if available)"))
# ---- 5. E 值（常见结局：RR ≈ sqrt(OR)）
ev <- function(or) { rr <- 1/sqrt(or); round(rr + sqrt(rr*(rr-1)),2) }
EV <- do.call(rbind, lapply(c(A,ADJ,SEV), function(l) { s <- SUM[SUM$Construct=="surgery" & SUM$Layer==l,]
  data.frame(Layer=l, k=s$k, OR=round(s$OR,4), HK_hi=round(s$HK_hi,4), E_point=ev(s$OR), E_CI=ev(s$HK_hi)) }))
od <- file.path(output_root, paste0("out_", MODE))
dir.create(od, showWarnings=FALSE, recursive=TRUE)
w <- function(x, f) write.csv(x, file.path(od,f), row.names=FALSE, fileEncoding="UTF-8")
w(SUM,"treatment_summary.csv"); w(SEN,"sensitivity.csv"); w(LOO,"loo.csv"); w(EGG,"egger.csv"); w(EV,"evalues.csv"); w(D,"treatment_per_study.csv")
cat(MODE, EST, "done\n")
