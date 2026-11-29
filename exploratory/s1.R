suppressMessages(library(metafor))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
analysis_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one argument, the output directory.")
output_dir <- if (length(args)) args[[1L]] else file.path(analysis_dir, "outputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
P <- read.csv(file.path(analysis_dir, "reference_results", "study_estimates.csv"),
              fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
lor <- function(a,b,c,d) c(log(a*d/(b*c)), sqrt(1/a+1/b+1/c+1/d))
NEW <- list(
  list(Code="SURG_EXENT", id="CAN-00519", lab="Raj 2024 (CAN-00519)", v=lor(3,11,7,180), site="ROCM"),
  list(Code="ADJ_TRAMB",  id="CAN-00519", lab="Raj 2024 (CAN-00519)", v=lor(10,76,8,125), site="ROCM"),
  list(Code="SURG_ENDO",  id="CAN-01214", lab="Kepenek Kurt 2026 (CAN-01214)", v=lor(4,3,1,1), site="mixed"),
  list(Code="AF_STEPDOWN",id="CAN-01214", lab="Kepenek Kurt 2026 (CAN-01214)", v=lor(5,4,3,1), site="mixed"))
ZC <- list(list(Code="SURG_EXENT", id="CAN-01214", v=lor(1.5,0.5,4.5,2.5)), list(Code="SURG_EXENT", id="CAN-01269", v=lor(1.5,0.5,5.5,14.5)))
fit <- function(y,s){ m<-rma(yi=y,sei=s,method="REML",test="knha",control=list(stepadj=0.5,maxiter=1000)); p<-predict(m)
  c(k=length(y),est=exp(coef(m)[[1]]),lo=exp(m$ci.lb),hi=exp(m$ci.ub),I2=m$I2,pi_lo=exp(p$pi.lb),pi_hi=exp(p$pi.ub)) }
out <- NULL
for (cd in c("SURG_EXENT","ADJ_TRAMB","SURG_ENDO","AF_STEPDOWN")) {
  d <- P[P$Code==cd & P$Layer=="all" & P$Measure=="binary",]
  old <- fit(d$yi,d$se)
  n <- Filter(function(z) z$Code==cd, NEW)
  y <- c(d$yi, sapply(n,function(z) z$v[1])); s <- c(d$se, sapply(n,function(z) z$v[2]))
  new <- fit(y,s)
  out <- rbind(out, data.frame(Code=cd, Analysis="all, T45 (recomputed)", t(round(old,3))), data.frame(Code=cd, Analysis="all, with screening-audit studies", t(round(new,3))))
  if (cd=="SURG_EXENT") {
    z <- Filter(function(q) q$Code==cd, ZC)
    out <- rbind(out, data.frame(Code=cd, Analysis="all + zero-cell (+0.5), with audit studies", t(round(fit(c(y,sapply(z,function(q) q$v[1])), c(s,sapply(z,function(q) q$v[2]))),3))))
    dr <- P[P$Code==cd & P$Layer=="site: ROCM" & P$Measure=="binary",]
    out <- rbind(out, data.frame(Code=cd, Analysis="site: ROCM, with audit studies", t(round(fit(c(dr$yi,n[[1]]$v[1]),c(dr$se,n[[1]]$v[2])),3))))
    out <- rbind(out, data.frame(Code=cd, Analysis="all, without CAN-00519", t(round(old,3))))
  }
}
print(out, row.names=FALSE)
write.csv(out, file.path(output_dir, "S1_update_results.csv"), row.names = FALSE)
saveRDS(NEW, file.path(output_dir, "new.rds"))
