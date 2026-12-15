## s79: W5 全量临床增量 —— 系数锁定版（回应审稿人 B1）
## 与 s43_W5_sweep.R 完全相同的样本、基因、基线、筛选条件，
## 唯一区别：signature 系数固定（offset，beta=1），不重估。
suppressMessages({library(survival); library(qs)})
set.seed(20261209)
proc <- "01_data/processed"

load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD" = file.path(proc,"tcga_paad_expr.qs"),
    "GSE62452"  = file.path(proc,"gse62452_expr.qs"),
    "GSE57495"  = file.path(proc,"gse57495_expr.qs"),
    "GSE183795" = file.path(proc,"gse183795_symbol.rds"), NULL)
  if (is.null(f) || !file.exists(f)) return(NULL)
  if (grepl("\\.qs$", f)) qread(f) else readRDS(f)
}
pairs <- read.csv("04_tables/SR_pairs_for_R_v161.csv", stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
clin  <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors=FALSE)
lay   <- read.csv("04_tables/SR_main_layered_v2_161.csv", stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
CO <- c("TCGA-PAAD","GSE183795","GSE62452","GSE57495")
M <- lapply(CO, load_expr); names(M) <- CO
mk_stage <- function(s){s<-toupper(trimws(s));o<-rep(NA_character_,length(s));o[s %in% c("I","II")]<-s[s %in% c("I","II")];o[s %in% c("III","IV")]<-"III-IV";factor(o,levels=c("I","II","III-IV"))}
Cof <- function(f,d){fit<-try(coxph(f,data=d),silent=TRUE);if(inherits(fit,"try-error"))return(NA_real_);as.numeric(concordance(fit)$concordance)}

rows <- list()
for (pid in unique(lay$pmid)) {
  sub <- pairs[pairs$pmid==pid,]; if(nrow(sub)<2) next
  g <- unique(sub$gene); if(length(g)<3) next
  b <- sub$coef[match(g,sub$gene)]
  L <- lay$L_final[lay$pmid==pid][1]
  for (co in CO) {
    m <- M[[co]]; if(is.null(m)) next
    av <- g %in% rownames(m); if(mean(av)<0.8) next
    gg <- g[av]; bb <- b[av]; x <- m[gg,,drop=FALSE]
    v <- apply(x,1,var,na.rm=TRUE); k <- is.finite(v)&v>0; if(sum(k)<3) next
    z <- t(scale(t(x[k,,drop=FALSE])))
    sc <- as.numeric(colSums(z*bb[k])); names(sc)<-colnames(m)
    d <- clin[clin$cohort==co & !is.na(clin$stage) & clin$stage!="",]
    if(nrow(d)<15) next
    d$score <- sc[match(d$sample_id,names(sc))]
    d <- d[!is.na(d$score)&!is.na(d$os_months)&d$os_months>0,]
    if(nrow(d)<40||sum(d$os_event)<20) next
    d$stage3 <- mk_stage(d$stage); d<-d[!is.na(d$stage3),]
    if(nrow(d)<40||sum(d$os_event)<20) next
    if(length(unique(d$stage3))<2) next
    d$score_z <- as.numeric(scale(d$score)); d$t<-d$os_months; d$e<-d$os_event
    d$grd <- ifelse(d$grade %in% c("G1","G2"),"G1-2",ifelse(d$grade %in% c("G3","G4"),"G3-4",NA))
    d$grd <- factor(d$grd,levels=c("G1-2","G3-4"))
    has_g <- sum(!is.na(d$grd))>=40 && length(unique(na.omit(d$grd)))==2
    has_a <- "age" %in% names(d) && sum(!is.na(d$age))>=40
    # 与 s43 完全相同的三档基线：stage only / stage+grade / stage+grade+age
    base_f <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age else if(has_g) Surv(t,e)~stage3+grd else Surv(t,e)~stage3
    cs0 <- Cof(base_f,d)
    # 固定系数：offset(score_z)，beta 锁为 1
    full_f <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age+offset(score_z)
              else if(has_g) Surv(t,e)~stage3+grd+offset(score_z)
              else Surv(t,e)~stage3+offset(score_z)
    cs_fixed <- Cof(full_f,d)
    # 重估（对照，与 s43 一致）
    full_est <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age+score_z
                else if(has_g) Surv(t,e)~stage3+grd+score_z
                else Surv(t,e)~stage3+score_z
    cs_est <- Cof(full_est,d)
    bl <- if(has_g&&has_a) "stage+grade+age" else if(has_g) "stage+grade" else "stage only"
    rows[[length(rows)+1]] <- data.frame(
      pmid=pid, L=L, cohort=co, n=nrow(d), events=sum(d$e), base=bl,
      C_base=cs0, C_fixed=cs_fixed, C_est=cs_est,
      dC_fixed=cs_fixed-cs0, dC_est=cs_est-cs0)
  }
}
res <- do.call(rbind,rows)
write.csv(res,"04_tables/SR_W5_fixed_vs_reestimated_161.csv",row.names=FALSE,fileEncoding="UTF-8")

cat("模型数:",length(unique(res$pmid)),"| 模型-队列对:",nrow(res),"\n\n")
agg <- aggregate(cbind(dC_fixed,dC_est)~pmid,data=res,FUN=median)
cat("=== 模型级中位（每模型先跨队列中位，再跨模型中位）===\n")
cat(sprintf("  固定系数 dC 中位: %.4f\n", median(agg$dC_fixed)))
cat(sprintf("  重估系数 dC 中位: %.4f\n", median(agg$dC_est)))
cat(sprintf("  固定系数正值: %d/%d\n", sum(agg$dC_fixed>0),nrow(agg)))
cat(sprintf("  重估系数正值: %d/%d\n", sum(agg$dC_est>0),nrow(agg)))
d <- agg$dC_est-agg$dC_fixed
cat(sprintf("  两者之差(重估-固定)中位: %.4f | 重估更高的模型: %d/%d\n\n", median(d),sum(d>0),nrow(agg)))
cat("=== pair 级中位 ===\n")
cat(sprintf("  固定 %.4f | 重估 %.4f\n", median(res$dC_fixed,na.rm=TRUE),median(res$dC_est,na.rm=TRUE)))
