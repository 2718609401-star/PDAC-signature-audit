## s104: 161 篇临床增量 —— 统一口径（方案A，3个不重叠有分期队列）
## 队列 TCGA-PAAD / GSE62452 / GSE57495（GSE183795 重叠剔除；E-MTAB 无分期）
## 同时输出：augmented 固定/重估、stage-only 固定/重估、反向增量
suppressMessages({library(survival); library(qs)})
set.seed(20261215)
proc <- "01_data/processed"

load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD" = file.path(proc,"tcga_paad_expr.qs"),
    "GSE62452"  = file.path(proc,"gse62452_expr.qs"),
    "GSE57495"  = file.path(proc,"gse57495_expr.qs"), NULL)
  if (is.null(f) || !file.exists(f)) return(NULL)
  if (grepl("\\.qs$", f)) qs::qread(f) else readRDS(f)
}
pairs <- read.csv("04_tables/SR_pairs_for_R_v161.csv", stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
clin  <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors=FALSE)
lay   <- read.csv("04_tables/SR_main_layered_v2_161.csv", stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
CO <- c("TCGA-PAAD","GSE62452","GSE57495")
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
    base_aug <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age else if(has_g) Surv(t,e)~stage3+grd else Surv(t,e)~stage3
    full_fix <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age+offset(score_z)
                else if(has_g) Surv(t,e)~stage3+grd+offset(score_z)
                else Surv(t,e)~stage3+offset(score_z)
    full_est <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age+score_z
                else if(has_g) Surv(t,e)~stage3+grd+score_z
                else Surv(t,e)~stage3+score_z
    C_aug <- Cof(base_aug,d)
    C_fix <- Cof(full_fix,d)
    C_est <- Cof(full_est,d)
    C_stage <- Cof(Surv(t,e)~stage3,d)
    C_stage_fix <- Cof(Surv(t,e)~stage3+offset(score_z),d)
    # 反向：score-only vs score+clinical
    C_score <- Cof(Surv(t,e)~score_z,d)
    C_rev <- Cof(if(has_g&&has_a) Surv(t,e)~score_z+stage3+grd+age
                 else if(has_g) Surv(t,e)~score_z+stage3+grd
                 else Surv(t,e)~score_z+stage3, d)
    rows[[length(rows)+1]] <- data.frame(
      pmid=pid, L=L, cohort=co, n=nrow(d), events=sum(d$e),
      C_aug=C_aug, C_fixed=C_fix, C_est=C_est,
      dC_fixed=C_fix-C_aug, dC_est=C_est-C_aug,
      C_stage=C_stage, dC_stage_fix=C_stage_fix-C_stage,
      C_score=C_score, dC_reverse=C_rev-C_score)
  }
}
res <- do.call(rbind,rows)
write.csv(res,"04_tables/SR_W5_unified_161_nooverlap.csv",row.names=FALSE,fileEncoding="UTF-8")

agg <- function(col) {
  m <- aggregate(res[[col]]~res$pmid,FUN=median)
  median(m[[2]],na.rm=TRUE)
}
cat("模型数:",length(unique(res$pmid)),"| 对数:",nrow(res),"\n")
cat(sprintf("aug固定  中位 %.4f 正 %d/%d\n", agg("dC_fixed"), sum(res$dC_fixed>0,na.rm=TRUE),nrow(res)))
cat(sprintf("aug重估  中位 %.4f\n", agg("dC_est")))
cat(sprintf("stage固定 中位 %.4f\n", agg("dC_stage_fix")))
cat(sprintf("反向     中位 %.4f\n", agg("dC_reverse")))
