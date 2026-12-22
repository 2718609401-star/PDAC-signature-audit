## s104b: clinical increment on the 159-model set with COMMON COMPLETE CASES
## All comparisons for a model-cohort use the same patient set.
suppressMessages({library(survival); library(qs)})
set.seed(20261215)
proc <- "01_data/processed"

load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD" = file.path(proc,"tcga_paad_expr.qs"),
    "GSE62452"  = file.path(proc,"gse62452_expr.qs"),
    "GSE57495"  = file.path(proc,"gse57495_expr.qs"), NULL)
  if (is.null(f) || !file.exists(f)) return(NULL)
  qs::qread(f)
}
pairs <- read.csv("04_tables/SR_pairs_for_R_v159_20261222.csv", stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
s4 <- read.csv("04_tables/s4_flags_159_20261222.csv", stringsAsFactors=FALSE)
clin <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
CO <- c("TCGA-PAAD","GSE62452","GSE57495")
M <- lapply(CO, load_expr); names(M) <- CO
mk_stage <- function(s){s<-toupper(trimws(s));o<-rep(NA_character_,length(s));o[s %in% c("I","II")]<-s[s %in% c("I","II")];o[s %in% c("III","IV")]<-"III-IV";factor(o,levels=c("I","II","III-IV"))}
Cof <- function(f,d){fit<-try(coxph(f,data=d),silent=TRUE);if(inherits(fit,"try-error"))return(NA_real_);as.numeric(concordance(fit)$concordance)}

rows <- list()
for (pid in s4$id) {
  sub <- pairs[pairs$pmid==pid,]; if(nrow(sub)<2) next
  g <- unique(sub$gene); if(length(g)<3) next
  b <- sub$coef[match(g,sub$gene)]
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
    d$grd <- ifelse(d$grade %in% c("G1","G2"),"G1-2",ifelse(d$grade %in% c("G3","G4"),"G3-4",NA))
    d$grd <- factor(d$grd,levels=c("G1-2","G3-4"))
    has_g <- sum(!is.na(d$grd))>=40 && length(unique(na.omit(d$grd)))==2
    has_a <- "age" %in% names(d) && sum(!is.na(d$age), na.rm=TRUE)>=40
    # ---- common complete-case set: same patients for every model below ----
    vars <- c("os_months","os_event","stage3","score")
    if(has_g) vars <- c(vars,"grd")
    if(has_a) vars <- c(vars,"age")
    keep <- complete.cases(d[,vars])
    n0 <- nrow(d); d <- d[keep,]
    if(nrow(d)<40||sum(d$os_event)<20) next
    if(length(unique(d$stage3))<2) next
    d$score_z <- as.numeric(scale(d$score)); d$t<-d$os_months; d$e<-d$os_event
    base_aug <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age else if(has_g) Surv(t,e)~stage3+grd else Surv(t,e)~stage3
    full_fix <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age+offset(score_z)
                else if(has_g) Surv(t,e)~stage3+grd+offset(score_z)
                else Surv(t,e)~stage3+offset(score_z)
    full_est <- if(has_g&&has_a) Surv(t,e)~stage3+grd+age+score_z
                else if(has_g) Surv(t,e)~stage3+grd+score_z
                else Surv(t,e)~stage3+score_z
    C_aug <- Cof(base_aug,d); C_fix <- Cof(full_fix,d); C_est <- Cof(full_est,d)
    C_stage <- Cof(Surv(t,e)~stage3,d); C_stage_fix <- Cof(Surv(t,e)~stage3+offset(score_z),d)
    C_score <- Cof(Surv(t,e)~score_z,d)
    C_rev <- Cof(if(has_g&&has_a) Surv(t,e)~score_z+stage3+grd+age
                 else if(has_g) Surv(t,e)~score_z+stage3+grd
                 else Surv(t,e)~score_z+stage3, d)
    rows[[length(rows)+1]] <- data.frame(
      pmid=pid, cohort=co, n=nrow(d), n_before_cc=n0, events=sum(d$e),
      has_g=has_g, has_a=has_a,
      C_aug=C_aug, C_fixed=C_fix, C_est=C_est,
      dC_fixed=C_fix-C_aug, dC_est=C_est-C_aug,
      C_stage=C_stage, dC_stage_fix=C_stage_fix-C_stage,
      C_score=C_score, dC_reverse=C_rev-C_score)
  }
}
res <- do.call(rbind,rows)
write.csv(res,"04_tables/SR_W5_unified_159_commoncase_20261222.csv",row.names=FALSE,fileEncoding="UTF-8")
cat("rows",nrow(res),"models",length(unique(res$pmid)),"\n")
cat("fixed median",median(res$dC_fixed),"pos",sum(res$dC_fixed>0),"/",nrow(res),"\n")
m<-aggregate(res$dC_fixed~res$pmid,FUN=median); cat("model medians median",median(m[[2]]),"models",nrow(m),"\n")
