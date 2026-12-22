project <- "."
suppressMessages({library(survival)})
set.seed(20261204)
NB <- 1000

proc <- file.path(project,"01_data/processed")
surv <- read.csv(file.path(proc, "cohort_survival_unified.csv"), stringsAsFactors = FALSE)
pairs <- read.csv(file.path(project,"04_tables/SR_pairs_for_R_v159_20261222.csv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

CO <- c("E-MTAB-6134","GSE62452","GSE57495","GSE85916")
load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD"   = file.path(proc, "tcga_paad_expr.qs"),
    "GSE62452"    = file.path(proc, "gse62452_expr.qs"),
    "GSE57495"    = file.path(proc, "gse57495_expr.qs"),
    "GSE85916"    = file.path(proc, "gse85916_symbol.rds"),
    "E-MTAB-6134" = file.path(proc, "emtab6134_symbol.rds"), NULL)
  if (grepl("\\.qs$", f)) qs::qread(f) else readRDS(f)
}

exprs <- list()
for (co in CO) { m <- load_expr(co); if (!is.null(m)) exprs[[co]] <- m }

# Points always read from the frozen matrix. No fitting or resampling of the primary median.
r=read.csv(file.path(project,"04_tables/Cindex_by_cohort_159x5_20261222.csv"),fileEncoding="UTF-8-BOM")
r=r[r$pmid %in% c("35002712","41942785","35953822","32958051","33731794","36727081","35694712","34887861") & r$counted_as_independent=="Y",]
res=list()
for(i in seq_len(nrow(r))){
 pid=r$pmid[i]; co=r$cohort[i]; sub=pairs[pairs$pmid==pid,];g=unique(sub$gene);b=sub$coef[match(g,sub$gene)]
 m=exprs[[co]];sv=surv[surv$cohort==co,];cols=intersect(sv$sample_id,colnames(m))
 sv=sv[match(cols,sv$sample_id),];ok=is.finite(sv$os_time_months)&sv$os_time_months>0&is.finite(sv$os_event)
 y=Surv(sv$os_time_months[ok],sv$os_event[ok]);a=g %in% rownames(m);stopifnot(mean(a)>=.8)
 x=m[g[a],cols[ok],drop=F];v=apply(x,1,var,na.rm=T);h=is.finite(v)&v>0
 z=as.numeric(colSums(t(scale(t(x[h,,drop=F])))*b[a][h]));n=length(z)
 bs=replicate(NB,{k=sample.int(n,n,T);concordancefit(y[k,],z[k],reverse=TRUE,std.err=FALSE)$concordance})
 q=quantile(bs,c(.025,.5,.975),na.rm=T,names=F)
 res[[i]]=data.frame(r[i,],patients=n,nboot=sum(is.finite(bs)),lo=q[1],boot_median=q[2],hi=q[3],check=abs(q[2]-r$cindex[i])<.01)
}
u=do.call(rbind,res);print(u[,c("pmid","cohort","cindex","boot_median","check")]);write.csv(u, file.path(project,"04_tables/S14_159_20261222.csv"), row.names=F)
