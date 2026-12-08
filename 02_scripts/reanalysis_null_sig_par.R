## reanalysis_null_sig_par.R
## 随机基因集零分布 —— 并行版（Windows PSOCK）
##
## 与 reanalysis_null_sig.R 的统计口径完全一致，只改执行方式：
##   - 125 个签名分配到多个 worker 并行
##   - 每个 worker 自行加载表达矩阵（OS 文件缓存，不重复占内存）
##   - clusterSetRNGStream 固定每个 worker 的随机流，结果可复现
##
## 环境变量：NULL_B（默认 2000）、NW（默认 10）、SKIP_SENS（默认 TRUE）
## 输出：04_tables/SR_random_null_sig_B{B}.csv

suppressMessages({library(survival); library(parallel)})
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

proc <- "01_data/processed"
B <- as.integer(Sys.getenv("NULL_B", "2000"))
NW <- as.integer(Sys.getenv("NW", "10"))
SKIP_SENS <- as.logical(Sys.getenv("SKIP_SENS", "TRUE"))
say("B = ", B, " | workers = ", NW, " | SKIP_SENS = ", SKIP_SENS)

surv <- read.csv(file.path(proc, "cohort_survival_unified.csv"), stringsAsFactors = FALSE)
pairs <- read.csv("04_tables/SR_pairs_for_R_v43.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")

PEND <- c("37333498", "34912722", "36081904", "37397364", "39554559")
pairs <- pairs[!pairs$pmid %in% PEND, ]
WL <- "04_tables/SR_whitelist_125.csv"
ok <- read.csv(WL, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")$pmid
pairs <- pairs[pairs$pmid %in% ok, ]
say("配对 ", nrow(pairs), " / ", length(unique(pairs$pmid)), " 篇")

main_tab <- read.csv("04_tables/SR_main_decontam.csv", stringsAsFactors = FALSE,
                     fileEncoding = "UTF-8-BOM")
COH_ALLOW <- setNames(strsplit(main_tab$indep_cohorts, ";"), main_tab$pmid)
COHORTS <- c("TCGA-PAAD", "E-MTAB-6134", "GSE183795", "GSE62452", "GSE57495", "GSE85916")
INDEP <- setdiff(COHORTS, "TCGA-PAAD")

load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD"   = file.path(proc, "tcga_paad_expr.qs"),
    "GSE62452"    = file.path(proc, "gse62452_expr.qs"),
    "GSE57495"    = file.path(proc, "gse57495_expr.qs"),
    "GSE183795"   = file.path(proc, "gse183795_symbol.rds"),
    "GSE85916"    = file.path(proc, "gse85916_symbol.rds"),
    "E-MTAB-6134" = file.path(proc, "emtab6134_symbol.rds"), NULL)
  if (is.null(f) || !file.exists(f)) return(NULL)
  if (grepl("\\.qs$", f)) qs::qread(f) else readRDS(f)
}

sig_ids <- names(which(table(pairs$pmid) >= 2))
say("签名 ", length(sig_ids))

## 单个签名的完整计算（在 worker 中执行）
one_sig <- function(pid) {
  out <- NULL
  sub <- PAIRS[PAIRS$pmid == pid, ]
  genes <- unique(sub$gene); coefs <- sub$coef[match(genes, sub$gene)]
  allow <- ALLOW[[pid]]
  if (is.null(allow) || length(allow) == 0) allow <- INDEP
  allow <- allow[allow %in% names(EXPRS)]
  if (!length(allow)) return(NULL)

  st <- function(g, cf, cohs) {
    cs <- c()
    for (co in cohs) {
      m <- EXPRS[[co]]; sv <- SURV[SURV$cohort == co, ]
      cols <- intersect(sv$sample_id, colnames(m))
      if (length(cols) < 30) next
      if (mean(g %in% rownames(m)) < 0.8) next
      gg <- g[g %in% rownames(m)]; bb <- cf[g %in% rownames(m)]
      x <- m[gg, cols, drop = FALSE]
      vv <- apply(x, 1, var, na.rm = TRUE); k <- is.finite(vv) & vv > 0
      if (sum(k) < 2) next
      s <- sv[match(cols, sv$sample_id), ]
      okc <- !is.na(s$os_time_months) & !is.na(s$os_event) & s$os_time_months > 0
      if (sum(okc) < 30 || sum(s$os_event[okc] == 1) < 10) next
      z <- t(scale(t(x[k, , drop = FALSE])))
      sc <- as.numeric(colSums(z * bb[k]))
      d <- data.frame(t = s$os_time_months[okc], e = s$os_event[okc], sc = sc[okc])
      fit <- try(coxph(Surv(t, e) ~ sc, data = d), silent = TRUE)
      if (inherits(fit, "try-error")) next
      cs <- c(cs, as.numeric(concordance(fit)$concordance))
    }
    cs <- cs[!is.na(cs)]
    if (length(cs) < 2) return(NA_real_)
    median(cs)
  }

  T_true <- st(genes, coefs, allow)
  if (is.na(T_true)) return(NULL)

  nullv <- numeric(B); nullf <- numeric(B)
  for (i in seq_len(B)) {
    cs <- c(); cf <- c()
    for (co in allow) {
      stt <- STRATA[[co]]
      gg <- character(length(genes))
      for (j in seq_along(genes)) {
        s <- stt[genes[j]]
        if (is.na(s)) { gg[j] <- NA; next }
        pool <- names(stt)[stt == s]
        pool <- setdiff(pool, genes)
        gg[j] <- if (length(pool) > 0) sample(pool, 1) else NA
      }
      if (anyNA(gg)) next
      m <- EXPRS[[co]]; sv <- SURV[SURV$cohort == co, ]
      cols <- intersect(sv$sample_id, colnames(m))
      if (length(cols) < 30) next
      x <- m[gg, cols, drop = FALSE]
      vv <- apply(x, 1, var, na.rm = TRUE); kk <- is.finite(vv) & vv > 0
      if (sum(kk) < 2) next
      s <- sv[match(cols, sv$sample_id), ]
      okc <- !is.na(s$os_time_months) & !is.na(s$os_event) & s$os_time_months > 0
      if (sum(okc) < 30 || sum(s$os_event[okc] == 1) < 10) next
      z <- t(scale(t(x[kk, , drop = FALSE])))
      sc <- as.numeric(colSums(z * coefs[kk]))
      d <- data.frame(t = s$os_time_months[okc], e = s$os_event[okc], sc = sc[okc])
      fit <- try(coxph(Surv(t, e) ~ sc, data = d), silent = TRUE)
      if (!inherits(fit, "try-error"))
        cs <- c(cs, as.numeric(concordance(fit)$concordance))
      if (!SKIP_SENS) {
        sb <- coefs * sample(c(-1, 1), length(coefs), replace = TRUE)
        sc2 <- as.numeric(colSums(z * sb[kk]))
        d2 <- data.frame(t = s$os_time_months[okc], e = s$os_event[okc], sc = sc2[okc])
        fit2 <- try(coxph(Surv(t, e) ~ sc, data = d2), silent = TRUE)
        if (!inherits(fit2, "try-error"))
          cf <- c(cf, as.numeric(concordance(fit2)$concordance))
      }
    }
    cs <- cs[!is.na(cs)]
    nullv[i] <- if (length(cs) >= 2) median(cs) else NA
    if (!SKIP_SENS) {
      cf <- cf[!is.na(cf)]
      nullf[i] <- if (length(cf) >= 2) median(cf) else NA
    }
  }
  ns <- nullv[!is.na(nullv)]
  if (length(ns) < 20) return(NULL)

  out <- data.frame(
    pmid = pid, k_genes = length(genes), C_true = round(T_true, 4),
    null_med = round(median(ns), 4),
    null_q95 = round(quantile(ns, .95, names = FALSE), 4),
    delta = round(T_true - median(ns), 4),
    p_emp = round((sum(ns >= T_true) + 1) / (length(ns) + 1), 5),
    n_null = length(ns), stringsAsFactors = FALSE)

  out$null_med_flip <- NA_real_; out$delta_flip <- NA_real_
  out$p_flip <- NA_real_; out$n_flip <- 0L
  if (!SKIP_SENS) {
    nf <- nullf[!is.na(nullf)]
    if (length(nf) >= 20) {
      out$null_med_flip <- round(median(nf), 4)
      out$delta_flip <- round(T_true - median(nf), 4)
      out$p_flip <- round((sum(nf >= T_true) + 1) / (length(nf) + 1), 5)
      out$n_flip <- length(nf)
    }
  }
  out
}

cl <- makeCluster(NW, outfile = "logs/null_worker.log")
on.exit(stopCluster(cl), add = TRUE)
clusterSetRNGStream(cl, 20261207)
clusterExport(cl, c("load_expr", "COHORTS", "proc"), envir = environment())
invisible(clusterEvalQ(cl, {
  suppressMessages(library(survival))
  EXPRS <- list(); STRATA <- list()
  for (co in COHORTS) {
    m <- load_expr(co)
    if (is.null(m)) next
    v <- apply(m, 1, var, na.rm = TRUE)
    m <- m[is.finite(v) & v > 0, , drop = FALSE]
    EXPRS[[co]] <- m
    mu <- rowMeans(m, na.rm = TRUE)
    q <- cut(rank(mu, ties.method = "first") / length(mu),
             breaks = seq(0, 1, 0.05), labels = FALSE, include.lowest = TRUE)
    names(q) <- rownames(m); STRATA[[co]] <- q
  }
  NULL
}))
# 小对象注入 worker
PAIRS <- pairs; SURV <- surv; ALLOW <- COH_ALLOW
clusterExport(cl, c("PAIRS", "SURV", "ALLOW", "INDEP", "B", "SKIP_SENS"))
say("worker 初始化完成")

t0 <- Sys.time()
res <- parLapply(cl, sig_ids, one_sig, chunk.size = 1)
say("耗时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")

o <- do.call(rbind, res[!sapply(res, is.null)])
o$p_bh <- round(p.adjust(o$p_emp, method = "BH"), 5)
# 统一 flip 列（未做或无有效抽样时补 NA），避免 rbind 列不一致
if (!SKIP_SENS) {
  for (cc in c("null_med_flip", "delta_flip", "p_flip", "n_flip"))
    if (!cc %in% names(o)) o[[cc]] <- NA
  o$p_flip_bh <- round(p.adjust(o$p_flip, method = "BH"), 5)
}
outfn <- sprintf("04_tables/SR_random_null_sig_B%d%s.csv", B,
                 if (SKIP_SENS) "" else "_flip")
write.csv(o, outfn, row.names = FALSE)
say("写入 ", outfn)

say("=== 汇总 ===")
say("签名 ", nrow(o), " | B = ", B)
say("真实 C 中位 ", round(median(o$C_true), 3), " | 零分布中位 ", round(median(o$null_med), 3))
say("净增量中位 ", round(median(o$delta), 4))
say("p<0.05 未校正 ", sum(o$p_emp < 0.05), "/", nrow(o),
    " (", round(100 * mean(o$p_emp < 0.05)), "%)")
say("p<0.05 BH ", sum(o$p_bh < 0.05), "/", nrow(o), " (",
    round(100 * mean(o$p_bh < 0.05)), "%)")
say("p<0.10 BH ", sum(o$p_bh < 0.10), "/", nrow(o), " (",
    round(100 * mean(o$p_bh < 0.10)), "%)")
say("真实 > 零分布 95 分位 ", sum(o$C_true > o$null_q95), "/", nrow(o))
say("p 分辨率下限 ", round(1 / (B + 1), 5))
