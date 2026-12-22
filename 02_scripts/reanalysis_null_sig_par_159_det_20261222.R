## reanalysis_null_sig_par_159_det_20261222.R
## 随机基因集零分布 —— 确定性 per-signature 种子，并行版（Windows PSOCK）
##
## 与 reanalysis_null_sig.R 的统计口径完全一致，只改执行方式与随机数来源：
##   - 159 个签名分配到多个 worker 并行
##   - 每个 worker 自行加载表达矩阵（OS 文件缓存，不重复占内存）
##   - 随机性只来自 one_sig() 入口的 set.seed(sig_seed(pid))；本脚本**不调用**
##     clusterSetRNGStream，也不使用 L'Ecuyer-CMRG 流。RNGkind 为 R 默认的
##     Mersenne-Twister / Inversion / Rejection，因此结果与 worker 数、启动顺序、
##     任务调度无关。
##   （C1 修正：原注释写「clusterSetRNGStream 固定每个 worker 的随机流，结果可复现」，
##     与本脚本内容不符，且历史两轮 clusterSetRNGStream 运行并不可复现。）
##
## 环境变量：NULL_B（默认 2000）、NW（默认 10）、SKIP_SENS（默认 TRUE）
## 输出：04_tables/SR_random_null_sig_159_det_B{B}.csv

suppressMessages({library(survival); library(parallel)})
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

proc <- "01_data/processed"
B <- as.integer(Sys.getenv("NULL_B", "2000"))
NW <- as.integer(Sys.getenv("NW", "10"))
SKIP_SENS <- as.logical(Sys.getenv("SKIP_SENS", "TRUE"))
say("B = ", B, " | workers = ", NW, " | SKIP_SENS = ", SKIP_SENS)

## Deterministic per-signature seed: base seed 20261207 plus stable SHA-256 of the ID.
sig_seed <- function(pid) {
  h <- digest::digest(paste("20261207", pid, sep = "|"), algo = "sha256", serialize = FALSE)
  as.integer(strtoi(substr(h, 1, 7), 16L)) + 1L
}

surv <- read.csv(file.path(proc, "cohort_survival_unified.csv"), stringsAsFactors = FALSE)
pairs <- read.csv("04_tables/SR_pairs_for_R_v159_20261222.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")

PEND <- c("37333498", "34912722", "36081904", "37397364", "39554559")
pairs <- pairs[!pairs$pmid %in% PEND, ]
WL <- "04_tables/SR_whitelist_159_20261222.csv"
ok <- read.csv(WL, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")$pmid
pairs <- pairs[pairs$pmid %in% ok, ]
say("配对 ", nrow(pairs), " / ", length(unique(pairs$pmid)), " 篇")

main_tab <- read.csv("04_tables/SR_main_decontam_159_20261222.csv", stringsAsFactors = FALSE,
                     fileEncoding = "UTF-8-BOM")
COH_ALLOW <- setNames(strsplit(main_tab$indep_cohorts, ";"), main_tab$pmid)
COHORTS <- c("TCGA-PAAD", "E-MTAB-6134", "GSE62452", "GSE57495", "GSE85916")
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
write.csv(data.frame(pmid = sig_ids, seed = vapply(sig_ids, sig_seed, integer(1))),
          "logs/null_seeds_159_det_20261222.csv", row.names = FALSE)

## 单个签名的完整计算（在 worker 中执行）
one_sig <- function(pid) {
  set.seed(sig_seed(pid))
  out <- NULL
  sub <- PAIRS[PAIRS$pmid == pid, ]
  genes <- unique(sub$gene); coefs <- sub$coef[match(genes, sub$gene)]
  allow <- ALLOW[[pid]]
  if (is.null(allow) || length(allow) == 0) {
    return(list(ok = FALSE, reason = "no allowed cohort list (COH_ALLOW missing)"))
  }
  allow <- allow[allow %in% names(EXPRS)]
  if (length(allow) < 2) {
    return(list(ok = FALSE,
                reason = paste0("fewer than 2 allowed cohorts loaded (", paste(allow, collapse=";"), ")")))
  }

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
  if (is.na(T_true)) return(list(ok = FALSE, reason = "T_true is NA (coverage/variance/sample filters)"))

  nullv <- numeric(B); nullf <- numeric(B)
  for (i in seq_len(B)) {
    cs <- c(); cf <- c()
    for (co in allow) {
      m <- EXPRS[[co]]; sv <- SURV[SURV$cohort == co, ]
      cols <- intersect(sv$sample_id, colnames(m))
      if (length(cols) < 30) next
      if (mean(genes %in% rownames(m)) < 0.8) next
      gav <- genes[genes %in% rownames(m)]
      cav <- coefs[genes %in% rownames(m)]
      stt <- STRATA[[co]]
      gg <- character(length(gav))
      for (j in seq_along(gav)) {
        s <- stt[gav[j]]
        if (is.na(s)) { gg[j] <- NA; next }
        pool <- names(stt)[stt == s]
        pool <- setdiff(pool, genes)
        gg[j] <- if (length(pool) > 0) sample(pool, 1) else NA
      }
      if (anyNA(gg)) next
      x <- m[gg, cols, drop = FALSE]
      vv <- apply(x, 1, var, na.rm = TRUE); kk <- is.finite(vv) & vv > 0
      if (sum(kk) < 2) next
      s <- sv[match(cols, sv$sample_id), ]
      okc <- !is.na(s$os_time_months) & !is.na(s$os_event) & s$os_time_months > 0
      if (sum(okc) < 30 || sum(s$os_event[okc] == 1) < 10) next
      z <- t(scale(t(x[kk, , drop = FALSE])))
      sc <- as.numeric(colSums(z * cav[kk]))
      d <- data.frame(t = s$os_time_months[okc], e = s$os_event[okc], sc = sc[okc])
      fit <- try(coxph(Surv(t, e) ~ sc, data = d), silent = TRUE)
      if (!inherits(fit, "try-error"))
        cs <- c(cs, as.numeric(concordance(fit)$concordance))
      if (!SKIP_SENS) {
        sb <- cav * sample(c(-1, 1), length(cav), replace = TRUE)
        sc2 <- as.numeric(colSums(z * sb[kk]))
        d2 <- data.frame(t = s$os_time_months[okc], e = s$os_event[okc], sc2 = sc2[okc])
        fit2 <- try(coxph(Surv(t, e) ~ sc2, data = d2), silent = TRUE)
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
  if (length(ns) < 20) return(list(ok = FALSE,
    reason = paste0("valid draws < 20 (", length(ns), "/", B, ")")))

  out <- data.frame(
    pmid = pid, k_genes = length(genes), C_true = T_true,
    null_med = median(ns),
    null_q95 = quantile(ns, .95, names = FALSE),
    delta = T_true - median(ns),
    p_emp = (sum(ns >= T_true) + 1) / (length(ns) + 1),
    n_null = length(ns), stringsAsFactors = FALSE)

  out$null_med_flip <- NA_real_; out$delta_flip <- NA_real_
  out$p_flip <- NA_real_; out$n_flip <- 0L
  if (!SKIP_SENS) {
    nf <- nullf[!is.na(nullf)]
    if (length(nf) >= 20) {
      out$null_med_flip <- median(nf)
      out$delta_flip <- T_true - median(nf)
      out$p_flip <- (sum(nf >= T_true) + 1) / (length(nf) + 1)
      out$n_flip <- length(nf)
    }
  }
  list(ok = TRUE, row = out)
}

cl <- makeCluster(NW, outfile = "logs/null_worker_159_det_20261222.log")
on.exit(stopCluster(cl), add = TRUE)
# deterministic per-signature set.seed() inside one_sig(); no cluster-level RNG stream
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
clusterExport(cl, c("PAIRS", "SURV", "ALLOW", "INDEP", "B", "SKIP_SENS", "sig_seed"))
say("worker 初始化完成")

t0 <- Sys.time()
res <- parLapply(cl, sig_ids, one_sig, chunk.size = 1)
say("耗时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")

okv <- vapply(res, function(x) isTRUE(x$ok), logical(1))
o <- do.call(rbind, lapply(res[okv], function(x) x$row))
fails <- data.frame(pmid = sig_ids[!okv],
                    reason = vapply(res[!okv], function(x) if (is.null(x$reason)) "unknown" else x$reason,
                                    character(1)),
                    stringsAsFactors = FALSE)
if (nrow(fails)) {
  write.csv(fails, "logs/null_failures_159_det_20261222.csv", row.names = FALSE)
  say("FAILED ", nrow(fails), " -> logs/null_failures_159_det_20261222.csv")
}
say("有效签名 ", nrow(o), " / ", length(sig_ids))
o$p_bh <- p.adjust(o$p_emp, method = "BH")
# 统一 flip 列（未做或无有效抽样时补 NA），避免 rbind 列不一致
if (!SKIP_SENS) {
  for (cc in c("null_med_flip", "delta_flip", "p_flip", "n_flip"))
    if (!cc %in% names(o)) o[[cc]] <- NA
  o$p_flip_bh <- p.adjust(o$p_flip, method = "BH")
}
outfn <- sprintf("04_tables/SR_random_null_sig_159_det_B%d%s.csv", B,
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
