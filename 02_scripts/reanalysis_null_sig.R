## 随机基因集零分布 v2：按外审意见改三处
## 1) 统计量改为【签名级】：每个签名在非TCGA队列的 C-index 中位数，作为一个观测
## 2) 抽样改为【逐基因对应层】：每个真实基因从它自己所在表达层抽替代基因（不再用层的并集）
## 3) 系数默认【保留原符号】（基因集特异性对照）；随机翻转符号另存敏感性结果
## 输出：04_tables/SR_random_null_sig.csv, SR_random_null_sig_sens.csv
suppressMessages({library(survival)})
say <- function(...) cat(..., "\n", sep = "")
proc <- "01_data/processed"
set.seed(20261204)
B <- as.integer(Sys.getenv("NULL_B", "200"))
SKIP_SENS <- as.logical(Sys.getenv("SKIP_SENS", "FALSE"))
say("B = ", B, "  (签名级零分布)  SKIP_SENS = ", SKIP_SENS)

surv <- read.csv(file.path(proc, "cohort_survival_unified.csv"), stringsAsFactors = FALSE)
pairs <- read.csv("04_tables/SR_pairs_for_R_v43.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

## 剔除 4 篇 pending（外审要求：先解决 pending 再报告）
PEND <- c("37333498","34912722","36081904","37397364","39554559")
DROP_PEND <- as.logical(Sys.getenv("DROP_PEND", "TRUE"))
if (DROP_PEND) pairs <- pairs[!pairs$pmid %in% PEND, ]
WL <- "04_tables/SR_whitelist_125.csv"
if (file.exists(WL)) {
  ok <- read.csv(WL, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")$pmid
  pairs <- pairs[pairs$pmid %in% ok, ]
  say("白名单筛选后: ", nrow(pairs), " 对 / ", length(unique(pairs$pmid)), " 篇")
}
say("剔除 pending: ", DROP_PEND, " | 配对 ", nrow(pairs), " / ", length(unique(pairs$pmid)), " 篇")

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

## 每篇允许的独立队列（与主表去污染口径一致）
main_tab <- read.csv("04_tables/SR_main_decontam.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
COH_ALLOW <- setNames(strsplit(main_tab$indep_cohorts, ";"), main_tab$pmid)

COHORTS <- c("TCGA-PAAD", "E-MTAB-6134", "GSE183795", "GSE62452", "GSE57495", "GSE85916")
INDEP <- setdiff(COHORTS, "TCGA-PAAD")
exprs <- list(); strata <- list()
for (co in COHORTS) {
  m <- load_expr(co)
  if (is.null(m)) next
  v <- apply(m, 1, var, na.rm = TRUE)
  m <- m[is.finite(v) & v > 0, , drop = FALSE]
  exprs[[co]] <- m
  mu <- rowMeans(m, na.rm = TRUE)
  q <- cut(rank(mu, ties.method = "first") / length(mu),
           breaks = seq(0, 1, 0.05), labels = FALSE, include.lowest = TRUE)
  names(q) <- rownames(m); strata[[co]] <- q
  say(co, ": ", nrow(m), " x ", ncol(m))
}

score_ci <- function(x, b, sv, cols) {
  s <- sv[match(cols, sv$sample_id), ]
  ok <- !is.na(s$os_time_months) & !is.na(s$os_event) & s$os_time_months > 0
  if (sum(ok) < 30 || sum(s$os_event[ok] == 1) < 10) return(NA_real_)
  z <- t(scale(t(x)))
  sc <- as.numeric(colSums(z * b))
  d <- data.frame(t = s$os_time_months[ok], e = s$os_event[ok], sc = sc[ok])
  fit <- try(coxph(Surv(t, e) ~ sc, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(NA_real_)
  concordance(fit)$concordance
}

## 为一个签名在指定队列集合上算"中位 C"（给定基因与系数）
sig_stat <- function(genes, coefs, cohorts) {
  cs <- c()
  for (co in cohorts) {
    m <- exprs[[co]]; sv <- surv[surv$cohort == co, ]
    cols <- intersect(sv$sample_id, colnames(m))
    if (length(cols) < 30) next
    if (mean(genes %in% rownames(m)) < 0.8) next
    g <- genes[genes %in% rownames(m)]; b <- coefs[genes %in% rownames(m)]
    x <- m[g, cols, drop = FALSE]
    vv <- apply(x, 1, var, na.rm = TRUE)
    k <- is.finite(vv) & vv > 0
    if (sum(k) < 2) next
    cs <- c(cs, score_ci(x[k, , drop = FALSE], b[k], sv, cols))
  }
  cs <- cs[!is.na(cs)]
  if (length(cs) < 2) return(NA_real_)
  median(cs)
}

## 逐基因对应层抽样：给一个队列，为 genes 每个基因抽同层的替代基因
draw_matched <- function(genes, co, exclude) {
  st <- strata[[co]]
  out <- character(length(genes))
  for (i in seq_along(genes)) {
    s <- st[genes[i]]
    if (is.na(s)) { out[i] <- NA; next }
    pool <- names(st)[st == s]
    pool <- setdiff(pool, exclude)
    out[i] <- if (length(pool) > 0) sample(pool, 1) else NA
  }
  out
}

sig_ids <- names(which(table(pairs$pmid) >= 2))
say("签名: ", length(sig_ids))

res <- list(); sens <- list(); t0 <- Sys.time()
for (k in seq_along(sig_ids)) {
  pid <- sig_ids[k]
  sub <- pairs[pairs$pmid == pid, ]
  genes <- unique(sub$gene); coefs <- sub$coef[match(genes, sub$gene)]

  # 真实统计量（该篇允许的独立队列中位，与主表口径一致）
  allow <- COH_ALLOW[[pid]]
  if (is.null(allow) || length(allow) == 0) allow <- INDEP
  T_true <- sig_stat(genes, coefs, allow)
  if (is.na(T_true)) next

  null_same <- numeric(B); null_flip <- numeric(B)
  for (i in seq_len(B)) {
    # 每个队列独立做"逐基因同层抽样"，再用同一套符号
    gsets <- lapply(allow, function(co) draw_matched(genes, co, genes))
    cs_same <- c(); cs_flip <- c()
    for (j in seq_along(allow)) {
      co <- allow[j]; gg <- gsets[[j]]
      if (anyNA(gg)) next
      m <- exprs[[co]]; sv <- surv[surv$cohort == co, ]
      cols <- intersect(sv$sample_id, colnames(m))
      if (length(cols) < 30) next
      x <- m[gg, cols, drop = FALSE]
      vv <- apply(x, 1, var, na.rm = TRUE)
      kk <- is.finite(vv) & vv > 0
      if (sum(kk) < 2) next
      cs_same <- c(cs_same, score_ci(x[kk, , drop = FALSE], coefs[kk], sv, cols))
      if (!SKIP_SENS) {
        sb <- coefs * sample(c(-1, 1), length(coefs), replace = TRUE)
        cs_flip <- c(cs_flip, score_ci(x[kk, , drop = FALSE], sb[kk], sv, cols))
      }
    }
    cs_same <- cs_same[!is.na(cs_same)]; cs_flip <- cs_flip[!is.na(cs_flip)]
    null_same[i] <- if (length(cs_same) >= 2) median(cs_same) else NA
    null_flip[i] <- if (length(cs_flip) >= 2) median(cs_flip) else NA
  }
  ns <- null_same[!is.na(null_same)]; nf <- null_flip[!is.na(null_flip)]
  if (length(ns) < 20) next
  res[[length(res) + 1]] <- data.frame(
    pmid = pid, k_genes = length(genes), C_true = round(T_true, 4),
    null_med = round(median(ns), 4), null_q95 = round(quantile(ns, .95, names = FALSE), 4),
    delta = round(T_true - median(ns), 4),
    p_emp = round((sum(ns >= T_true) + 1) / (length(ns) + 1), 4),
    n_null = length(ns), stringsAsFactors = FALSE)
  if (length(nf) >= 20)
    sens[[length(sens) + 1]] <- data.frame(
      pmid = pid, C_true = round(T_true, 4), null_med = round(median(nf), 4),
      delta = round(T_true - median(nf), 4),
      p_emp = round((sum(nf >= T_true) + 1) / (length(nf) + 1), 4),
      stringsAsFactors = FALSE)
  if (k %% 20 == 0) say("  进度 ", k, "/", length(sig_ids), " | ",
                        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}

o1 <- do.call(rbind, res); o2 <- if (length(sens)) do.call(rbind, sens) else NULL
## BH 校正（跨签名）
o1$p_bh <- round(p.adjust(o1$p_emp, method = "BH"), 4)
if (!is.null(o2)) o2$p_bh <- round(p.adjust(o2$p_emp, method = "BH"), 4)
suf <- paste0("_B", B, if (SKIP_SENS) "_nosens" else "")
write.csv(o1, sprintf("04_tables/SR_random_null_sig%s.csv", suf), row.names = FALSE)
if (!is.null(o2)) write.csv(o2, sprintf("04_tables/SR_random_null_sig_sens%s.csv", suf), row.names = FALSE)

say("\n=== 签名级汇总（保留原符号，主分析）===")
say("签名数: ", nrow(o1), " | B = ", B)
say("真实 C 中位: ", round(median(o1$C_true), 3), " | 零分布中位: ", round(median(o1$null_med), 3))
say("净增量中位: ", round(median(o1$delta), 4))
say("p<0.05 (未校正): ", sum(o1$p_emp < 0.05), "/", nrow(o1), " (", round(100 * mean(o1$p_emp < 0.05)), "%)")
say("p<0.05 (BH 校正): ", sum(o1$p_bh < 0.05), "/", nrow(o1), " (", round(100 * mean(o1$p_bh < 0.05)), "%)")
say("p<0.10 (BH 校正): ", sum(o1$p_bh < 0.10), "/", nrow(o1), " (", round(100 * mean(o1$p_bh < 0.10)), "%)")
say("真实 > 零分布95分位: ", sum(o1$C_true > o1$null_q95), "/", nrow(o1))
say("中位 p: ", round(median(o1$p_emp), 4), " | 中位 p_bh: ", round(median(o1$p_bh), 4))
say("p 值分辨率下限: ", round(1 / (B + 1), 5))
if (!is.null(o2)) {
  say("\n=== 敏感性：随机翻转符号 ===")
  say("签名数: ", nrow(o2), " | 净增量中位: ", round(median(o2$delta), 4),
      " | p<0.05: ", sum(o2$p_emp < 0.05), "/", nrow(o2),
      " (", round(100 * mean(o2$p_emp < 0.05)), "%)")
}
