## reanalysis_null_sig_par_159_det_NW4_C1_20261222.R
## 随机基因集零分布 —— 确定性 per-signature 种子，并行版（Windows PSOCK）
##
## 由 02_scripts/reanalysis_null_sig_par_159_det_20261222.R 复制而来，统计口径、输入、
## 基因次序、队列次序、抽样规则与每个签名的随机数调用顺序完全不变；只做三件事：
##   1. 输出与日志全部改写到 C1 副本的 02_统计结果/B_S17复现/，不写 04_tables/ 与 logs/；
##   2. 增加逐签名队列日志（允许队列、观察值实际使用队列、随机抽样实际队列组合及次数、
##      缺失/失败原因、有效次数、n_ge），记录过程不消耗随机数；
##   3. 修正脚本头：最终版不使用 clusterSetRNGStream，也不使用 L'Ecuyer 流。
##      随机性只来自 one_sig() 入口的 set.seed(sig_seed(pid))，RNGkind 为
##      Mersenne-Twister / Inversion / Rejection（R 默认），与 worker 数、启动顺序、调度无关。
##
## 环境变量：NULL_B（默认 2000）、NW（默认 10）、SKIP_SENS（默认 TRUE）
## 本次运行：NW=4 NULL_B=2000 SKIP_SENS=TRUE

suppressMessages({library(survival); library(parallel)})
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

## 输出目录可用环境变量 OUTD 覆盖；默认值保留 C1 实测路径，行为不变
OUTD <- Sys.getenv("OUTD", "_outputs/B_S17")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

proc <- "01_data/processed"
B <- as.integer(Sys.getenv("NULL_B", "2000"))
NW <- as.integer(Sys.getenv("NW", "10"))
SKIP_SENS <- as.logical(Sys.getenv("SKIP_SENS", "TRUE"))
say("B = ", B, " | workers = ", NW, " | SKIP_SENS = ", SKIP_SENS)
say("R = ", R.version.string, " | RNGkind = ", paste(RNGkind(), collapse = "/"),
    " | LC_COLLATE = ", Sys.getlocale("LC_COLLATE"))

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

## 实际执行顺序：names(which(table(pairs$pmid) >= 2))（table 的 levels 为排序后的唯一值）
sig_ids <- names(which(table(pairs$pmid) >= 2))
first_app <- unique(pairs$pmid)
ord_hash_exec <- digest::digest(paste(sig_ids, collapse = "|"), algo = "sha256", serialize = FALSE)
ord_hash_first <- digest::digest(paste(first_app, collapse = "|"), algo = "sha256", serialize = FALSE)
say("签名 ", length(sig_ids), " | 执行顺序哈希 ", ord_hash_exec, " | 首次出现顺序哈希 ", ord_hash_first)
write.csv(data.frame(pmid = sig_ids, seed = vapply(sig_ids, sig_seed, integer(1))),
          file.path(OUTD, "B_S17_种子表_NW4.csv"), row.names = FALSE)
writeLines(c(
  paste0("R_version\t", R.version.string),
  paste0("RNGkind\t", paste(RNGkind(), collapse = "/")),
  paste0("LC_COLLATE\t", Sys.getlocale("LC_COLLATE")),
  paste0("NW\t", NW), paste0("NULL_B\t", B), paste0("SKIP_SENS\t", SKIP_SENS),
  paste0("survival\t", as.character(packageVersion("survival"))),
  paste0("digest\t", as.character(packageVersion("digest"))),
  paste0("qs\t", as.character(packageVersion("qs"))),
  paste0("n_signatures\t", length(sig_ids)),
  paste0("n_pairs\t", nrow(pairs)),
  paste0("order_hash_execution\t", ord_hash_exec),
  paste0("order_hash_first_appearance\t", ord_hash_first)),
  file.path(OUTD, "B_S17_运行环境.txt"))

## 单个签名的完整计算（在 worker 中执行）
one_sig <- function(pid) {
  set.seed(sig_seed(pid))
  out <- NULL
  sub <- PAIRS[PAIRS$pmid == pid, ]
  genes <- unique(sub$gene); coefs <- sub$coef[match(genes, sub$gene)]
  allow_raw <- ALLOW[[pid]]
  if (is.null(allow_raw) || length(allow_raw) == 0) {
    return(list(ok = FALSE, reason = "no allowed cohort list (COH_ALLOW missing)"))
  }
  allow <- allow_raw[allow_raw %in% names(EXPRS)]
  if (length(allow) < 2) {
    return(list(ok = FALSE,
                reason = paste0("fewer than 2 allowed cohorts loaded (", paste(allow, collapse=";"), ")")))
  }

  ## 观察值：与原脚本逻辑逐行一致，只额外记录贡献队列名（不消耗随机数）
  st <- function(g, cf, cohs) {
    cs <- c(); cnm <- character(0)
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
      cc <- as.numeric(concordance(fit)$concordance)
      cs <- c(cs, cc); cnm <- c(cnm, co)
    }
    keep <- !is.na(cs)
    cs <- cs[keep]; cnm <- cnm[keep]
    if (length(cs) < 2) return(list(v = NA_real_, used = cnm))
    list(v = median(cs), used = cnm)
  }

  obs <- st(genes, coefs, allow)
  T_true <- obs$v
  if (is.na(T_true)) return(list(ok = FALSE, reason = "T_true is NA (coverage/variance/sample filters)"))

  nullv <- numeric(B); nullf <- numeric(B)
  combo <- character(B)
  skip_static <- setNames(rep("", length(allow)), allow)
  skip_na_gg <- setNames(integer(length(allow)), allow)
  skip_lowvar <- setNames(integer(length(allow)), allow)
  skip_fit <- setNames(integer(length(allow)), allow)
  skip_sample <- setNames(integer(length(allow)), allow)
  for (i in seq_len(B)) {
    cs <- c(); cf <- c(); cnm <- character(0)
    for (co in allow) {
      m <- EXPRS[[co]]; sv <- SURV[SURV$cohort == co, ]
      cols <- intersect(sv$sample_id, colnames(m))
      if (length(cols) < 30) { skip_static[co] <- "cols<30"; next }
      if (mean(genes %in% rownames(m)) < 0.8) { skip_static[co] <- "gene_coverage<0.8"; next }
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
      if (anyNA(gg)) { skip_na_gg[co] <- skip_na_gg[co] + 1L; next }
      x <- m[gg, cols, drop = FALSE]
      vv <- apply(x, 1, var, na.rm = TRUE); kk <- is.finite(vv) & vv > 0
      if (sum(kk) < 2) { skip_lowvar[co] <- skip_lowvar[co] + 1L; next }
      s <- sv[match(cols, sv$sample_id), ]
      okc <- !is.na(s$os_time_months) & !is.na(s$os_event) & s$os_time_months > 0
      if (sum(okc) < 30 || sum(s$os_event[okc] == 1) < 10) { skip_sample[co] <- skip_sample[co] + 1L; next }
      z <- t(scale(t(x[kk, , drop = FALSE])))
      sc <- as.numeric(colSums(z * cav[kk]))
      d <- data.frame(t = s$os_time_months[okc], e = s$os_event[okc], sc = sc[okc])
      fit <- try(coxph(Surv(t, e) ~ sc, data = d), silent = TRUE)
      if (!inherits(fit, "try-error")) {
        cs <- c(cs, as.numeric(concordance(fit)$concordance)); cnm <- c(cnm, co)
      } else {
        skip_fit[co] <- skip_fit[co] + 1L
      }
      if (!SKIP_SENS) {
        sb <- cav * sample(c(-1, 1), length(cav), replace = TRUE)
        sc2 <- as.numeric(colSums(z * sb[kk]))
        d2 <- data.frame(t = s$os_time_months[okc], e = s$os_event[okc], sc2 = sc2[okc])
        fit2 <- try(coxph(Surv(t, e) ~ sc2, data = d2), silent = TRUE)
        if (!inherits(fit2, "try-error"))
          cf <- c(cf, as.numeric(concordance(fit2)$concordance))
      }
    }
    keep <- !is.na(cs)
    cs <- cs[keep]; cnm <- cnm[keep]
    nullv[i] <- if (length(cs) >= 2) median(cs) else NA
    combo[i] <- if (length(cnm) >= 2) paste(cnm, collapse = ";") else NA_character_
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
  out$n_ge <- sum(ns >= T_true)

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

  ## 队列日志
  vc <- combo[!is.na(combo)]
  ctab <- sort(table(vc), decreasing = TRUE)
  combo_str <- if (length(ctab)) paste(paste0(names(ctab), "=", as.integer(ctab)), collapse = " | ") else ""
  logrow <- data.frame(
    pmid = pid, k_genes = length(genes),
    allowed_cohorts = paste(allow_raw, collapse = ";"),
    allowed_loaded = paste(allow, collapse = ";"),
    obs_used_cohorts = paste(obs$used, collapse = ";"),
    n_obs_cohorts = length(obs$used),
    n_draws = B, n_valid = length(ns), n_invalid = B - length(ns),
    null_combo_counts = combo_str,
    skip_static = paste(paste0(names(skip_static), ":", skip_static), collapse = " | "),
    skip_na_gg = paste(paste0(names(skip_na_gg), ":", skip_na_gg), collapse = " | "),
    skip_lowvar = paste(paste0(names(skip_lowvar), ":", skip_lowvar), collapse = " | "),
    skip_sample = paste(paste0(names(skip_sample), ":", skip_sample), collapse = " | "),
    skip_fit = paste(paste0(names(skip_fit), ":", skip_fit), collapse = " | "),
    n_ge = sum(ns >= T_true), C_true = T_true,
    failure_reason = "", stringsAsFactors = FALSE)
  list(ok = TRUE, row = out, log = logrow)
}

cl <- makeCluster(NW, outfile = file.path(OUTD, "B_S17_worker_NW4.log"))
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
say("worker 初始化完成 | worker RNGkind = ",
    paste(clusterEvalQ(cl, RNGkind())[[1]], collapse = "/"))

t0 <- Sys.time()
res <- parLapply(cl, sig_ids, one_sig, chunk.size = 1)
say("耗时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")

okv <- vapply(res, function(x) isTRUE(x$ok), logical(1))
o <- do.call(rbind, lapply(res[okv], function(x) x$row))
lg <- do.call(rbind, lapply(res[okv], function(x) x$log))
fails <- data.frame(pmid = sig_ids[!okv],
                    reason = vapply(res[!okv], function(x) if (is.null(x$reason)) "unknown" else x$reason,
                                    character(1)),
                    stringsAsFactors = FALSE)
if (nrow(fails)) {
  write.csv(fails, file.path(OUTD, "B_S17_failures_NW4.csv"), row.names = FALSE)
  say("FAILED ", nrow(fails), " -> B_S17_failures_NW4.csv")
} else {
  writeLines("pmid,reason\n", file.path(OUTD, "B_S17_failures_NW4.csv"))
  say("失败 0 个（已写空失败表）")
}
say("有效签名 ", nrow(o), " / ", length(sig_ids))
o$p_bh <- p.adjust(o$p_emp, method = "BH")
if (!SKIP_SENS) {
  for (cc in c("null_med_flip", "delta_flip", "p_flip", "n_flip"))
    if (!cc %in% names(o)) o[[cc]] <- NA
  o$p_flip_bh <- p.adjust(o$p_flip, method = "BH")
}
outfn <- file.path(OUTD, "B_S17_NW4.csv")
write.csv(o, outfn, row.names = FALSE)
say("写入 ", outfn)
write.csv(lg, file.path(OUTD, "B_S17_队列日志.csv"), row.names = FALSE)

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
