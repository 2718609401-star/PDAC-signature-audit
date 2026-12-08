## W4 简化版：两个候选的逐队列 C-index + bootstrap CI + 留一队列
## 候选：35002712（7 基因炎症）、33731794（14 基因吉西他滨耐药）
## 二者开发队列均为 E-MTAB-6134，故其独立队列 = TCGA + 4 个 GEO
suppressMessages({library(survival)})
set.seed(20261204)
NB <- 1000

proc <- "01_data/processed"
surv <- read.csv(file.path(proc, "cohort_survival_unified.csv"), stringsAsFactors = FALSE)
pairs <- read.csv("04_tables/SR_pairs_for_R_v42.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

CAND <- c("35002712", "33731794")
CO <- c("TCGA-PAAD", "E-MTAB-6134", "GSE183795", "GSE62452", "GSE57495", "GSE85916")
INDEP <- c("TCGA-PAAD", "GSE183795", "GSE62452", "GSE57495", "GSE85916")  # 排除 E-MTAB（开发队列）

load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD"   = file.path(proc, "tcga_paad_expr.qs"),
    "GSE62452"    = file.path(proc, "gse62452_expr.qs"),
    "GSE57495"    = file.path(proc, "gse57495_expr.qs"),
    "GSE183795"   = file.path(proc, "gse183795_symbol.rds"),
    "GSE85916"    = file.path(proc, "gse85916_symbol.rds"),
    "E-MTAB-6134" = file.path(proc, "emtab6134_symbol.rds"), NULL)
  if (grepl("\\.qs$", f)) qs::qread(f) else readRDS(f)
}

exprs <- list()
for (co in CO) { m <- load_expr(co); if (!is.null(m)) exprs[[co]] <- m }

ci_boot <- function(t, e, sc, nb = NB) {
  ok <- !is.na(t) & !is.na(e) & t > 0
  t <- t[ok]; e <- e[ok]; sc <- sc[ok]
  d <- data.frame(t = t, e = e, sc = sc)
  fit <- coxph(Surv(t, e) ~ sc, data = d)
  c0 <- concordance(fit)$concordance
  n <- nrow(d)
  bs <- numeric(nb)
  for (i in seq_len(nb)) {
    idx <- sample(n, n, replace = TRUE)
    di <- d[idx, ]
    fi <- try(coxph(Surv(t, e) ~ sc, data = di), silent = TRUE)
    bs[i] <- if (inherits(fi, "try-error")) NA else concordance(fi)$concordance
  }
  bs <- bs[!is.na(bs)]
  c(c0, quantile(bs, c(0.025, 0.975), names = FALSE))
}

res <- list()
for (pid in CAND) {
  sub <- pairs[pairs$pmid == pid, ]
  genes <- unique(sub$gene); coefs <- sub$coef[match(genes, sub$gene)]
  for (co in INDEP) {
    m <- exprs[[co]]; sv <- surv[surv$cohort == co, ]
    cols <- intersect(sv$sample_id, colnames(m))
    if (length(cols) < 30) next
    avail <- genes %in% rownames(m)
    if (mean(avail) < 0.8) next
    g <- genes[avail]; b <- coefs[avail]
    x <- m[g, cols, drop = FALSE]
    v <- apply(x, 1, var, na.rm = TRUE); k <- is.finite(v) & v > 0
    if (sum(k) < 2) next
    x <- x[k, , drop = FALSE]; b <- b[k]
    z <- t(scale(t(x))); sc <- as.numeric(colSums(z * b))
    s <- sv[match(cols, sv$sample_id), ]
    r <- ci_boot(s$os_time_months, s$os_event, sc)
    res[[length(res) + 1]] <- data.frame(
      pmid = pid, cohort = co, n_genes = length(genes), n_meas = sum(avail),
      n = sum(!is.na(s$os_time_months) & s$os_time_months > 0),
      events = sum(s$os_event == 1, na.rm = TRUE),
      C = round(r[1], 3), lo = round(r[2], 3), hi = round(r[3], 3),
      stringsAsFactors = FALSE)
  }
}
out <- do.call(rbind, res)
write.csv(out, "04_tables/SR_W4_candidates.csv", row.names = FALSE)

cat("=== 逐队列 C-index（含 95% bootstrap CI）===\n")
for (pid in CAND) {
  d <- out[out$pmid == pid, ]
  cat("\n", pid, " (", unique(d$n_genes), " genes)\n", sep = "")
  for (i in seq_len(nrow(d))) {
    cat(sprintf("  %-12s n=%3d ev=%3d  C=%.3f (%.3f-%.3f)\n",
                d$cohort[i], d$n[i], d$events[i], d$C[i], d$lo[i], d$hi[i]))
  }
  cat(sprintf("  median across cohorts = %.3f\n", median(d$C)))
}

cat("\n=== 留一队列（去掉每个队列后剩余队列的中位 C）===\n")
for (pid in CAND) {
  d <- out[out$pmid == pid, ]
  cat("\n", pid, ": full median = ", sprintf("%.3f", median(d$C)), "\n", sep = "")
  for (co in d$cohort) {
    rest <- d$C[d$cohort != co]
    if (length(rest) >= 2)
      cat(sprintf("  without %-12s -> median %.3f  (delta %+.3f)\n",
                  co, median(rest), median(rest) - median(d$C)))
  }
}
cat("\n输出 04_tables/SR_W4_candidates.csv\n")
