## s61_W5_optimism.R
## W5 临床增量：全量 114 模型的 optimism 校正（Harrell bootstrap）
##
## 背景：s43_W5_sweep.R 里，临床基线（stage+grade+age）与"基线+签名"
## 两个 Cox 模型都在同一队列上 in-sample 拟合并直接读 concordance，
## 因此带乐观偏倚。签名一侧的系数是文献给定的常数，不存在拟合，
## 但临床基线多拟合了一个 score_z 参数，ΔC 会略被压低。
##
## 本脚本对每个模型-队列对分别做 B 次 bootstrap：
##   optimism = C_apparent - mean_b C(bootstrap 系数, 原样本)
##   C_corrected = C_apparent - optimism
## 输出校正后的 C_base / C_full / ΔC。
##
## 输出：04_tables/SR_W5_optimism_20261207.csv

suppressMessages({library(survival); library(qs)})
say <- function(...) cat(..., "\n", sep = "")

proc <- "01_data/processed"
B <- as.integer(Sys.getenv("OPT_B", "300"))
LIMIT <- as.integer(Sys.getenv("OPT_LIMIT", "0"))
set.seed(20261207)

load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD"   = file.path(proc, "tcga_paad_expr.qs"),
    "GSE62452"    = file.path(proc, "gse62452_expr.qs"),
    "GSE57495"    = file.path(proc, "gse57495_expr.qs"),
    "GSE183795"   = file.path(proc, "gse183795_symbol.rds"),
    "GSE85916"    = file.path(proc, "gse85916_symbol.rds"),
    "E-MTAB-6134" = file.path(proc, "emtab6134_symbol.rds"), NULL)
  if (is.null(f) || !file.exists(f)) return(NULL)
  if (grepl("\\.qs$", f)) qread(f) else readRDS(f)
}

CO <- c("TCGA-PAAD", "GSE183795", "GSE62452", "GSE57495", "GSE85916", "E-MTAB-6134")
M <- lapply(CO, load_expr); names(M) <- CO
M <- M[!sapply(M, is.null)]
say("队列: ", paste(names(M), collapse = ", "))

pairs <- read.csv("04_tables/SR_pairs_for_R_v42.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
clin <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors = FALSE)
lay <- read.csv("04_tables/SR_main_layered_v2.csv", stringsAsFactors = FALSE,
                fileEncoding = "UTF-8-BOM")

mk_stage <- function(s) {
  s <- toupper(trimws(s))
  o <- rep(NA_character_, length(s))
  o[s %in% c("I", "II")] <- s[s %in% c("I", "II")]
  o[s %in% c("III", "IV")] <- "III-IV"
  factor(o, levels = c("I", "II", "III-IV"))
}

Cof <- function(f, d) {
  fit <- try(coxph(f, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(list(c = NA_real_, fit = NULL))
  list(c = as.numeric(concordance(fit)$concordance), fit = fit)
}

## Harrell optimism：bootstrap 重抽样拟合，回原样本评 C
## 小样本 + 少数事件时 bootstrap 会出现完全分离（系数趋于无穷），
## 此时 lp 极端、C 被拉到 0.4 以下，optimism 虚假放大到 0.15。
## 处理：系数绝对值超过 MAXBETA 的抽样视为不可靠，丢弃并计数。
MAXBETA <- as.numeric(Sys.getenv("MAXBETA", "5"))
optimism <- function(f, d, B, Cd) {
  ob <- numeric(0); n_bad <- 0
  for (b in seq_len(B)) {
    idx <- sample(nrow(d), replace = TRUE)
    db <- d[idx, , drop = FALSE]
    fb <- try(coxph(f, data = db), silent = TRUE)
    if (inherits(fb, "try-error")) { n_bad <- n_bad + 1; next }
    cf <- stats::coef(fb)
    if (any(!is.finite(cf)) || any(abs(cf) > MAXBETA)) { n_bad <- n_bad + 1; next }
    lp <- try(predict(fb, newdata = d, type = "lp"), silent = TRUE)
    if (inherits(lp, "try-error") || length(lp) != nrow(d)) { n_bad <- n_bad + 1; next }
    cb <- try(as.numeric(concordance(Surv(d$t, d$e) ~ lp, reverse = TRUE)$concordance),
              silent = TRUE)
    if (inherits(cb, "try-error") || !is.finite(cb)) { n_bad <- n_bad + 1; next }
    ob <- c(ob, Cd - cb)
  }
  if (!length(ob)) return(c(opt = NA_real_, n_used = 0, n_bad = n_bad))
  c(opt = mean(ob), n_used = length(ob), n_bad = n_bad)
}

t0 <- Sys.time()
say("B = ", B, " 开始")
rows <- list(); k <- 0
for (pid in unique(lay$pmid)) {
  sub <- pairs[pairs$pmid == pid, ]
  if (nrow(sub) < 2) next
  g <- unique(sub$gene)
  if (length(g) < 3) next
  bcoef <- sub$coef[match(g, sub$gene)]
  for (co in names(M)) {
    m <- M[[co]]
    av <- g %in% rownames(m)
    if (mean(av) < 0.8) next
    gg <- g[av]; bb <- bcoef[av]
    x <- m[gg, , drop = FALSE]
    v <- apply(x, 1, var, na.rm = TRUE)
    kk <- is.finite(v) & v > 0
    if (sum(kk) < 3) next
    z <- t(scale(t(x[kk, , drop = FALSE])))
    sc <- as.numeric(colSums(z * bb[kk])); names(sc) <- colnames(m)

    d <- clin[clin$cohort == co & !is.na(clin$stage) & clin$stage != "", ]
    if (nrow(d) < 15) next
    d$score <- sc[match(d$sample_id, names(sc))]
    d <- d[!is.na(d$score) & !is.na(d$os_months) & d$os_months > 0, ]
    if (nrow(d) < 40 || sum(d$os_event) < 20) next
    d$stage3 <- mk_stage(d$stage)
    d$grd <- ifelse(d$grade %in% c("G1", "G2"), "G1-2",
                    ifelse(d$grade %in% c("G3", "G4"), "G3-4", NA))
    d$grd <- factor(d$grd, levels = c("G1-2", "G3-4"))
    has_g <- sum(!is.na(d$grd)) >= 40 && length(unique(na.omit(d$grd))) == 2
    has_a <- "age" %in% names(d) && sum(!is.na(d$age)) >= 40
    need <- c("stage3", "score", "os_months", "os_event")
    if (has_g) need <- c(need, "grd")
    if (has_a) need <- c(need, "age")
    d <- d[complete.cases(d[, need]), ]
    if (nrow(d) < 40 || length(unique(d$stage3)) < 2) next
    d$score_z <- as.numeric(scale(d$score)); d$t <- d$os_months; d$e <- d$os_event

    fb <- if (has_g && has_a) Surv(t, e) ~ stage3 + grd + age
          else if (has_g)     Surv(t, e) ~ stage3 + grd
          else                Surv(t, e) ~ stage3
    ff <- if (has_g && has_a) Surv(t, e) ~ stage3 + grd + age + score_z
          else if (has_g)     Surv(t, e) ~ stage3 + grd + score_z
          else                Surv(t, e) ~ stage3 + score_z

    rb <- Cof(fb, d); rf <- Cof(ff, d)
    if (is.na(rb$c) || is.na(rf$c)) next
    ob <- optimism(fb, d, B, rb$c)
    of <- optimism(ff, d, B, rf$c)
    if (is.na(ob["opt"]) || is.na(of["opt"])) next

    rows[[length(rows) + 1]] <- data.frame(
      pmid = pid, L = lay$layer[match(pid, lay$pmid)], cohort = co,
      n = nrow(d), events = sum(d$e), base = if (has_g && has_a) "stage+grade+age"
        else if (has_g) "stage+grade" else "stage only",
      C_base = round(rb$c, 4), C_full = round(rf$c, 4), dC = round(rf$c - rb$c, 4),
      opt_base = round(ob["opt"], 4), opt_full = round(of["opt"], 4),
      C_base_c = round(rb$c - ob["opt"], 4), C_full_c = round(rf$c - of["opt"], 4),
      dC_corrected = round((rf$c - of["opt"]) - (rb$c - ob["opt"]), 4),
      boot_used_base = ob["n_used"], boot_bad_base = ob["n_bad"],
      boot_used_full = of["n_used"], boot_bad_full = of["n_bad"],
      stringsAsFactors = FALSE)
    k <- k + 1
    if (LIMIT > 0 && k >= LIMIT) { say("达到 LIMIT=", LIMIT, " 提前结束"); break }
    if (k %% 25 == 0) say("  ", k, " 对 | ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
  }
}

o <- do.call(rbind, rows)
write.csv(o, sprintf("04_tables/SR_W5_optimism%s_20261207.csv", if (LIMIT > 0) paste0("_test", LIMIT) else ""), row.names = FALSE)

say("\n=== 完成：", nrow(o), " 对 / ", length(unique(o$pmid)), " 模型 ===")
say("ΔC 未校正 中位: ", round(median(o$dC), 4))
say("ΔC 校正后 中位: ", round(median(o$dC_corrected), 4))
say("校正量 中位: ", round(median(o$opt_full - o$opt_base), 4),
    "（正值 = 校正后 ΔC 变大）")
say("ΔC 校正后为正: ", sum(o$dC_corrected > 0), "/", nrow(o),
    " (", round(100 * mean(o$dC_corrected > 0)), "%)")
ag <- aggregate(o$dC, list(pmid = o$pmid), median, na.rm = TRUE)
agc <- aggregate(o$dC_corrected, list(pmid = o$pmid), median, na.rm = TRUE)
say("模型级 ΔC 中位: 未校正 ", round(median(ag$x), 4),
    " | 校正后 ", round(median(agc$x), 4))
say("模型级 ΔC 校正后为正: ", sum(agc$x > 0), "/", nrow(agc))
