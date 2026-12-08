## W5：候选模型的临床增量价值
## 主分析：基础模型 = 分期（4 个独立队列，统一口径）
## 次要分析：基础模型 = 年龄 + 分期（仅 TCGA，唯一有年龄的队列）
## 输出：04_tables/SR_W5_clinical.csv、SR_W5_pooled.csv
suppressMessages({library(survival); library(qs)})
say <- function(...) cat(sprintf(...), "\n", sep = "")
set.seed(20261204)
proc <- "01_data/processed"

## ---------------- 读入 ----------------
load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD"   = file.path(proc, "tcga_paad_expr.qs"),
    "GSE62452"    = file.path(proc, "gse62452_expr.qs"),
    "GSE57495"    = file.path(proc, "gse57495_expr.qs"),
    "GSE183795"   = file.path(proc, "gse183795_symbol.rds"),
    "E-MTAB-6134" = file.path(proc, "emtab6134_symbol.rds"), NULL)
  if (is.null(f) || !file.exists(f)) return(NULL)
  if (grepl("\\.qs$", f)) qread(f) else readRDS(f)
}

pairs <- read.csv("04_tables/SR_pairs_for_R_v42.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
clin <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors = FALSE)
CO <- c("TCGA-PAAD", "GSE183795", "GSE62452", "GSE57495")
CAND <- c("35002712", "33731794")
EXPR <- lapply(CO, load_expr); names(EXPR) <- CO

## ---------------- 打分（队列内 z-score 加权） ----------------
make_score <- function(pid, co) {
  sub <- pairs[pairs$pmid == pid, ]
  genes <- unique(sub$gene); coefs <- sub$coef[match(genes, sub$gene)]
  m <- EXPR[[co]]
  av <- genes %in% rownames(m)
  if (mean(av) < 0.8) return(NULL)
  g <- genes[av]; b <- coefs[av]
  x <- m[g, , drop = FALSE]
  v <- apply(x, 1, var, na.rm = TRUE); keep <- is.finite(v) & v > 0
  x <- x[keep, , drop = FALSE]; b <- b[keep]
  z <- t(scale(t(x)))
  list(score = as.numeric(colSums(z * b)), samples = colnames(m),
       n_used = sum(keep), n_total = length(genes))
}

## ---------------- 分期折叠 ----------------
mk_stage <- function(s) {
  s <- toupper(s)
  o <- rep(NA_character_, length(s))
  o[s %in% c("I", "II")] <- s[s %in% c("I", "II")]
  o[s %in% c("III", "IV")] <- "III-IV"
  factor(o, levels = c("I", "II", "III-IV"))
}

## ---------------- 单队列分析 ----------------
delta_C <- function(m0, m2, d, B = 1000) {
  c0 <- concordance(m0)$concordance
  c2 <- concordance(m2)$concordance
  obs <- c2 - c0
  ## paired bootstrap CI + Harrell optimism
  bo <- numeric(B); bt <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample(nrow(d), replace = TRUE)
    db <- d[ii, ]
    f0 <- try(coxph(m0$formula, data = db), silent = TRUE)
    f2 <- try(coxph(m2$formula, data = db), silent = TRUE)
    if (inherits(f0, "try-error") || inherits(f2, "try-error")) { bo[b] <- NA; bt[b] <- NA; next }
    bo[b] <- concordance(f2)$concordance - concordance(f0)$concordance
    bt[b] <- concordance(f2, newdata = d)$concordance -
             concordance(f0, newdata = d)$concordance
  }
  ci <- quantile(bo, c(.025, .975), na.rm = TRUE)
  opt <- mean(bo - bt, na.rm = TRUE)
  list(c0 = c0, c2 = c2, delta = obs, lo = ci[1], hi = ci[2],
       delta_corr = obs - opt, opt = opt)
}

res <- list(); pooled <- list()
for (pid in CAND) {
  for (co in CO) {
    sc <- make_score(pid, co)
    if (is.null(sc)) { say("%s / %s: 覆盖率不足，跳过", pid, co); next }
    d <- clin[clin$cohort == co, ]
    d <- d[!is.na(d$stage) & d$stage != "", ]
    idx <- match(d$sample_id, sc$samples)
    d$score <- sc$score[idx]
    d <- d[!is.na(d$score) & !is.na(d$os_months) & d$os_months > 0, ]
    if (nrow(d) < 40 || sum(d$os_event) < 20) {
      say("%s / %s: n=%d 事件=%d，样本不足，跳过", pid, co, nrow(d), sum(d$os_event)); next
    }
    d$stage3 <- mk_stage(d$stage)
    d$score_z <- as.numeric(scale(d$score))
    d$t <- d$os_months; d$e <- d$os_event

    m0 <- coxph(Surv(t, e) ~ stage3, data = d)
    m1 <- coxph(Surv(t, e) ~ stage3 + offset(score_z), data = d)   # 系数固定=1
    m2 <- coxph(Surv(t, e) ~ stage3 + score_z, data = d)           # 系数重估
    lr <- anova(m0, m2)
    dc <- delta_C(m0, m2, d, B = 1000)
    hr <- exp(coef(m2))[["score_z"]]
    hrs <- summary(m2)$conf.int
    p_hr <- summary(m2)$coefficients["score_z", "Pr(>|z|)"]

    res[[length(res) + 1]] <- data.frame(
      pmid = pid, cohort = co, model = "stage", n = nrow(d), events = sum(d$e),
      n_genes_used = sc$n_used, n_genes_total = sc$n_total,
      C_base = round(dc$c0, 3), C_fixed = round(concordance(m1)$concordance, 3),
      C_est = round(dc$c2, 3),
      dC = round(dc$delta, 3), dC_lo = round(dc$lo, 3), dC_hi = round(dc$hi, 3),
      dC_corrected = round(dc$delta_corr, 3),
      HR_perSD = round(hr, 3), HR_lo = round(hrs["score_z", "lower .95"], 3),
      HR_hi = round(hrs["score_z", "upper .95"], 3),
      p_HR = signif(p_hr, 3),
      LR_chisq = round(lr$Chisq[2], 2), LR_df = lr$Df[2],
      LR_p = signif(lr$`Pr(>|Chi|)`[2], 3),
      stringsAsFactors = FALSE)
    say("%s / %-11s n=%3d ev=%3d | C %.3f→%.3f (fixed %.3f) dC %+0.3f [%+0.3f,%+0.3f] corr %+0.3f | HR/SD %.2f | LR p=%.3g",
        pid, co, nrow(d), sum(d$e), dc$c0, dc$c2, concordance(m1)$concordance,
        dc$delta, dc$lo, dc$hi, dc$delta_corr, hr, lr$`Pr(>|Chi|)`[2])

    ## 汇总到 pooled
    d$pmid <- pid; d$cohort2 <- co
    pooled[[paste(pid, co)]] <- d[, c("pmid", "cohort2", "t", "e", "stage3", "score_z")]
  }
}

out <- do.call(rbind, res)
write.csv(out, "04_tables/SR_W5_clinical.csv", row.names = FALSE)
say("\n=== 主分析（分期为基础）已写出，%d 行 ===", nrow(out))

## ---------------- 汇总：跨队列中位 ----------------
say("\n=== 跨队列汇总 ===")
for (pid in CAND) {
  s <- out[out$pmid == pid, ]
  say("%s: %d 队列 | 中位 dC %+0.3f | 中位 dC_corrected %+0.3f | LR p<0.05 的队列 %d/%d",
      pid, nrow(s), median(s$dC), median(s$dC_corrected),
      sum(s$LR_p < 0.05), nrow(s))
}

## ---------------- 池化（队列作分层） ----------------
say("\n=== 池化分析（strata = cohort） ===")
pool <- do.call(rbind, pooled)
pr <- list()
for (pid in CAND) {
  d <- pool[pool$pmid == pid, ]
  d$cohort2 <- factor(d$cohort2)
  f0 <- coxph(Surv(t, e) ~ stage3 + strata(cohort2), data = d)
  f2 <- coxph(Surv(t, e) ~ stage3 + score_z + strata(cohort2), data = d)
  f1 <- coxph(Surv(t, e) ~ stage3 + offset(score_z) + strata(cohort2), data = d)
  lr <- anova(f0, f2)
  ## 分层 C-index
  c0 <- concordance(f0)$concordance; c2 <- concordance(f2)$concordance
  c1 <- concordance(f1)$concordance
  ## 分层 bootstrap
  B <- 1000; bo <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample(nrow(d), replace = TRUE)
    db <- d[ii, ]
    g0 <- try(coxph(Surv(t, e) ~ stage3 + strata(cohort2), data = db), silent = TRUE)
    g2 <- try(coxph(Surv(t, e) ~ stage3 + score_z + strata(cohort2), data = db), silent = TRUE)
    if (inherits(g0, "try-error") || inherits(g2, "try-error")) { bo[b] <- NA; next }
    bo[b] <- concordance(g2, newdata = db)$concordance -
             concordance(g0, newdata = db)$concordance
  }
  ci <- quantile(bo, c(.025, .975), na.rm = TRUE)
  hr <- exp(coef(f2))[["score_z"]]
  ci_hr <- exp(confint(f2))["score_z", ]
  pr[[pid]] <- data.frame(
    pmid = pid, model = "stage + strata(cohort)", n = nrow(d), events = sum(d$e),
    C_base = round(c0, 3), C_fixed = round(c1, 3), C_est = round(c2, 3),
    dC = round(c2 - c0, 3), dC_lo = round(ci[1], 3), dC_hi = round(ci[2], 3),
    HR_perSD = round(hr, 3), HR_lo = round(ci_hr[1], 3), HR_hi = round(ci_hr[2], 3),
    LR_chisq = round(lr$Chisq[2], 2), LR_df = lr$Df[2],
    LR_p = signif(lr$`Pr(>|Chi|)`[2], 3), stringsAsFactors = FALSE)
  say("%s: n=%d ev=%d | C %.3f→%.3f (fixed %.3f) | dC %+0.3f [%+0.3f,%+0.3f] | HR/SD %.2f (%.2f-%.2f) | LR p=%.3g",
      pid, nrow(d), sum(d$e), c0, c2, c1, c2 - c0, ci[1], ci[2], hr,
      ci_hr[1], ci_hr[2], lr$`Pr(>|Chi|)`[2])
}
pout <- do.call(rbind, pr)
write.csv(pout, "04_tables/SR_W5_pooled.csv", row.names = FALSE)

## ---------------- 次要：TCGA 的年龄 + 分期 ----------------
say("\n=== 次要分析（TCGA：年龄 + 分期） ===")
sec <- list()
tc <- out  # placeholder
for (pid in CAND) {
  sc <- make_score(pid, "TCGA-PAAD")
  d <- clin[clin$cohort == "TCGA-PAAD", ]
  d <- d[!is.na(d$stage) & d$stage != "" & !is.na(d$age), ]
  d$score <- sc$score[match(d$sample_id, sc$samples)]
  d <- d[!is.na(d$score), ]
  d$stage3 <- mk_stage(d$stage); d$score_z <- as.numeric(scale(d$score))
  d$t <- d$os_months; d$e <- d$os_event
  a0 <- coxph(Surv(t, e) ~ age + stage3, data = d)
  a1 <- coxph(Surv(t, e) ~ age + stage3 + offset(score_z), data = d)
  a2 <- coxph(Surv(t, e) ~ age + stage3 + score_z, data = d)
  lr <- anova(a0, a2)
  dc <- delta_C(a0, a2, d, B = 1000)
  sec[[pid]] <- data.frame(
    pmid = pid, model = "age + stage (TCGA only)", n = nrow(d), events = sum(d$e),
    C_base = round(dc$c0, 3), C_fixed = round(concordance(a1)$concordance, 3),
    C_est = round(dc$c2, 3), dC = round(dc$delta, 3),
    dC_lo = round(dc$lo, 3), dC_hi = round(dc$hi, 3),
    dC_corrected = round(dc$delta_corr, 3),
    HR_perSD = round(exp(coef(a2))[["score_z"]], 3),
    LR_p = signif(lr$`Pr(>|Chi|)`[2], 3), stringsAsFactors = FALSE)
  say("%s: n=%d ev=%d | C %.3f→%.3f (fixed %.3f) | dC %+0.3f [%+0.3f,%+0.3f] | LR p=%.3g",
      pid, nrow(d), sum(d$e), dc$c0, dc$c2, concordance(a1)$concordance,
      dc$delta, dc$lo, dc$hi, lr$`Pr(>|Chi|)`[2])
}
sout <- do.call(rbind, sec)
write.csv(sout, "04_tables/SR_W5_secondary_TCGA.csv", row.names = FALSE)
say("\n完成。")
