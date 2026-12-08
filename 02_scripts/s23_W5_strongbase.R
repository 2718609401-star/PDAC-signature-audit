## W5 补充：加强临床基线 + 反向增量
## 基线：stage + grade_bin（G1-2 vs G3-4），TCGA 另加 age
## 关键问题：签名相对"强基线"的增量，以及临床变量相对签名本身的增量
suppressMessages({library(survival); library(qs)})
say <- function(...) cat(sprintf(...), "\n", sep = "")
set.seed(20261204)
proc <- "01_data/processed"

load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD"   = file.path(proc, "tcga_paad_expr.qs"),
    "GSE62452"    = file.path(proc, "gse62452_expr.qs"),
    "GSE57495"    = file.path(proc, "gse57495_expr.qs"),
    "GSE183795"   = file.path(proc, "gse183795_symbol.rds"), NULL)
  if (is.null(f) || !file.exists(f)) return(NULL)
  if (grepl("\\.qs$", f)) qread(f) else readRDS(f)
}

pairs <- read.csv("04_tables/SR_pairs_for_R_v42.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
clin <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors = FALSE)
CAND <- c("35002712", "33731794")
CO <- c("TCGA-PAAD", "GSE183795", "GSE62452", "GSE57495")

mk_score <- function(pid, co, m) {
  sub <- pairs[pairs$pmid == pid, ]
  genes <- unique(sub$gene); coefs <- sub$coef[match(genes, sub$gene)]
  av <- genes %in% rownames(m)
  if (mean(av) < 0.8) return(NULL)
  g <- genes[av]; b <- coefs[av]
  x <- m[g, , drop = FALSE]
  v <- apply(x, 1, var, na.rm = TRUE); keep <- is.finite(v) & v > 0
  z <- t(scale(t(x[keep, , drop = FALSE])))   # genes x samples，按基因中心化
  list(score = as.numeric(colSums(z * b[keep])), samples = colnames(m))
}

mk_stage <- function(s) {
  s <- toupper(s); o <- rep(NA_character_, length(s))
  o[s %in% c("I", "II")] <- s[s %in% c("I", "II")]
  o[s %in% c("III", "IV")] <- "III-IV"
  factor(o, levels = c("I", "II", "III-IV"))
}

## 通用：给两个模型算 C 与配对 bootstrap 差
cmp <- function(f_base, f_ext, d, B = 1000) {
  m0 <- coxph(f_base, data = d); m2 <- coxph(f_ext, data = d)
  c0 <- concordance(m0)$concordance; c2 <- concordance(m2)$concordance
  bo <- numeric(B); bt <- numeric(B)
  for (b in seq_len(B)) {
    db <- d[sample(nrow(d), replace = TRUE), ]
    g0 <- try(coxph(f_base, data = db), silent = TRUE)
    g2 <- try(coxph(f_ext, data = db), silent = TRUE)
    if (inherits(g0, "try-error") || inherits(g2, "try-error")) { bo[b] <- NA; bt[b] <- NA; next }
    bo[b] <- concordance(g2)$concordance - concordance(g0)$concordance
    bt[b] <- concordance(g2, newdata = d)$concordance -
             concordance(g0, newdata = d)$concordance
  }
  ci <- quantile(bo, c(.025, .975), na.rm = TRUE)
  opt <- mean(bo - bt, na.rm = TRUE)
  list(c0 = c0, c2 = c2, d = c2 - c0, lo = ci[1], hi = ci[2], corr = (c2 - c0) - opt)
}

out <- list()
for (pid in CAND) {
  for (co in CO) {
    m <- load_expr(co); if (is.null(m)) next
    sc <- mk_score(pid, co, m); if (is.null(sc)) { say("%s/%s 覆盖率不足", pid, co); next }
    d <- clin[clin$cohort == co & !is.na(clin$stage) & clin$stage != "", ]
    d$score <- sc$score[match(d$sample_id, sc$samples)]
    d <- d[!is.na(d$score) & !is.na(d$os_months) & d$os_months > 0, ]
    d$stage3 <- mk_stage(d$stage)
    d$grd <- ifelse(d$grade %in% c("G1", "G2"), "G1-2",
                    ifelse(d$grade %in% c("G3", "G4"), "G3-4", NA))
    d$grd <- factor(d$grd, levels = c("G1-2", "G3-4"))
    d$score_z <- as.numeric(scale(d$score))
    d$t <- d$os_months; d$e <- d$os_event

    has_grd <- sum(!is.na(d$grd)) >= 40 && length(unique(na.omit(d$grd))) == 2
    has_age <- sum(!is.na(d$age)) >= 40
    if (nrow(d) < 40 || sum(d$e) < 20) next

    ## --- 弱基线：stage ---
    w <- cmp(Surv(t, e) ~ stage3, Surv(t, e) ~ stage3 + score_z, d)
    ## --- 强基线：stage + grade (+ age) ---
    if (has_grd && has_age) {
      fs <- Surv(t, e) ~ stage3 + grd + age
      fe <- Surv(t, e) ~ stage3 + grd + age + score_z
      blab <- "stage+grade+age"
    } else if (has_grd) {
      fs <- Surv(t, e) ~ stage3 + grd
      fe <- Surv(t, e) ~ stage3 + grd + score_z
      blab <- "stage+grade"
    } else {
      fs <- Surv(t, e) ~ stage3
      fe <- Surv(t, e) ~ stage3 + score_z
      blab <- "stage (no grade)"
    }
    s <- cmp(fs, fe, d)
    ## --- 反向：score alone vs score + clinical ---
    if (has_grd && has_age) {
      r <- cmp(Surv(t, e) ~ score_z, Surv(t, e) ~ score_z + stage3 + grd + age, d)
    } else if (has_grd) {
      r <- cmp(Surv(t, e) ~ score_z, Surv(t, e) ~ score_z + stage3 + grd, d)
    } else {
      r <- cmp(Surv(t, e) ~ score_z, Surv(t, e) ~ score_z + stage3, d)
    }
    lr <- anova(coxph(fs, data = d), coxph(fe, data = d))

    out[[paste(pid, co)]] <- data.frame(
      pmid = pid, cohort = co, n = nrow(d), events = sum(d$e), base = blab,
      C_stage_only = round(w$c0, 3),
      C_base = round(s$c0, 3), C_base_plus_score = round(s$c2, 3),
      dC_over_base = round(s$d, 3), lo = round(s$lo, 3), hi = round(s$hi, 3),
      dC_corrected = round(s$corr, 3),
      C_score_alone = round(r$c0, 3),
      dC_clinical_over_score = round(r$d, 3),
      lo2 = round(r$lo, 3), hi2 = round(r$hi, 3),
      LR_p = signif(lr$`Pr(>|Chi|)`[2], 3), stringsAsFactors = FALSE)

    say("%s %-11s n=%3d ev=%3d | 基线[%s] C %.3f | +签名 %.3f | dC %+0.3f [%+0.3f,%+0.3f] corr %+0.3f | 签名单用 %.3f | 临床加成 %+0.3f | LR p=%.3g",
        pid, co, nrow(d), sum(d$e), blab, s$c0, s$c2, s$d, s$lo, s$hi, s$corr,
        r$c0, r$d, lr$`Pr(>|Chi|)`[2])
  }
}
o <- do.call(rbind, out)
write.csv(o, "04_tables/SR_W5_strongbase.csv", row.names = FALSE)

say("\n=== 汇总（按候选） ===")
for (pid in CAND) {
  s <- o[o$pmid == pid, ]
  say("%s: %d 队列 | 基线 C 中位 %.3f | +签名后 %.3f | dC 中位 %+0.3f（范围 %+0.3f~%+0.3f）| 临床对签名加成中位 %+0.3f",
      pid, nrow(s), median(s$C_base), median(s$C_base_plus_score),
      median(s$dC_over_base), min(s$dC_over_base), max(s$dC_over_base),
      median(s$dC_clinical_over_score))
}
say("\n=== 与弱基线（仅分期）对比 ===")
for (pid in CAND) {
  s <- o[o$pmid == pid, ]
  say("%s: 仅分期 dC 中位 %+0.3f → 强基线 dC 中位 %+0.3f（缩小 %.0f%%）",
      pid, median(s$C_base_plus_score - s$C_stage_only), median(s$dC_over_base),
      100 * (1 - median(s$dC_over_base) / median(s$C_base_plus_score - s$C_stage_only)))
}
