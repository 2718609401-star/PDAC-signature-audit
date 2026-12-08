## s43: W5 全量临床增量扫描
## 目的：把"两个候选模型 +0.046~+0.104"扩展为 111 个模型的分布，消除"按结果挑模型"
## 不做 bootstrap（点估计足够看分布）；候选两篇的 CI 仍用 s23 的结果
suppressMessages({library(survival); library(qs)})
set.seed(20261204)
proc <- "01_data/processed"

load_expr <- function(co) {
  f <- switch(co,
    "TCGA-PAAD" = file.path(proc, "tcga_paad_expr.qs"),
    "GSE62452"  = file.path(proc, "gse62452_expr.qs"),
    "GSE57495"  = file.path(proc, "gse57495_expr.qs"),
    "GSE183795" = file.path(proc, "gse183795_symbol.rds"), NULL)
  if (is.null(f) || !file.exists(f)) return(NULL)
  if (grepl("\\.qs$", f)) qread(f) else readRDS(f)
}

pairs <- read.csv("04_tables/SR_pairs_for_R_v42.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
clin  <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors = FALSE)
lay   <- read.csv("04_tables/SR_main_layered_v2.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
CO <- c("TCGA-PAAD", "GSE183795", "GSE62452", "GSE57495")
M <- lapply(CO, load_expr); names(M) <- CO

mk_stage <- function(s) {
  s <- toupper(trimws(s)); o <- rep(NA_character_, length(s))
  o[s %in% c("I", "II")] <- s[s %in% c("I", "II")]
  o[s %in% c("III", "IV")] <- "III-IV"
  factor(o, levels = c("I", "II", "III-IV"))
}

Cof <- function(f, d) {
  fit <- try(coxph(f, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(NA_real_)
  as.numeric(concordance(fit)$concordance)
}

rows <- list()
for (pid in unique(lay$pmid)) {
  sub <- pairs[pairs$pmid == pid, ]
  if (nrow(sub) < 2) next
  g <- unique(sub$gene)
  if (length(g) < 3) next
  b <- sub$coef[match(g, sub$gene)]
  L <- lay$L_final[lay$pmid == pid][1]
  for (co in CO) {
    m <- M[[co]]; if (is.null(m)) next
    av <- g %in% rownames(m)
    if (mean(av) < 0.8) next
    gg <- g[av]; bb <- b[av]
    x <- m[gg, , drop = FALSE]
    v <- apply(x, 1, var, na.rm = TRUE); k <- is.finite(v) & v > 0
    if (sum(k) < 3) next
    z <- t(scale(t(x[k, , drop = FALSE])))
    sc <- as.numeric(colSums(z * bb[k]))
    names(sc) <- colnames(m)

    d <- clin[clin$cohort == co & !is.na(clin$stage) & clin$stage != "", ]
    if (nrow(d) < 15) next
    d$score <- sc[match(d$sample_id, names(sc))]
    d <- d[!is.na(d$score) & !is.na(d$os_months) & d$os_months > 0, ]
    if (nrow(d) < 40 || sum(d$os_event) < 20) next
    d$stage3 <- mk_stage(d$stage)
    d <- d[!is.na(d$stage3), ]
    if (nrow(d) < 40 || sum(d$os_event) < 20) next
    if (length(unique(d$stage3)) < 2) next
    d$score_z <- as.numeric(scale(d$score))
    d$t <- d$os_months; d$e <- d$os_event

    ## 弱基线：仅分期
    c0 <- Cof(Surv(t, e) ~ stage3, d)
    c1 <- Cof(Surv(t, e) ~ stage3 + score_z, d)
    ## 强基线：分期 + 分级（+ 年龄，若可得）
    d$grd <- ifelse(d$grade %in% c("G1", "G2"), "G1-2",
                    ifelse(d$grade %in% c("G3", "G4"), "G3-4", NA))
    d$grd <- factor(d$grd, levels = c("G1-2", "G3-4"))
    has_g <- sum(!is.na(d$grd)) >= 40 && length(unique(na.omit(d$grd))) == 2
    has_a <- "age" %in% names(d) && sum(!is.na(d$age)) >= 40
    fs <- if (has_g && has_a) Surv(t, e) ~ stage3 + grd + age
          else if (has_g)     Surv(t, e) ~ stage3 + grd
          else                Surv(t, e) ~ stage3 + score_z * 0
    bl <- if (has_g && has_a) "stage+grade+age" else if (has_g) "stage+grade" else "stage only"
    if (has_g) {
      cs0 <- Cof(fs, d)
      cs1 <- Cof(if (has_g && has_a) Surv(t, e) ~ stage3 + grd + age + score_z
                 else Surv(t, e) ~ stage3 + grd + score_z, d)
    } else { cs0 <- c0; cs1 <- c1 }

    rows[[length(rows) + 1]] <- data.frame(
      pmid = pid, L = L, cohort = co, n = nrow(d), events = sum(d$e), base = bl,
      C_stage = c0, C_stage_score = c1, dC_weak = c1 - c0,
      C_strong = cs0, C_strong_score = cs1, dC_strong = cs1 - cs0)
  }
}
res <- do.call(rbind, rows)
write.csv(res, "04_tables/SR_W5_sweep111.csv", row.names = FALSE, fileEncoding = "UTF-8")

cat("模型数:", length(unique(res$pmid)), " 模型-队列对:", nrow(res), "\n\n")
for (v in c("dC_weak", "dC_strong")) {
  cat("===", v, "===\n")
  print(summary(res[[v]]))
  cat("  正值比例:", sprintf("%.1f%%", 100 * mean(res[[v]] > 0, na.rm = TRUE)),
      "  >=0.05:", sum(res[[v]] >= 0.05, na.rm = TRUE),
      "  >=0.10:", sum(res[[v]] >= 0.10, na.rm = TRUE), "\n")
  ag <- aggregate(res[[v]], list(pmid = res$pmid), median, na.rm = TRUE)
  names(ag)[2] <- "dC"
  cat("  按模型聚合(每模型取中位): n=", nrow(ag), " median=", sprintf("%.4f", median(ag$dC)),
      " 正值:", sum(ag$dC > 0), "\n\n", sep = "")
}
cat("=== 按 L3/L2 分层的模型级中位 dC_strong ===\n")
ag <- aggregate(res$dC_strong, list(pmid = res$pmid, L = res$L), median, na.rm = TRUE)
names(ag)[3] <- "dC"
print(tapply(ag$dC, ag$L, function(x) sprintf("n=%d median=%.4f", length(x), median(x))))
