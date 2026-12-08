## s63_W5_sweep6.R
## W5 临床增量：把队列从 4 个扩到 6 个（补 GSE85916 与 E-MTAB-6134）
##
## 与 s43_W5_sweep.R 相同的建模口径，只改队列集合；并补上反向分析
## （临床变量加于签名之上）。
##
## 输出：
##   04_tables/SR_W5_sweep6.csv    正向：stage-only / stage+grade+age / 加签名
##   04_tables/SR_W5_reverse6.csv  反向：签名 alone / 签名+临床

suppressMessages({library(survival); library(qs)})
set.seed(20261204)
say <- function(...) cat(..., "\n", sep = "")
proc <- "01_data/processed"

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

pairs <- read.csv("04_tables/SR_pairs_for_R_v42.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
clin  <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors = FALSE)
lay   <- read.csv("04_tables/SR_main_layered_v2.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")

CO <- c("TCGA-PAAD", "GSE183795", "GSE62452", "GSE57495", "GSE85916", "E-MTAB-6134")
M <- lapply(CO, load_expr); names(M) <- CO
say("队列: ", paste(names(M)[!sapply(M, is.null)], collapse = ", "))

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

rows <- list(); rev_rows <- list()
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
    sc <- as.numeric(colSums(z * bb[k])); names(sc) <- colnames(m)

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
    bl <- if (has_g && has_a) "stage+grade+age" else if (has_g) "stage+grade" else "stage only"
    if (has_g) {
      fs <- if (has_a) Surv(t, e) ~ stage3 + grd + age else Surv(t, e) ~ stage3 + grd
      ff <- if (has_a) Surv(t, e) ~ stage3 + grd + age + score_z
            else        Surv(t, e) ~ stage3 + grd + score_z
      cs0 <- Cof(fs, d); cs1 <- Cof(ff, d)
    } else { cs0 <- c0; cs1 <- c1 }

    rows[[length(rows) + 1]] <- data.frame(
      pmid = pid, L = L, cohort = co, n = nrow(d), events = sum(d$e), base = bl,
      C_stage = c0, C_stage_score = c1, dC_weak = c1 - c0,
      C_strong = cs0, C_strong_score = cs1, dC_strong = cs1 - cs0,
      stringsAsFactors = FALSE)

    ## 反向：签名 alone vs 签名 + 临床
    f_s <- Surv(t, e) ~ score_z
    f_sc <- if (has_g && has_a) Surv(t, e) ~ score_z + stage3 + grd + age
            else if (has_g)     Surv(t, e) ~ score_z + stage3 + grd
            else                Surv(t, e) ~ score_z + stage3
    c_s <- Cof(f_s, d); c_sc <- Cof(f_sc, d)
    rev_rows[[length(rev_rows) + 1]] <- data.frame(
      pmid = pid, L = L, cohort = co, n = nrow(d), events = sum(d$e), base = bl,
      C_score = c_s, C_score_clin = c_sc, dC_clin = c_sc - c_s,
      stringsAsFactors = FALSE)
  }
}

res <- do.call(rbind, rows)
rev <- do.call(rbind, rev_rows)
write.csv(res, "04_tables/SR_W5_sweep6.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(rev, "04_tables/SR_W5_reverse6.csv", row.names = FALSE, fileEncoding = "UTF-8")

say("\n模型数: ", length(unique(res$pmid)), " 模型-队列对: ", nrow(res))
say("按队列: ", paste(names(table(res$cohort)), table(res$cohort), sep = "=", collapse = " "))
for (v in c("dC_weak", "dC_strong")) {
  a <- res[[v]]
  ag <- aggregate(a, list(pmid = res$pmid), median, na.rm = TRUE)
  say(sprintf("%s: 对级中位 %.4f | 模型级中位 %.4f | 正值 %d/%d | 模型级正值 %d/%d",
      v, median(a, na.rm = TRUE), median(ag$x, na.rm = TRUE),
      sum(a > 0, na.rm = TRUE), sum(!is.na(a)), sum(ag$x > 0), nrow(ag)))
}
ag <- aggregate(rev$dC_clin, list(pmid = rev$pmid), median, na.rm = TRUE)
say(sprintf("dC_clin: 对级中位 %.4f | 模型级中位 %.4f | 模型级正值 %d/%d",
    median(rev$dC_clin, na.rm = TRUE), median(ag$x, na.rm = TRUE),
    sum(ag$x > 0), nrow(ag)))
say("按 L3/L2 的模型级 dC_strong:")
ag2 <- aggregate(res$dC_strong, list(pmid = res$pmid, L = res$L), median, na.rm = TRUE)
print(tapply(ag2$x, ag2$L, function(x) sprintf("n=%d median=%.4f", length(x), median(x))))
