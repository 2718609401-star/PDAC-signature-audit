# Step 1: 胰腺癌 TME 免疫排斥相关分子筛选
# 输入: TCGA-PAAD 表达 (log2) + 临床 (OS)
# 输出: 候选分子表 (按 CD8 负相关 x 生存风险 排序)
# 日期: 2026-12-01

.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages({
  library(qs); library(data.table); library(survival)
  library(org.Hs.eg.db); library(AnnotationDbi)
})

set.seed(20261201)
dir.create("04_tables", showWarnings = FALSE)

## ---------- 1. 读入 ----------
expr <- qread("01_data/processed/tcga_paad_expr.qs")
clin <- as.data.frame(qread("01_data/processed/tcga_paad_clin.qs"))

cat("expr:", nrow(expr), "genes x", ncol(expr), "samples\n")
cat("clin:", nrow(clin), "rows; events =", sum(clin$status == 1), "\n")

# 对齐
common <- intersect(colnames(expr), clin$sample)
expr <- expr[, common, drop = FALSE]
clin <- clin[match(common, clin$sample), ]
stopifnot(identical(colnames(expr), clin$sample))
cat("aligned samples:", length(common), "\n")

# 去重基因名（保留表达均值最高的一条）
if (any(duplicated(rownames(expr)))) {
  mu <- rowMeans(expr)
  ord <- order(rownames(expr), -mu)
  expr <- expr[ord, ]
  expr <- expr[!duplicated(rownames(expr)), ]
  cat("after dedup:", nrow(expr), "genes\n")
}

## ---------- 2. 表达过滤 ----------
expr_rate <- rowMeans(expr > 1)
keep <- expr_rate >= 0.30
cat("expressed in >=30% samples:", sum(keep), "genes\n")
expr_f <- expr[keep, , drop = FALSE]
expr_rate <- expr_rate[keep]

## ---------- 3. CD8 / 细胞毒评分 ----------
z <- function(x) (x - mean(x)) / sd(x)
cd8_genes <- intersect(c("CD8A", "CD8B"), rownames(expr_f))
cyt_genes <- intersect(c("GZMB", "PRF1", "NKG7", "GNLY"), rownames(expr_f))
cat("CD8 genes found:", paste(cd8_genes, collapse = ","), "\n")
cat("cyt genes found:", paste(cyt_genes, collapse = ","), "\n")

cd8_score <- colMeans(t(apply(expr_f[cd8_genes, , drop = FALSE], 1, z)))
cyt_score <- colMeans(t(apply(expr_f[cyt_genes, , drop = FALSE], 1, z)))
cat("cd8_score range:", paste(round(range(cd8_score), 2), collapse = " to "), "\n")

## ---------- 4. 逐基因: Spearman vs CD8 + Cox ----------
genes <- rownames(expr_f)
res <- data.table(
  gene = genes,
  rho_cd8 = NA_real_,
  p_cd8 = NA_real_,
  HR_per_SD = NA_real_,
  cox_p = NA_real_,
  expr_rate = as.numeric(expr_rate)
)

for (i in seq_along(genes)) {
  g <- genes[i]
  x <- as.numeric(expr_f[g, ])
  if (sd(x) == 0) next
  ct <- suppressWarnings(cor.test(x, cd8_score, method = "spearman", exact = FALSE))
  res$rho_cd8[i] <- unname(ct$estimate)
  res$p_cd8[i] <- ct$p.value
  fit <- tryCatch(
    coxph(Surv(time_days, status) ~ z(x), data = clin),
    error = function(e) NULL
  )
  if (!is.null(fit)) {
    s <- summary(fit)
    res$HR_per_SD[i] <- s$coefficients[1, "exp(coef)"]
    res$cox_p[i] <- s$coefficients[1, "Pr(>|z|)"]
  }
  if (i %% 2000 == 0) cat("  processed", i, "/", length(genes), "\n")
}

res[, fdr_cd8 := p.adjust(p_cd8, "BH")]
res[, fdr_cox := p.adjust(cox_p, "BH")]

## ---------- 5. 可测性注释 (分泌 / 膜) ----------
go_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys = c("GO:0005576", "GO:0005615", "GO:0005886", "GO:0009986"),
  keytype = "GOALL", columns = c("SYMBOL", "GOALL")
))
secreted <- unique(go_map$SYMBOL[go_map$GOALL %in% c("GO:0005576", "GO:0005615")])
membrane <- unique(go_map$SYMBOL[go_map$GOALL %in% c("GO:0005886", "GO:0009986")])
cat("secreted genes:", length(secreted), "; membrane genes:", length(membrane), "\n")

res[, secreted := gene %in% secreted]
res[, membrane := gene %in% membrane]
res[, testable := secreted | membrane]

## ---------- 6. 筛选与排序 ----------
# 主条件: CD8 负相关 + 生存风险 + 可测
res[, pass_cd8 := !is.na(rho_cd8) & rho_cd8 < -0.20 & fdr_cd8 < 0.05]
res[, pass_cox := !is.na(HR_per_SD) & HR_per_SD > 1 & cox_p < 0.05]
res[, tier := fcase(
  pass_cd8 & pass_cox & testable & rho_cd8 < -0.30 & HR_per_SD > 1.3, "A",
  pass_cd8 & pass_cox & testable, "B",
  pass_cd8 & testable, "C",
  default = "D"
)]
res[, score := (-rho_cd8) * log2(HR_per_SD)]

all_out <- res[order(-score)]
fwrite(all_out, "04_tables/Step1_candidates_all.csv")

top <- all_out[tier %in% c("A", "B")][1:min(30, .N)]
fwrite(top, "04_tables/Step1_top30.csv")

## ---------- 7. 摘要 ----------
cat("\n===== tier counts =====\n")
print(table(res$tier))
cat("\n===== top 30 preview =====\n")
print(top[, .(gene, rho_cd8 = round(rho_cd8, 3), fdr_cd8 = signif(fdr_cd8, 2),
              HR_per_SD = round(HR_per_SD, 2), cox_p = signif(cox_p, 2),
              expr_rate = round(expr_rate, 2), secreted, membrane, tier, score = round(score, 2))])

cat("\nDONE\n")
