# Step 1 v2: 控制肿瘤纯度后的免疫排斥分子筛选
# 相对 v1 的修正:
#   1) 计算上皮纯度代理分数 (EPCAM/KRT19/KRT8/KRT18/CDH1/KRT7)
#   2) 剔除与纯度强相关的基因 (|rho| > 0.6)
#   3) 与 CD8 的相关性改为"控制纯度后的偏 Spearman"
#   4) Cox 模型加入纯度协变量
# 日期: 2026-12-01

.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages({
  library(qs); library(data.table); library(survival)
  library(org.Hs.eg.db); library(AnnotationDbi)
})

set.seed(20261201)
dir.create("04_tables", showWarnings = FALSE)

expr <- qread("01_data/processed/tcga_paad_expr.qs")
clin <- as.data.frame(qread("01_data/processed/tcga_paad_clin.qs"))
common <- intersect(colnames(expr), clin$sample)
expr <- expr[, common, drop = FALSE]
clin <- clin[match(common, clin$sample), ]
stopifnot(identical(colnames(expr), clin$sample))

if (any(duplicated(rownames(expr)))) {
  mu <- rowMeans(expr)
  expr <- expr[order(rownames(expr), -mu), ]
  expr <- expr[!duplicated(rownames(expr)), ]
}

expr_rate <- rowMeans(expr > 1)
expr <- expr[expr_rate >= 0.30, , drop = FALSE]
expr_rate <- expr_rate[expr_rate >= 0.30]
cat("genes after expression filter:", nrow(expr), "\n")

z <- function(x) (x - mean(x)) / sd(x)

## ---------- 纯度代理 ----------
epi <- intersect(c("EPCAM", "KRT19", "KRT8", "KRT18", "CDH1", "KRT7"), rownames(expr))
cat("purity markers:", paste(epi, collapse = ","), "\n")
purity <- colMeans(t(apply(expr[epi, , drop = FALSE], 1, z)))

## ---------- CD8 score ----------
cd8_genes <- intersect(c("CD8A", "CD8B"), rownames(expr))
cd8_score <- colMeans(t(apply(expr[cd8_genes, , drop = FALSE], 1, z)))

## ---------- 逐基因 ----------
genes <- rownames(expr)
res <- data.table(gene = genes, rho_cd8_raw = NA_real_, rho_purity = NA_real_,
                  rho_cd8_adj = NA_real_, p_adj_cd8 = NA_real_,
                  HR_per_SD = NA_real_, cox_p = NA_real_,
                  expr_rate = as.numeric(expr_rate))

rz_p <- rank(purity)
for (i in seq_along(genes)) {
  g <- genes[i]
  x <- as.numeric(expr[g, ])
  if (sd(x) == 0) next
  
  res$rho_cd8_raw[i] <- suppressWarnings(cor(x, cd8_score, method = "spearman"))
  res$rho_purity[i]  <- suppressWarnings(cor(x, purity, method = "spearman"))
  
  # 偏 Spearman: 对 rank 取残差后求相关
  rx <- rank(x)
  ex <- residuals(lm(rx ~ rz_p))
  ey <- residuals(lm(rank(cd8_score) ~ rz_p))
  res$rho_cd8_adj[i] <- cor(ex, ey)
  
  # 偏相关 p 值 (t 近似, df = n - 3)
  n <- length(x)
  tval <- res$rho_cd8_adj[i] * sqrt((n - 3) / (1 - res$rho_cd8_adj[i]^2))
  res$p_adj_cd8[i] <- 2 * pt(-abs(tval), df = n - 3)
  
  fit <- tryCatch(
    coxph(Surv(time_days, status) ~ z(x) + z(purity), data = clin),
    error = function(e) NULL
  )
  if (!is.null(fit)) {
    s <- summary(fit)
    res$HR_per_SD[i] <- s$coefficients[1, "exp(coef)"]
    res$cox_p[i] <- s$coefficients[1, "Pr(>|z|)"]
  }
  if (i %% 2000 == 0) cat("  processed", i, "/", length(genes), "\n")
}

res[, fdr_adj_cd8 := p.adjust(p_adj_cd8, "BH")]
res[, purity_driven := abs(rho_purity) > 0.6]

## ---------- 可测性 ----------
go_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys = c("GO:0005576", "GO:0005615", "GO:0005886", "GO:0009986"),
  keytype = "GOALL", columns = c("SYMBOL", "GOALL")
))
secreted <- unique(go_map$SYMBOL[go_map$GOALL %in% c("GO:0005576", "GO:0005615")])
membrane <- unique(go_map$SYMBOL[go_map$GOALL %in% c("GO:0005886", "GO:0009986")])
res[, secreted := gene %in% secreted]
res[, membrane := gene %in% membrane]
res[, testable := secreted | membrane]

## ---------- 筛选 ----------
res[, pass := !is.na(rho_cd8_adj) & !purity_driven & testable &
              rho_cd8_adj < -0.20 & fdr_adj_cd8 < 0.05 &
              HR_per_SD > 1 & cox_p < 0.05]
res[, tier := fcase(
  pass & rho_cd8_adj < -0.30 & HR_per_SD > 1.3, "A",
  pass, "B",
  !purity_driven & testable & rho_cd8_adj < -0.20, "C",
  default = "D"
)]
res[, score := (-rho_cd8_adj) * log2(HR_per_SD)]

out <- res[order(-score)]
fwrite(out, "04_tables/Step1_candidates_v2_all.csv")
top <- out[tier %in% c("A", "B")][1:min(30, .N)]
fwrite(top, "04_tables/Step1_top30_v2.csv")

cat("\n===== tier counts =====\n"); print(table(res$tier))
cat("\n===== 纯度驱动的基因数:", sum(res$purity_driven, na.rm = TRUE), "=====\n")
cat("\n===== top 30 (v2) =====\n")
print(top[, .(gene, rho_adj = round(rho_cd8_adj, 3), fdr = signif(fdr_adj_cd8, 2),
              HR = round(HR_per_SD, 2), cox_p = signif(cox_p, 2),
              rho_pur = round(rho_purity, 2),
              rate = round(expr_rate, 2), sec = secreted, mem = membrane,
              tier, score = round(score, 2))])
cat("\nDONE\n")
