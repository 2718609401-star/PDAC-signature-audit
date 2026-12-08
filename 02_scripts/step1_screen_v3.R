# Step 1 v3: 免疫排斥候选分子筛选 (区室感知)
# 核心修正:
#   1) 控制上皮纯度后的偏 Spearman 作为主指标
#   2) 同时计算与基质/髓系评分的相关性, 判断基因来源区室
#   3) 排除"上皮区室"基因 (肿瘤细胞内在), 保留 TME 来源候选
#   4) 自适应放宽阈值, 保证输出 30 个
# 日期: 2026-12-01

.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages({
  library(qs); library(data.table); library(survival)
  library(org.Hs.eg.db); library(AnnotationDbi)
})
set.seed(20261201); dir.create("04_tables", showWarnings = FALSE)

expr <- qread("01_data/processed/tcga_paad_expr.qs")
clin <- as.data.frame(qread("01_data/processed/tcga_paad_clin.qs"))
common <- intersect(colnames(expr), clin$sample)
expr <- expr[, common, drop = FALSE]
clin <- clin[match(common, clin$sample), ]

if (any(duplicated(rownames(expr)))) {
  mu <- rowMeans(expr); expr <- expr[order(rownames(expr), -mu), ]
  expr <- expr[!duplicated(rownames(expr)), ]
}
expr_rate <- rowMeans(expr > 1)
expr <- expr[expr_rate >= 0.30, , drop = FALSE]
expr_rate <- expr_rate[expr_rate >= 0.30]
cat("genes:", nrow(expr), " samples:", ncol(expr), "\n")

z <- function(x) (x - mean(x)) / sd(x)
score_of <- function(gs) {
  gs <- intersect(gs, rownames(expr))
  if (length(gs) == 0) return(rep(0, ncol(expr)))
  colMeans(t(apply(expr[gs, , drop = FALSE], 1, z)))
}

epi      <- score_of(c("EPCAM","KRT19","KRT8","KRT18","CDH1","KRT7"))
cd8      <- score_of(c("CD8A","CD8B"))
stroma   <- score_of(c("COL1A1","COL3A1","COL1A2","ACTA2","FAP","PDGFRB","DCN","LUM"))
myeloid  <- score_of(c("CD68","CD14","LYZ","CSF1R","ITGAM","AIF1","TYROBP"))

cat("score check (sd):", paste(round(c(sd(epi),sd(cd8),sd(stroma),sd(myeloid)),2), collapse=","), "\n")

genes <- rownames(expr)
res <- data.table(gene = genes, rho_cd8_raw = NA_real_, rho_adj = NA_real_,
                  p_adj = NA_real_, rho_epi = NA_real_, rho_stroma = NA_real_,
                  rho_myeloid = NA_real_, HR = NA_real_, cox_p = NA_real_,
                  expr_rate = as.numeric(expr_rate))

re <- rank(epi); rc8 <- rank(cd8)
for (i in seq_along(genes)) {
  g <- genes[i]; x <- as.numeric(expr[g, ])
  if (sd(x) == 0) next
  rx <- rank(x)
  res$rho_cd8_raw[i] <- cor(x, cd8, method = "spearman")
  res$rho_epi[i]     <- cor(x, epi, method = "spearman")
  res$rho_stroma[i]  <- cor(x, stroma, method = "spearman")
  res$rho_myeloid[i] <- cor(x, myeloid, method = "spearman")
  
  ex <- residuals(lm(rx ~ re)); ey <- residuals(lm(rc8 ~ re))
  res$rho_adj[i] <- cor(ex, ey)
  n <- length(x)
  tv <- res$rho_adj[i] * sqrt((n - 3) / (1 - res$rho_adj[i]^2))
  res$p_adj[i] <- 2 * pt(-abs(tv), df = n - 3)
  
  fit <- tryCatch(coxph(Surv(time_days, status) ~ z(x) + z(epi), data = clin),
                  error = function(e) NULL)
  if (!is.null(fit)) {
    s <- summary(fit)
    res$HR[i] <- s$coefficients[1, "exp(coef)"]
    res$cox_p[i] <- s$coefficients[1, "Pr(>|z|)"]
  }
  if (i %% 3000 == 0) cat("  ", i, "/", length(genes), "\n")
}
res[, fdr_adj := p.adjust(p_adj, "BH")]

# 区室判定
res[, compartment := fcase(
  rho_epi > 0.40, "epithelial",
  rho_stroma > 0.40, "stromal",
  rho_myeloid > 0.40, "myeloid",
  default = "other"
)]

# 可测性
go_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db, keys = c("GO:0005576","GO:0005615","GO:0005886","GO:0009986"),
  keytype = "GOALL", columns = c("SYMBOL","GOALL")))
secreted <- unique(go_map$SYMBOL[go_map$GOALL %in% c("GO:0005576","GO:0005615")])
membrane <- unique(go_map$SYMBOL[go_map$GOALL %in% c("GO:0005886","GO:0009986")])
res[, secreted := gene %in% secreted][, membrane := gene %in% membrane]
res[, testable := secreted | membrane]

# 自适应阈值: 从严格到宽松, 取第一个能给出 >=30 个的档
grid <- data.table(
  rho_cut = c(-0.20, -0.18, -0.15, -0.12),
  p_cut   = c(0.01,  0.02,  0.05,  0.05),
  hr_cut  = c(1.00,  1.00,  1.00,  1.00),
  cox_cut = c(0.05,  0.10,  0.10,  0.20)
)
chosen <- NULL
for (k in seq_len(nrow(grid))) {
  g <- grid[k]
  cand <- res[testable == TRUE & compartment != "epithelial" &
              !is.na(rho_adj) & rho_adj < g$rho_cut & p_adj < g$p_cut &
              HR > g$hr_cut & cox_p < g$cox_cut]
  cat(sprintf("grid %d: rho<%.2f p<%.2f -> %d candidates\n", k, g$rho_cut, g$p_cut, nrow(cand)))
  if (nrow(cand) >= 30) { chosen <- g; break }
}
if (is.null(chosen)) chosen <- grid[nrow(grid)]

res[, pass := testable == TRUE & compartment != "epithelial" &
            !is.na(rho_adj) & rho_adj < chosen$rho_cut & p_adj < chosen$p_cut &
            HR > chosen$hr_cut & cox_p < chosen$cox_cut]
res[, score := (-rho_adj) * log2(HR)]

out <- res[order(-score)]
fwrite(out, "04_tables/Step1_candidates_v3_all.csv")
top <- out[pass == TRUE][1:min(30, .N)]
fwrite(top, "04_tables/Step1_top30_v3.csv")

cat("\nchosen grid: rho<", chosen$rho_cut, " p<", chosen$p_cut,
    " cox_p<", chosen$cox_cut, "\n")
cat("compartment table (all):\n"); print(table(res$compartment))
cat("\n===== TOP 30 =====\n")
print(top[, .(gene, rho_adj = round(rho_adj,3), fdr = signif(fdr_adj,2),
              HR = round(HR,2), cox_p = signif(cox_p,2),
              comp = compartment, rho_stroma = round(rho_stroma,2),
              rho_myeloid = round(rho_myeloid,2), sec = secreted, mem = membrane,
              score = round(score,2))])
cat("\nDONE\n")
