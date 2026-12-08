# Step 1 v4: 已知 TME 分子池 + TCGA-PAAD 数据排序
# 设计理由:
#   v1-v3 证明纯数据驱动在 bulk 上会被纯度和 GO 注释噪声主导,
#   因此改为"先验候选池 -> 本地数据排序", 输出可解释的 30 个候选。
# 指标: 表达率 / 偏 Spearman(控制上皮) / Cox HR(校正上皮) / 区室方向
# 日期: 2026-12-01

.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages({library(qs); library(data.table); library(survival)})
set.seed(20261201); dir.create("04_tables", showWarnings = FALSE)

expr <- qread("01_data/processed/tcga_paad_expr.qs")
clin <- as.data.frame(qread("01_data/processed/tcga_paad_clin.qs"))
common <- intersect(colnames(expr), clin$sample)
expr <- expr[, common, drop = FALSE]; clin <- clin[match(common, clin$sample), ]
if (any(duplicated(rownames(expr)))) {
  mu <- rowMeans(expr); expr <- expr[order(rownames(expr), -mu), ]
  expr <- expr[!duplicated(rownames(expr)), ]
}

z <- function(x) (x - mean(x)) / sd(x)
score_of <- function(gs) {
  gs <- intersect(gs, rownames(expr))
  colMeans(t(apply(expr[gs, , drop = FALSE], 1, z)))
}
epi     <- score_of(c("EPCAM","KRT19","KRT8","KRT18","CDH1","KRT7"))
cd8     <- score_of(c("CD8A","CD8B"))
stroma  <- score_of(c("COL1A1","COL3A1","COL1A2","ACTA2","FAP","PDGFRB","DCN","LUM"))
myeloid <- score_of(c("CD68","CD14","LYZ","CSF1R","ITGAM","AIF1","TYROBP"))

## ---------- 候选池 ----------
pool <- list(
  checkpoint = c("CD274","PDCD1LG2","CTLA4","LAG3","HAVCR2","TIGIT","VSIR","SIGLEC15",
                 "CD276","VTCN1","LGALS9","FGL1","BTLA","TNFRSF14","CD47","SIRPA","IDO1","TDO2"),
  chemokine  = c("CCL2","CCL5","CCL17","CCL20","CCL22","CXCL8","CXCL9","CXCL10","CXCL12",
                 "CXCL13","CXCR4","CCR7","CCL19","CCL21"),
  cytokine   = c("IL10","TGFB1","IL6","IL1B","IL34","CSF1","CSF2","IL33","TSLP","TNF"),
  metabolism = c("ARG1","NOS2","ENTPD1","NT5E","HIF1A","LDHA","SLC2A1","SLC7A11","GLS","IDH1"),
  stroma     = c("COL1A1","COL3A1","FAP","POSTN","TNC","SPP1","MMP2","MMP9","LOX","ACTA2","PDGFRB","DCN"),
  vascular   = c("VEGFA","ANGPT2","PLVAP","ESAM","PECAM1","VWF","CDH5","ENG","ROBO4","CLEC14A"),
  complement = c("C3","C5","C5AR1","C1QA","C1QB","SERPING1"),
  myeloid    = c("CD68","CD14","LYZ","CSF1R","ITGAM","AIF1","TREM2","APOE","MRC1","MSR1","CD163","MARCO"),
  other      = c("LGALS1","LGALS3","S100A8","S100A9","SAA1","TREM1","PLAUR","THBS1","CTSD","VIM")
)
pool_dt <- rbindlist(lapply(names(pool), function(k)
  data.table(gene = pool[[k]], category = k)))
pool_dt <- unique(pool_dt, by = "gene")
pool_dt <- pool_dt[gene %in% rownames(expr)]
cat("pool genes found in expr:", nrow(pool_dt), "\n")

## ---------- 逐基因指标 ----------
re <- rank(epi); rc8 <- rank(cd8)
calc <- function(g) {
  x <- as.numeric(expr[g, ])
  if (sd(x) == 0) return(NULL)
  rx <- rank(x)
  ex <- residuals(lm(rx ~ re)); ey <- residuals(lm(rc8 ~ re))
  rho_adj <- cor(ex, ey)
  n <- length(x); tv <- rho_adj * sqrt((n - 3) / (1 - rho_adj^2))
  fit <- tryCatch(coxph(Surv(time_days, status) ~ z(x) + z(epi), data = clin),
                  error = function(e) NULL)
  hr <- NA_real_; cp <- NA_real_
  if (!is.null(fit)) { s <- summary(fit); hr <- s$coefficients[1,"exp(coef)"]; cp <- s$coefficients[1,"Pr(>|z|)"] }
  data.table(gene = g,
             expr_rate = mean(x > 1),
             mean_expr = mean(x),
             rho_cd8_raw = cor(x, cd8, method = "spearman"),
             rho_adj = rho_adj, p_adj = 2 * pt(-abs(tv), df = n - 3),
             rho_stroma = cor(x, stroma, method = "spearman"),
             rho_myeloid = cor(x, myeloid, method = "spearman"),
             HR = hr, cox_p = cp)
}
res <- rbindlist(lapply(pool_dt$gene, calc))
res <- merge(pool_dt, res, by = "gene")
res[, fdr_adj := p.adjust(p_adj, "BH")]

res[, compartment := fcase(
  rho_stroma > 0.40, "stromal",
  rho_myeloid > 0.40, "myeloid",
  default = "other"
)]

## ---------- 已知胰腺癌文献状态 (手工标注, 来自本次查重) ----------
exhausted <- c("LGALS9","FGL1","APLN","VSIR","FASLG","CD274","PDCD1LG2","CTLA4","LAG3","HAVCR2","TIGIT")
res[, lit_status := fifelse(gene %in% exhausted, "exhausted", "to_check")]

res[, score := (-rho_adj) * log2(pmax(HR, 1.0001))]
setorder(res, -score)
fwrite(res, "04_tables/Step1_pool_ranked_all.csv")

top <- res[lit_status == "to_check"][1:min(30, .N)]
fwrite(top, "04_tables/Step1_top30_v4.csv")

cat("\n===== full pool (sorted) =====\n")
print(res[, .(gene, category, compartment, rho_adj = round(rho_adj,3),
              fdr = signif(fdr_adj,2), HR = round(HR,2), cox_p = signif(cox_p,2),
              rate = round(expr_rate,2), lit_status, score = round(score,2))])
cat("\n===== top 30 (excluding exhausted) =====\n")
print(top[, .(gene, category, compartment, rho_adj = round(rho_adj,3),
              fdr = signif(fdr_adj,2), HR = round(HR,2), cox_p = signif(cox_p,2),
              score = round(score,2))])
cat("\nDONE\n")
