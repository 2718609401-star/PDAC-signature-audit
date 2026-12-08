## R4：候选基因细查（表达强度、检出率、区室相关）
.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages({ library(qs); library(data.table); library(survival) })

e  <- qread("01_data/processed/tcga_paad_expr.qs")
cl <- as.data.frame(qread("01_data/processed/clin_all.qs"))
cl <- cl[cl$cohort == "TCGA", ]; rownames(cl) <- cl$sample
smp <- intersect(colnames(e), rownames(cl)); e <- e[, smp]; cl <- cl[smp, ]

res <- fread("04_tables/R3_narrow_pass.csv")

z <- function(x) (x - mean(x)) / sd(x)
sc <- function(g) { g <- intersect(g, rownames(e)); colMeans(apply(e[g, , drop = FALSE], 2, z)) }
epi    <- sc(c("EPCAM","KRT19","KRT8","KRT18","CEACAM6","MUC1","TFF1"))
stroma <- sc(c("COL1A1","COL1A2","COL3A1","DCN","ACTA2","FAP","PDGFRB","LUM"))
immune <- sc(c("PTPRC","CD3D","CD3E","CD2","CD8A","CD68","LYZ","MS4A1"))

cat("=== 分泌/膜蛋白、HR>1.3、|r|<0.20，按 p_adj 排序前 40 ===\n")
top <- res[secreted == TRUE & hr_adj > 1.3 & max_abs_r < 0.20][order(p_adj)][1:40]
top[, mean_expr := sapply(gene, function(g) mean(e[g, ]))]
top[, pct_detected := sapply(gene, function(g) mean(e[g, ] > 0))]
top[, pct_gt1 := sapply(gene, function(g) mean(e[g, ] > 1))]
print(top[, .(gene, hr_adj = round(hr_adj,2), p_adj = signif(p_adj,2),
              mean_expr = round(mean_expr,2), pct_det = round(pct_detected,2),
              pct_gt1 = round(pct_gt1,2), max_abs_r = round(max_abs_r,2))])

cat("\n=== 指定基因细查 ===\n")
for (g in c("SPINK7","A2ML1","LY6D","TFF1","REG1A","CTRC","CPA1","PRSS1","SPINK1","AMY2A")) {
  if (!g %in% rownames(e)) { cat(g, ": not in matrix\n"); next }
  x <- e[g, ]
  cat(sprintf("%-8s mean=%5.2f  det=%4.0f%%  >1=%4.0f%%  r_epi=%+.2f r_strom=%+.2f r_imm=%+.2f\n",
              g, mean(x), 100*mean(x>0), 100*mean(x>1),
              cor(x, epi), cor(x, stroma), cor(x, immune)))
}

cat("\n=== 胰腺外分泌酶（正常腺泡标志）对比 ===\n")
for (g in c("PRSS2","CTRB2","CELA3A","PNLIP","CPA2")) {
  if (!g %in% rownames(e)) next
  x <- e[g, ]
  cat(sprintf("%-8s mean=%5.2f  det=%4.0f%%  r_epi=%+.2f\n", g, mean(x), 100*mean(x>0), cor(x, epi)))
}
