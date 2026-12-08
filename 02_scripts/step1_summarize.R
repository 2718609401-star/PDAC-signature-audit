# Step 1 v5: 结果整理与分层
# 输入: Step1_pool_ranked_all.csv
# 输出: Step1_top30_final.csv + Step1_summary.md
# 分层: excluded(排斥型) / inflamed(免疫浸润型) / neutral

.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages(library(data.table))

res <- fread("04_tables/Step1_pool_ranked_all.csv")

res[, phenotype := fcase(
  !is.na(rho_adj) & rho_adj < -0.15, "excluded",
  !is.na(rho_adj) & rho_adj >  0.30, "inflamed",
  default = "neutral"
)]

# 排斥型优先, 其次浸润型, 最后中性; 组内按 score / rho 排序
res[, ord := fcase(phenotype == "excluded", 1L,
                   phenotype == "inflamed", 2L, default = 3L)]
setorder(res, ord, -score)

top <- res[1:min(30, .N)]
fwrite(top, "04_tables/Step1_top30_final.csv")
fwrite(res, "04_tables/Step1_candidates_final_all.csv")

cat("===== phenotype counts =====\n"); print(table(res$phenotype))
cat("\n===== excluded (排斥型) =====\n")
print(res[phenotype == "excluded", .(gene, category, compartment,
      rho_adj = round(rho_adj,3), fdr = signif(fdr_adj,2),
      HR = round(HR,2), cox_p = signif(cox_p,2), score = round(score,2))])
cat("\n===== inflamed top 10 =====\n")
print(head(res[phenotype == "inflamed", .(gene, category, compartment,
      rho_adj = round(rho_adj,3), fdr = signif(fdr_adj,2),
      HR = round(HR,2), cox_p = signif(cox_p,2))], 10))
cat("\nDONE\n")
