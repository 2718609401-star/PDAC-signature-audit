## 检查其他临床文件是否含 stage / grade
.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages({ library(qs); library(data.table) })

for (f in c("01_data/processed/clin_all.qs",
            "01_data/processed/merged_meta.qs",
            "01_data/processed/gse62452_pheno.qs",
            "01_data/processed/gse57495_pheno.qs")) {
  if (!file.exists(f)) { cat("\nMISSING:", f, "\n"); next }
  d <- as.data.frame(qread(f))
  cat("\n=====", f, "=====\n")
  cat("dim:", paste(dim(d), collapse = " x "), "\n")
  cat("cols:", paste(colnames(d), collapse = " | "), "\n")
  print(utils::head(d, 2))
}

## 找找有没有别的临床表
cat("\n=== 所有含 clin/pheno/meta 的文件 ===\n")
ff <- list.files("01_data", pattern = "clin|pheno|meta|surv", recursive = TRUE, full.names = TRUE)
print(ff)
