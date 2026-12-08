## 结构检查：确认表达矩阵与临床字段
.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages({ library(qs); library(data.table) })

e <- qread("01_data/processed/tcga_paad_expr.qs")
cl <- as.data.frame(qread("01_data/processed/tcga_paad_clin.qs"))

cat("=== expr ===\n")
cat("class:", class(e)[1], "\n")
cat("dim:", paste(dim(e), collapse = " x "), "\n")
cat("row head:", paste(head(rownames(e), 5), collapse = ", "), "\n")
cat("col head:", paste(head(colnames(e), 5), collapse = ", "), "\n")
cat("range:", paste(round(range(e, na.rm = TRUE), 2), collapse = " ~ "), "\n")
cat("frac zero:", round(mean(e == 0, na.rm = TRUE), 3), "\n")

cat("\n=== clin ===\n")
cat("dim:", paste(dim(cl), collapse = " x "), "\n")
cat("cols:", paste(colnames(cl), collapse = " | "), "\n")
print(utils::head(cl, 3))

for (v in colnames(cl)) {
  x <- cl[[v]]
  if (length(unique(x)) <= 8) {
    cat("\n--", v, "--\n"); print(table(x, useNA = "ifany"))
  } else {
    cat("\n--", v, "-- numeric, range:", paste(round(range(x, na.rm = TRUE), 1), collapse = " ~ "),
        " NA:", sum(is.na(x)), "\n")
  }
}
