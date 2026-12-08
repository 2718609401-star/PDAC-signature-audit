.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
pkgs <- c("org.Hs.eg.db", "GO.db", "AnnotationDbi", "survival", "GSVA", "limma", "msigdbr", "data.table")
for (p in pkgs) {
  ok <- requireNamespace(p, quietly = TRUE)
  cat(sprintf("%-18s %s\n", p, if (ok) as.character(packageVersion(p)) else "MISSING"))
}
