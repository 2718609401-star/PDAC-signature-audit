# ============================================================
# 00_setup.R  ·  Day 1 环境与路径
# 注意：项目根目录必须走英文 junction（D:/PDAC_bootcamp_2026Q4），
#       R 4.2.2 在 Windows 下读不了中文路径。
# 运行：Rscript 00_setup.R
# ============================================================

## 1. 库路径（本项目所有脚本第一句都要有）
.libPaths(c("D:/R/win-library/4.2", .libPaths()))

## 2. 全局选项
options(
  stringsAsFactors = FALSE,
  scipen = 999,
  timeout = 600,
  mc.cores = 6L
)
set.seed(20261116)

## 3. 路径（全部 ASCII）
ROOT   <- "D:/PDAC_bootcamp_2026Q4"
DATA   <- file.path(ROOT, "01_data")
RAW    <- file.path(DATA, "raw")
PROC   <- file.path(DATA, "processed")
SCRIPT <- file.path(ROOT, "02_scripts")
FIG    <- file.path(ROOT, "03_figures")
TAB    <- file.path(ROOT, "04_tables")
DOC    <- file.path(ROOT, "05_docs")
LOG    <- file.path(ROOT, "logs")

for (d in c(DATA, RAW, PROC, FIG, TAB, DOC, LOG)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

## 4. 固定输入（原始数据不动，只读）
TCGA_EXPR <- file.path(RAW, "tcga", "TCGA.PAAD.sampleMap_HiSeqV2.gz")
TCGA_SURV <- file.path(RAW, "tcga", "PAAD_survival.txt")
GEO_DIR   <- file.path(RAW, "geo")

## 5. 小工具
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
stopifnot(file.exists(TCGA_EXPR), file.exists(TCGA_SURV))

## 6. 环境快照
si <- capture.output(sessionInfo())
writeLines(si, file.path(LOG, "sessionInfo_Day1.txt"))
say("R: ", R.version.string)
say("库: ", paste(.libPaths(), collapse = " | "))
say("CPU 核: ", parallel::detectCores())
say("工作目录: ", ROOT)

## 7. 关键包点名（缺哪个，当天装）
need <- c("data.table", "qs", "survival", "survminer", "glmnet", "timeROC",
          "rms", "sva", "pROC", "forestploter", "GEOquery")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  say("缺失包: ", paste(missing, collapse = ", "))
} else {
  say("S1 所需包全部就位")
}
