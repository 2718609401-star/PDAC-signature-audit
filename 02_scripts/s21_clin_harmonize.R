## W5 前置：构建统一临床表（stage / grade / age / sex / T-stage）
## 输出 04_tables/SR_clin_harmonized.csv
suppressMessages(library(qs))

OUT <- "04_tables/SR_clin_harmonized.csv"
say <- function(...) cat(sprintf(...), "\n", sep = "")

norm_stage <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("[^IVX0-9]", "", x)
  out <- rep(NA_character_, length(x))
  out[grepl("^IV", x)]  <- "IV"
  out[grepl("^III", x)] <- "III"
  out[grepl("^II", x)]  <- "II"
  out[grepl("^I", x) & !grepl("^II|^III|^IV", x)] <- "I"
  ## 数字写法 1/1B/2/2B/3/4
  out[is.na(out) & grepl("^4", x)] <- "IV"
  out[is.na(out) & grepl("^3", x)] <- "III"
  out[is.na(out) & grepl("^2", x)] <- "II"
  out[is.na(out) & grepl("^1", x)] <- "I"
  out
}

norm_grade <- function(x) {
  x <- toupper(trimws(as.character(x)))
  out <- rep(NA_character_, length(x))
  out[grepl("\\bG1\\b|G1$|WELL", x)] <- "G1"
  out[grepl("\\bG2\\b|G2$|MODERATE", x)] <- "G2"
  out[grepl("\\bG3\\b|G3$|POOR", x)] <- "G3"
  out[grepl("\\bG4\\b|G4$|UNDIFF", x)] <- "G4"
  out
}

norm_tstage <- function(x) {
  x <- toupper(trimws(as.character(x)))
  m <- regmatches(x, regexpr("T[1-4]", x))
  ifelse(lengths(regmatches(x, gregexpr("T[1-4]", x))) > 0, m, NA_character_)
}

rows <- list()

## ================= TCGA =================
c <- qread("01_data/processed/clin_all.qs")
cc <- c[c$cohort == "TCGA", ]
tc <- data.frame(
  cohort = "TCGA-PAAD",
  sample_id = cc$sample,
  os_months = as.numeric(cc$time_days) / 30.4375,
  os_event = as.numeric(cc$status),
  age = suppressWarnings(as.numeric(cc$age)),
  sex = ifelse(grepl("^M", cc$sex, ignore.case = TRUE), "Male",
               ifelse(grepl("^F", cc$sex, ignore.case = TRUE), "Female", NA)),
  stage = norm_stage(cc$stage),
  grade = norm_grade(ifelse(grepl("^[0-9]$", as.character(cc$grade)),
                            paste0("G", cc$grade), cc$grade)),
  tstage = NA_character_,
  stringsAsFactors = FALSE
)
rows[["TCGA"]] <- tc
say("TCGA: %d 例，age %d，stage %d，grade %d", nrow(tc),
    sum(!is.na(tc$age)), sum(!is.na(tc$stage)), sum(!is.na(tc$grade)))

## ================= E-MTAB-6134 =================
d <- read.delim("01_data/raw/cohorts/E-MTAB-6134.sdrf.txt",
                check.names = FALSE, stringsAsFactors = FALSE)
em <- data.frame(
  cohort = "E-MTAB-6134",
  sample_id = d[["Source Name"]],
  os_months = suppressWarnings(as.numeric(d[["Characteristics[os.delay]"]])) * 1,  # 单位=月
  os_event = suppressWarnings(as.numeric(d[["Characteristics[os.event]"]])),
  age = NA_real_,
  sex = ifelse(grepl("^m", d[["Characteristics[sex]"]], ignore.case = TRUE), "Male",
               ifelse(grepl("^f", d[["Characteristics[sex]"]], ignore.case = TRUE), "Female", NA)),
  stage = NA_character_,                                   # 仅有 T/N，无 AJCC 总分期
  grade = norm_grade(d[["Characteristics[tumor grading]"]]),
  tstage = norm_tstage(d[["Characteristics[TNM tumour grading]"]]),
  stringsAsFactors = FALSE
)
em <- em[!is.na(em$os_months) & !is.na(em$os_event), ]
rows[["EMTAB"]] <- em
say("E-MTAB-6134: %d 例，grade %d，Tstage %d（无 AJCC 分期、无年龄）",
    nrow(em), sum(!is.na(em$grade)), sum(!is.na(em$tstage)))

## ================= GSE183795 =================
lines <- readLines(gzfile("01_data/raw/cohorts/GSE183795_series_matrix.txt.gz"))
ch <- grep("^!Sample_characteristics_ch1", lines, value = TRUE)
chv <- lapply(ch, function(l) gsub('^"|"$', "", strsplit(l, "\t")[[1]][-1]))
lab <- sapply(chv, function(v) sub(":.*$", "", v[1]))
mat <- as.data.frame(t(do.call(rbind, chv)), stringsAsFactors = FALSE)
colnames(mat) <- lab
gsm <- gsub('^"|"$', "", strsplit(grep("^!Sample_geo_accession", lines, value = TRUE),
                                  "\t")[[1]][-1])
g18 <- data.frame(
  cohort = "GSE183795", sample_id = gsm,
  os_months = NA_real_, os_event = NA_real_,
  age = NA_real_, sex = NA_character_,
  stage = norm_stage(mat[["Stage"]]),
  grade = norm_grade(mat[["grading"]]),
  tstage = NA_character_, stringsAsFactors = FALSE
)
rows[["GSE183795"]] <- g18
say("GSE183795: %d 例，stage %d，grade %d（OS 由统一表补）",
    nrow(g18), sum(!is.na(g18$stage)), sum(!is.na(g18$grade)))

## ================= GSE62452 =================
p <- qread("01_data/processed/gse62452_pheno.qs")
g62 <- data.frame(
  cohort = "GSE62452", sample_id = p$gsm,
  os_months = as.numeric(p$os_months), os_event = as.numeric(p$os_status),
  age = NA_real_, sex = NA_character_,
  stage = norm_stage(p$Stage), grade = norm_grade(p$grading),
  tstage = NA_character_, stringsAsFactors = FALSE
)
rows[["GSE62452"]] <- g62
say("GSE62452: %d 例，stage %d，grade %d", nrow(g62),
    sum(!is.na(g62$stage)), sum(!is.na(g62$grade)))

## ================= GSE57495 =================
p2 <- qread("01_data/processed/gse57495_pheno.qs")
g57 <- data.frame(
  cohort = "GSE57495", sample_id = p2$gsm,
  os_months = as.numeric(p2$os_months), os_event = as.numeric(p2$os_status),
  age = NA_real_, sex = NA_character_,
  stage = norm_stage(p2$Stage), grade = NA_character_,
  tstage = NA_character_, stringsAsFactors = FALSE
)
rows[["GSE57495"]] <- g57
say("GSE57495: %d 例，stage %d", nrow(g57), sum(!is.na(g57$stage)))

clin <- do.call(rbind, rows)

## 缺 OS 的用统一表补
sv <- read.csv("01_data/processed/cohort_survival_unified.csv",
               stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
key <- paste(clin$cohort, clin$sample_id)
idx <- match(key, paste(sv$cohort, sv$sample_id))
need <- is.na(clin$os_months) & !is.na(idx)
clin$os_months[need] <- sv$os_time_months[idx[need]]
clin$os_event[need]  <- sv$os_event[idx[need]]
say("\n用统一表补 OS 的: %d 例", sum(need))

clin <- clin[!is.na(clin$os_months) & !is.na(clin$os_event) & clin$os_months > 0, ]
write.csv(clin, OUT, row.names = FALSE, na = "")

say("\n=== 写出 %s：%d 行 ===", OUT, nrow(clin))
say("%-14s %5s %5s %5s %5s %5s %5s %5s", "cohort", "n", "event", "age", "stage", "grade", "sex", "T")
for (co in unique(clin$cohort)) {
  d2 <- clin[clin$cohort == co, ]
  say("%-14s %5d %5d %5d %5d %5d %5d %5d", co, nrow(d2), sum(d2$os_event),
      sum(!is.na(d2$age)), sum(!is.na(d2$stage)), sum(!is.na(d2$grade)),
      sum(!is.na(d2$sex)), sum(!is.na(d2$tstage)))
}
