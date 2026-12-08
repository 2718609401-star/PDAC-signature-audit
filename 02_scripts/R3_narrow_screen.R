## R3：为"窄主张"筛候选基因
## 判据：预后显著 + 独立于 stage/grade/年龄/性别 + 不受肿瘤纯度（上皮/基质/免疫）驱动
## 输出：候选表，供人工查重

.libPaths(c("D:/R/win-library/4.2", "D:/rtmp_lib", .libPaths()))
suppressMessages({ library(qs); library(data.table); library(survival) })

say <- function(...) cat(..., "\n", sep = "")
dir.create("04_tables", showWarnings = FALSE)

## ---------- 1. 读数据 ----------
e  <- qread("01_data/processed/tcga_paad_expr.qs")
cl <- as.data.frame(qread("01_data/processed/clin_all.qs"))
cl <- cl[cl$cohort == "TCGA", ]
rownames(cl) <- cl$sample

smp <- intersect(colnames(e), rownames(cl))
say("表达矩阵: ", nrow(e), " 基因 x ", ncol(e), " 样本")
say("临床(TCGA): ", nrow(cl), " 例；交集: ", length(smp))
e  <- e[, smp, drop = FALSE]
cl <- cl[smp, , drop = FALSE]

## ---------- 2. 协变量整理 ----------
stage_num <- as.numeric(factor(gsub("^Stage\\s*", "", toupper(trimws(as.character(cl$stage)))),
                               levels = c("I", "IA", "IB", "II", "IIA", "IIB", "III", "IV")))
stage_num[is.na(stage_num)] <- NA
## 把 IA/IB 并到 I，IIA/IIB 并到 II
st <- toupper(trimws(as.character(cl$stage)))
st <- gsub("^STAGE\\s*", "", st)
st <- substr(st, 1, 3)
st[st %in% c("IA", "IB")] <- "I"
st[st %in% c("IIA", "IIB")] <- "II"
st <- substr(st, 1, 3)
stage3 <- factor(ifelse(st %in% c("I"), "I", ifelse(st %in% c("II"), "II", ifelse(st %in% c("II"), "II", st))))
stage3 <- factor(st, levels = c("I", "II", "III", "IV"))
grade_num <- suppressWarnings(as.numeric(gsub("[^0-9]", "", as.character(cl$grade))))
age_num <- suppressWarnings(as.numeric(cl$age))
sex_f <- factor(cl$sex)

say("\nstage 分布:"); print(table(stage3, useNA = "ifany"))
say("grade 分布:"); print(table(grade_num, useNA = "ifany"))
say("age NA: ", sum(is.na(age_num)), "  sex NA: ", sum(is.na(sex_f)))

## ---------- 3. 区室评分（纯度代理） ----------
zscore <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
score_of <- function(genes) {
  g <- intersect(genes, rownames(e))
  if (length(g) == 0) return(rep(NA_real_, ncol(e)))
  colMeans(apply(e[g, , drop = FALSE], 2, zscore), na.rm = TRUE)
}
epi    <- score_of(c("EPCAM", "KRT19", "KRT8", "KRT18", "CEACAM6", "MUC1", "TFF1"))
stroma <- score_of(c("COL1A1", "COL1A2", "COL3A1", "DCN", "ACTA2", "FAP", "PDGFRB", "LUM"))
immune <- score_of(c("PTPRC", "CD3D", "CD3E", "CD2", "CD8A", "CD68", "LYZ", "MS4A1"))
say("\n区室评分范围: epi ", paste(round(range(epi), 2), collapse = " ~ "),
    " | stroma ", paste(round(range(stroma), 2), collapse = " ~ "),
    " | immune ", paste(round(range(immune), 2), collapse = " ~ "))

## ---------- 4. 单因素 Cox（全基因） ----------
surv_df <- data.frame(time = cl$time_days, status = cl$status)
keep <- which(rowMeans(e > 0) >= 0.5)
say("\n表达检出率>=50% 的基因: ", length(keep))

uni <- rbindlist(lapply(keep, function(i) {
  x <- e[i, ]
  if (sd(x) == 0) return(NULL)
  fit <- tryCatch(coxph(Surv(time, status) ~ x, data = surv_df), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)
  data.table(gene = rownames(e)[i], hr_uni = s$coefficients[1, "exp(coef)"],
             p_uni = s$coefficients[1, "Pr(>|z|)"])
}))
say("单因素 Cox 完成: ", nrow(uni), " 个基因")
say("p_uni < 0.01: ", sum(uni$p_uni < 0.01))

## ---------- 5. 多因素 Cox（仅 p_uni<0.01） ----------
cand <- uni[p_uni < 0.01]
cand[, r_epi := NA_real_][, r_stroma := NA_real_][, r_immune := NA_real_]

multi <- rbindlist(lapply(seq_len(nrow(cand)), function(k) {
  g <- cand$gene[k]; x <- e[g, ]
  d <- data.frame(time = cl$time_days, status = cl$status, x = as.numeric(x),
                  stage = stage3, grade = grade_num, age = age_num, sex = sex_f,
                  epi = epi, stroma = stroma, immune = immune)
  d <- d[stats::complete.cases(d), ]
  if (nrow(d) < 80) return(NULL)
  fit <- tryCatch(coxph(Surv(time, status) ~ x + stage + grade + age + sex + epi + stroma,
                        data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)
  data.table(gene = g, n_adj = nrow(d),
             hr_adj = s$coefficients["x", "exp(coef)"],
             p_adj  = s$coefficients["x", "Pr(>|z|)"],
             r_epi = cor(as.numeric(x), epi, use = "complete.obs"),
             r_stroma = cor(as.numeric(x), stroma, use = "complete.obs"),
             r_immune = cor(as.numeric(x), immune, use = "complete.obs"))
}))
say("多因素 Cox 完成: ", nrow(multi), " 个基因")

res <- merge(cand[, .(gene, hr_uni, p_uni)], multi, by = "gene")
res[, same_dir := sign(log(hr_uni)) == sign(log(hr_adj))]
res[, max_abs_r := pmax(abs(r_epi), abs(r_stroma), abs(r_immune))]

## ---------- 6. 过滤 ----------
pass <- res[p_adj < 0.05 & same_dir == TRUE & max_abs_r < 0.40]
setorder(pass, p_adj)
say("\n=== 通过全部判据 ===")
say("p_adj<0.05 且方向一致: ", nrow(res[p_adj < 0.05 & same_dir == TRUE]))
say("再加 |r|<0.40（剔除纯度代理）: ", nrow(pass))

## ---------- 7. GO 注释（分泌/膜蛋白） ----------
has_go <- requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
          requireNamespace("AnnotationDbi", quietly = TRUE)
if (has_go && nrow(pass) > 0) {
  suppressMessages({ library(org.Hs.eg.db); library(AnnotationDbi) })
  cc <- tryCatch(AnnotationDbi::select(org.Hs.eg.db, keys = pass$gene,
                                      keytype = "SYMBOL", columns = c("GO", "ONTOLOGY")),
                 error = function(e) NULL)
  if (!is.null(cc)) {
    cc <- as.data.table(cc)
    cc <- cc[ONTOLOGY == "CC"]
    term_map <- tryCatch(AnnotationDbi::select(GO.db::GO.db, keys = unique(cc$GO),
                                               keytype = "GOID", columns = "TERM"),
                         error = function(e) NULL)
    if (!is.null(term_map)) {
      cc <- merge(cc, as.data.table(term_map), by.x = "GO", by.y = "GOID", all.x = TRUE)
      cc[, secreted := grepl("extracellular|plasma membrane|cell surface|secretory", TERM, ignore.case = TRUE)]
      tag <- cc[, .(secreted = any(secreted, na.rm = TRUE)), by = SYMBOL]
      pass <- merge(pass, tag, by.x = "gene", by.y = "SYMBOL", all.x = TRUE)
    }
  }
}
if (!"secreted" %in% colnames(pass)) pass[, secreted := NA]

fwrite(res,  "04_tables/R3_all_tested.csv")
fwrite(pass, "04_tables/R3_narrow_pass.csv")

say("\n=== 前 30（按校正后 p） ===")
print(utils::head(pass[, .(gene, hr_uni = round(hr_uni, 3), p_uni = signif(p_uni, 2),
                           hr_adj = round(hr_adj, 3), p_adj = signif(p_adj, 2),
                           max_abs_r = round(max_abs_r, 2), secreted)], 30))

say("\n=== 分泌/膜蛋白且 HR>1（风险型）前 20 ===")
print(utils::head(pass[secreted == TRUE & hr_adj > 1][order(p_adj)][1:min(20, .N),
      .(gene, hr_adj = round(hr_adj, 3), p_adj = signif(p_adj, 2), max_abs_r = round(max_abs_r, 2))], 20))

say("\nDONE")
