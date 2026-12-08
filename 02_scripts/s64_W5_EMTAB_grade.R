## s64_W5_EMTAB_grade.R
## E-MTAB-6134 无 stage，但 grade 完整（288/288）。
## 用「grade-only」基线做敏感性：grade vs grade + signature。
## 目的：检验在只有分级信息、没有分期的队列里，签名增量是否仍然为正。
##
## 输出：04_tables/SR_W5_EMTAB_grade.csv

suppressMessages({library(survival); library(qs)})
say <- function(...) cat(..., "\n", sep = "")
proc <- "01_data/processed"

pairs <- read.csv("04_tables/SR_pairs_for_R_v42.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
clin  <- read.csv("04_tables/SR_clin_harmonized.csv", stringsAsFactors = FALSE)
lay   <- read.csv("04_tables/SR_main_layered_v2.csv", stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
m <- readRDS(file.path(proc, "emtab6134_symbol.rds"))
say("E-MTAB-6134: ", nrow(m), " x ", ncol(m))

Cof <- function(f, d) {
  fit <- try(coxph(f, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(NA_real_)
  as.numeric(concordance(fit)$concordance)
}

d0 <- clin[clin$cohort == "E-MTAB-6134", ]
d0$grd4 <- factor(toupper(trimws(d0$grade)), levels = c("G1", "G2", "G3", "G4"))
say("grade 分布: ", paste(names(table(d0$grd4)), table(d0$grd4), sep = "=", collapse = " "))

rows <- list()
for (pid in unique(lay$pmid)) {
  sub <- pairs[pairs$pmid == pid, ]
  if (nrow(sub) < 2) next
  g <- unique(sub$gene)
  if (length(g) < 3) next
  b <- sub$coef[match(g, sub$gene)]
  av <- g %in% rownames(m)
  if (mean(av) < 0.8) next
  gg <- g[av]; bb <- b[av]
  x <- m[gg, , drop = FALSE]
  v <- apply(x, 1, var, na.rm = TRUE); k <- is.finite(v) & v > 0
  if (sum(k) < 3) next
  z <- t(scale(t(x[k, , drop = FALSE])))
  sc <- as.numeric(colSums(z * bb[k])); names(sc) <- colnames(m)

  d <- d0
  d$score <- sc[match(d$sample_id, names(sc))]
  d <- d[!is.na(d$score) & !is.na(d$os_months) & d$os_months > 0, ]
  d <- d[!is.na(d$grd4), ]
  if (nrow(d) < 40 || sum(d$os_event) < 20) next
  if (length(unique(d$grd4)) < 2) next
  d$score_z <- as.numeric(scale(d$score))
  d$t <- d$os_months; d$e <- d$os_event

  c0 <- Cof(Surv(t, e) ~ grd4, d)
  c1 <- Cof(Surv(t, e) ~ grd4 + score_z, d)
  if (is.na(c0) || is.na(c1)) next
  rows[[length(rows) + 1]] <- data.frame(
    pmid = pid, L = lay$L_final[lay$pmid == pid][1], cohort = "E-MTAB-6134",
    n = nrow(d), events = sum(d$e),
    C_grade = round(c0, 4), C_grade_score = round(c1, 4), dC = round(c1 - c0, 4),
    stringsAsFactors = FALSE)
}

r <- do.call(rbind, rows)
write.csv(r, "04_tables/SR_W5_EMTAB_grade.csv", row.names = FALSE, fileEncoding = "UTF-8")
say("\n模型数: ", nrow(r), " | n=", unique(r$n), " | events=", unique(r$events))
say("grade-only 基线 C 中位: ", round(median(r$C_grade), 4))
say("加签名后 C 中位: ", round(median(r$C_grade_score), 4))
say("dC 中位: ", round(median(r$dC), 4), " | 为正: ", sum(r$dC > 0), "/", nrow(r),
    " (", round(100 * mean(r$dC > 0)), "%)")
ag <- aggregate(r$dC, list(L = r$L), median, na.rm = TRUE)
print(ag)
