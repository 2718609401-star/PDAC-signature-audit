## W3 主图：Fig2 C-index 分布 + Fig3 配对差
## 输入：SR_decontam_ascii_125.csv（125 篇，含角色与去污染后的独立中位）
##        SR_master_ascii.csv（各队列 C-index）
## 输出：03_figures/Fig2_cindex_by_cohort.pdf/.png, Fig3_pairing.pdf/.png
suppressMessages({library(ggplot2); library(dplyr); library(patchwork); library(scales)})

fin <- read.csv("04_tables/SR_decontam_ascii_125.csv", stringsAsFactors = FALSE, check.names = FALSE)
mas <- read.csv("04_tables/SR_master_ascii.csv", stringsAsFactors = FALSE, check.names = FALSE)
m <- mas[match(fin$pmid, mas$pmid), ]

CO <- c("TCGA-PAAD", "E-MTAB-6134", "GSE183795", "GSE62452", "GSE57495", "GSE85916")
LAB <- c("TCGA-PAAD", "E-MTAB-6134", "GSE183795", "GSE62452", "GSE57495", "GSE85916")

# ---- 长格式：每个签名 × 其可评估队列 ----
rows <- list()
for (i in seq_len(nrow(fin))) {
  indep <- strsplit(fin$indep_cohorts[i], ";")[[1]]
  for (co in c("TCGA-PAAD", indep)) {
    v <- m[[paste0("C_", co)]][i]
    if (!is.na(v) && v != "") {
      rows[[length(rows) + 1]] <- data.frame(
        pmid = fin$pmid[i], cohort = co, C = as.numeric(v),
        role = fin$role[i], stringsAsFactors = FALSE)
    }
  }
}
d <- do.call(rbind, rows)
d$cohort <- factor(d$cohort, levels = CO)
d$grp <- ifelse(d$cohort == "TCGA-PAAD", "TCGA-PAAD (development cohort)", "Independent cohorts")
d$grp <- factor(d$grp, levels = c("TCGA-PAAD (development cohort)", "Independent cohorts"))

pal <- c("TCGA-PAAD (development cohort)" = "#B2182B", "Independent cohorts" = "#2166AC")

# ---- Fig 2 ----
p2 <- ggplot(d, aes(x = cohort, y = C, fill = grp)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
  geom_hline(yintercept = 0.55, linetype = "dotted", colour = "grey45", linewidth = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85, linewidth = 0.35) +
  geom_jitter(width = 0.12, size = 0.5, alpha = 0.35, colour = "grey20") +
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(limits = c(0.35, 0.85), breaks = seq(0.4, 0.8, 0.1)) +
  labs(x = NULL, y = "Harrell C-index (recalculated)",
       title = "Cross-cohort discrimination of PDAC prognostic signatures") +
  theme_classic(base_size = 9) +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.background = element_blank(), legend.key.size = unit(0.35, "cm"),
        axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(size = 10, face = "bold"))

# ---- Fig 3 ----
fin$C_TCGA <- as.numeric(m[["C_TCGA-PAAD"]])
fin$C_ind <- as.numeric(fin$C_indep_median_clean)
dd <- fin[!is.na(fin$C_TCGA) & !is.na(fin$C_ind), ]
dd$role2 <- factor(ifelse(dd$role == "development", "Development in TCGA",
                          ifelse(dd$role == "validation", "TCGA validation only", "TCGA not used")),
                   levels = c("Development in TCGA", "TCGA validation only", "TCGA not used"))
pa <- c("Development in TCGA" = "#B2182B", "TCGA validation only" = "#2166AC", "TCGA not used" = "#4D9221")
labs_short <- c("Development in TCGA" = "Development\n(n=110)",
                "TCGA validation only" = "Validation only\n(n=6)",
                "TCGA not used" = "Not used\n(n=3)")

A <- ggplot(dd, aes(x = C_ind, y = C_TCGA, colour = role2)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_point(size = 1.5, alpha = 0.75) +
  scale_colour_manual(values = pa, name = NULL) +
  scale_x_continuous(limits = c(0.44, 0.73), breaks = seq(0.45, 0.70, 0.05)) +
  scale_y_continuous(limits = c(0.44, 0.73), breaks = seq(0.45, 0.70, 0.05)) +
  labs(x = "Median C-index in independent cohorts", y = "C-index in TCGA-PAAD",
       title = "A  Per-signature agreement") +
  theme_classic(base_size = 9) +
  theme(legend.position = c(0.98, 0.03), legend.justification = c(1, 0),
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.key.size = unit(0.32, "cm"), legend.text = element_text(size = 7),
        plot.title = element_text(size = 9.5, face = "bold"))

B <- ggplot(dd, aes(x = role2, y = C_TCGA - C_ind, fill = role2)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_boxplot(width = 0.45, outlier.shape = NA, alpha = 0.8, linewidth = 0.35) +
  geom_jitter(width = 0.08, size = 0.9, alpha = 0.5, colour = "grey15") +
  scale_fill_manual(values = pa, guide = "none") +
  scale_x_discrete(labels = labs_short) +
  scale_y_continuous(limits = c(-0.15, 0.22), breaks = seq(-0.1, 0.2, 0.1)) +
  labs(x = NULL, y = "TCGA minus independent cohorts", title = "B  Paired difference") +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(size = 7.5, lineheight = 0.9),
        plot.title = element_text(size = 9.5, face = "bold"))

p3 <- A + B + plot_layout(widths = c(1.15, 1))

dir.create("03_figures", showWarnings = FALSE)
ggsave("03_figures/Fig2_cindex_by_cohort.pdf", p2, width = 6.6, height = 3.6, device = cairo_pdf)
png("03_figures/Fig2_cindex_by_cohort.png", width = 6.6, height = 3.6, units = "in", res = 400, type = "cairo")
print(p2); dev.off()
ggsave("03_figures/Fig3_pairing.pdf", p3, width = 7.0, height = 3.4, device = cairo_pdf)
png("03_figures/Fig3_pairing.png", width = 7.0, height = 3.4, units = "in", res = 400, type = "cairo")
print(p3); dev.off()

cat("Fig2 组合数:", nrow(d), "| 签名:", length(unique(d$pmid)), "\n")
cat("Fig3 配对:", nrow(dd), "| 各组: ", paste(names(table(dd$role2)), table(dd$role2), sep = "=", collapse = " "), "\n")
cat("中位差（全部）:", round(median(dd$C_TCGA - dd$C_ind), 3), "\n")
cat("输出 03_figures/Fig2_* Fig3_*\n")

# ---- Fig 4: random-signature null ----
nl <- read.csv("04_tables/SR_random_null_sig_B2000.csv", stringsAsFactors = FALSE, check.names = FALSE)
nl$delta <- nl$C_true - nl$null_med
nl$sig <- ifelse(nl$p_bh < 0.05, "q < 0.05 (BH)", "not significant")

A4 <- ggplot(nl, aes(x = null_med, y = C_true, colour = sig)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_point(size = 1.5, alpha = 0.75) +
  scale_colour_manual(values = c("q < 0.05 (BH)" = "#B2182B", "not significant" = "grey65"), name = NULL) +
  scale_x_continuous(limits = c(0.521, 0.537), breaks = c(0.522, 0.528, 0.534)) +
  scale_y_continuous(limits = c(0.475, 0.655), breaks = seq(0.50, 0.65, 0.05)) +
  labs(x = "Median C-index of expression-matched random signatures",
       y = "Observed C-index", title = "A  Observed vs random") +
  theme_classic(base_size = 9) +
  theme(legend.position = c(0.98, 0.03), legend.justification = c(1, 0),
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.key.size = unit(0.32, "cm"), legend.text = element_text(size = 7),
        plot.title = element_text(size = 9.5, face = "bold"))

B4 <- ggplot(nl, aes(x = delta)) +
  geom_histogram(bins = 30, fill = "grey55", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = median(nl$delta), colour = "#B2182B", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  annotate("text", x = median(nl$delta) + 0.004, y = Inf, vjust = 1.6, hjust = 0,
           label = paste0("median = +", sprintf("%.3f", median(nl$delta))),
           size = 2.9, colour = "#B2182B") +
  scale_x_continuous(limits = c(-0.058, 0.125), breaks = seq(-0.05, 0.10, 0.05)) +
  labs(x = "Observed minus random C-index", y = "Number of signatures",
       title = "B  Gain over random") +
  theme_classic(base_size = 9) +
  theme(plot.title = element_text(size = 9.5, face = "bold"))

p4 <- A4 + B4 + plot_layout(widths = c(1.1, 1))
png("03_figures/Fig4_random_null.png", width = 7.0, height = 3.3, units = "in", res = 400, type = "cairo")
print(p4); dev.off()
ggsave("03_figures/Fig4_random_null.pdf", p4, width = 7.0, height = 3.3, device = cairo_pdf)
cat("Fig4 签名:", nrow(nl), "| 中位增量:", round(median(nl$delta),4),
    "| p<0.05:", sum(nl$p_emp<0.05), "\n")
