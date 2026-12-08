## s62_fig6_v2.R
## Fig6 v2：临床增量价值 —— 114 模型全量分布 + 两候选标注
##
## 数据：
##   SR_W5_sweep111.csv   423 个模型-队列对，dC_strong = 签名加在 stage+grade+age 之上
##   SR_W5_reverse114.csv 423 对，dC_clin = 临床变量加在签名之上
## 输出：03_figures/Fig6_clinical_increment.png / .pdf

suppressMessages(library(ggplot2))

a <- read.csv("04_tables/SR_W5_sweep111.csv", stringsAsFactors = FALSE, check.names = FALSE)
b <- read.csv("04_tables/SR_W5_reverse114.csv", stringsAsFactors = FALSE, check.names = FALSE)

CAND <- c("35002712", "33731794")

A <- data.frame(pmid = a$pmid, cohort = a$cohort, dC = a$dC_strong,
                dir = "Signature added to\nstage + grade + age",
                stringsAsFactors = FALSE)
B <- data.frame(pmid = b$pmid, cohort = b$cohort, dC = b$dC_clin,
                dir = "Clinical variables added\nto signature",
                stringsAsFactors = FALSE)
P <- rbind(A, B)
P <- P[is.finite(P$dC), ]
P$dir <- factor(P$dir, levels = c("Signature added to\nstage + grade + age",
                                  "Clinical variables added\nto signature"))
P$is_cand <- P$pmid %in% CAND

med <- aggregate(P$dC, list(dir = P$dir), median, na.rm = TRUE)
names(med)[2] <- "m"
med$y <- as.numeric(med$dir)
med$txt <- sprintf("%.3f", med$m)

p <- ggplot(P, aes(x = dC, y = dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
  geom_violin(aes(fill = dir), width = 0.62, scale = "width",
              colour = NA, alpha = 0.40) +
  geom_boxplot(width = 0.10, outlier.shape = NA, fill = "white",
               colour = "grey35", linewidth = 0.32) +
  geom_jitter(aes(colour = is_cand), width = 0, height = 0.075,
              size = 0.75, alpha = 0.45, stroke = 0) +
  geom_point(data = subset(P, is_cand), aes(x = dC, y = dir),
             inherit.aes = FALSE, shape = 21, size = 2.3,
             fill = "#B2182B", colour = "white", stroke = 0.45) +
  geom_segment(data = med, aes(x = m, xend = m, y = y - 0.28, yend = y + 0.28),
               inherit.aes = FALSE, colour = "#2166AC", linewidth = 0.55) +
  geom_text(data = med, aes(x = m, y = y + 0.36, label = txt),
            inherit.aes = FALSE, size = 2.5, colour = "#2166AC", vjust = 0) +
  scale_fill_manual(values = c("#D6604D", "#4393C3"), guide = "none") +
  scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "#B2182B"), guide = "none") +
  scale_x_continuous(limits = c(-0.05, 0.185), breaks = seq(-0.05, 0.15, 0.05)) +
  scale_y_discrete(expand = expansion(add = c(0.55, 0.75))) +
  labs(x = expression(Delta * "C-index"), y = NULL) +
  theme_classic(base_size = 9) +
  theme(axis.text.y = element_text(size = 7.6, lineheight = 0.95),
        axis.text.x = element_text(size = 7.4),
        axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.25))

png("03_figures/Fig6_clinical_increment_v2.png", width = 6.6, height = 3.1,
    units = "in", res = 400, type = "cairo")
print(p); dev.off()
ggsave("03_figures/Fig6_clinical_increment_v2.pdf", p, width = 6.6, height = 3.1,
       device = cairo_pdf)

cat("Fig6 v2 saved\n")
cat("签名加于临床之上：n =", nrow(A), " 中位", round(median(A$dC, na.rm = TRUE), 4), "\n")
cat("临床加于签名之上：n =", nrow(B), " 中位", round(median(B$dC, na.rm = TRUE), 4), "\n")
cat("候选标注：", paste(CAND, collapse = ", "), "\n")
