## Fig6：临床增量价值（双向）
suppressMessages(library(ggplot2))

d <- read.csv("04_tables/SR_W5_strongbase.csv", stringsAsFactors = FALSE,
              check.names = FALSE)
d$cand <- ifelse(d$pmid == "35002712", "35002712 (7-gene, inflammatory)",
                 "33731794 (14-gene, gemcitabine resistance)")
d$cand <- factor(d$cand, levels = c("35002712 (7-gene, inflammatory)",
                                    "33731794 (14-gene, gemcitabine resistance)"))
d$cohort <- factor(d$cohort, levels = rev(c("TCGA-PAAD", "GSE183795", "GSE62452", "GSE57495")))
d$cohort2 <- factor(ifelse(d$cohort == "TCGA-PAAD", "TCGA-PAAD", as.character(d$cohort)),
                    levels = rev(c("TCGA-PAAD", "GSE183795", "GSE62452", "GSE57495")))

A <- d[, c("cand", "cohort2", "dC_over_base", "lo", "hi")]
names(A) <- c("cand", "cohort", "est", "lo", "hi")
A$dir <- "Signature added\nto clinical model"
B <- d[, c("cand", "cohort2", "dC_clinical_over_score", "lo2", "hi2")]
names(B) <- c("cand", "cohort", "est", "lo", "hi")
B$dir <- "Clinical variables\nadded to signature"
P <- rbind(A, B)
P$dir <- factor(P$dir, levels = c("Signature added\nto clinical model",
                                  "Clinical variables\nadded to signature"))

p <- ggplot(P, aes(x = est, y = cohort, colour = cand)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.16, linewidth = 0.5) +
  geom_point(size = 2.0) +
  facet_grid(dir ~ cand, switch = "y") +
  scale_colour_manual(values = c("#B2182B", "#2166AC"), guide = "none") +
  scale_x_continuous(limits = c(-0.045, 0.225), breaks = seq(0, 0.20, 0.05)) +
  labs(x = expression(Delta * "C-index (95% bootstrap CI)"), y = NULL) +
  theme_classic(base_size = 9) +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 6.8, face = "bold", lineheight = 0.95),
        strip.text.y.left = element_text(size = 7.0, face = "bold", angle = 0, hjust = 0),
        panel.spacing.x = unit(0.7, "lines"),
        panel.spacing.y = unit(0.6, "lines"),
        axis.text.x = element_text(size = 7))

png("03_figures/Fig6_clinical_increment.png", width = 7.2, height = 3.4,
    units = "in", res = 400, type = "cairo")
print(p); dev.off()
ggsave("03_figures/Fig6_clinical_increment.pdf", p, width = 7.2, height = 3.4,
       device = cairo_pdf)
cat("saved Fig6\n")
cat("A 中位 dC:", round(median(d$dC_over_base), 3),
    "| B 中位 dC:", round(median(d$dC_clinical_over_score), 3), "\n")
