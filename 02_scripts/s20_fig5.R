suppressMessages({library(ggplot2)})
d <- read.csv("04_tables/SR_W4_candidates.csv", stringsAsFactors = FALSE, check.names = FALSE)
d$label <- ifelse(d$pmid == "35002712", "35002712 (7-gene, inflammatory)",
                  "33731794 (14-gene, gemcitabine resistance)")
d$cohort <- factor(d$cohort, levels = rev(c("TCGA-PAAD","GSE183795","GSE62452","GSE57495","GSE85916")))
d$label <- factor(d$label, levels = c("35002712 (7-gene, inflammatory)",
                                      "33731794 (14-gene, gemcitabine resistance)"))

p <- ggplot(d, aes(x = C, y = cohort, colour = label)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
  geom_vline(xintercept = 0.55, linetype = "dotted", colour = "grey45", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.5) +
  geom_point(size = 2.2) +
  facet_wrap(~ label, ncol = 2) +
  scale_colour_manual(values = c("#B2182B", "#2166AC"), guide = "none") +
  scale_x_continuous(limits = c(0.45, 0.78), breaks = seq(0.5, 0.75, 0.05)) +
  labs(x = "Harrell C-index (95% bootstrap CI, 1000 resamples)", y = NULL) +
  theme_classic(base_size = 9) +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 7.8, face = "bold"),
        panel.spacing = unit(0.8, "lines"))

png("03_figures/Fig5_candidates.png", width = 7.0, height = 2.9, units = "in", res = 400, type = "cairo")
print(p); dev.off()
ggsave("03_figures/Fig5_candidates.pdf", p, width = 7.0, height = 2.9, device = cairo_pdf)
cat("saved Fig5\n")
