## MPCA2 and HuGE
# input (.xlsx): mouse Uniprot, MGI_ID, mouse_symbol, human_symbol, n_human_orthologs, human_symbols_matched, sum HuGE: ANTHROPOMETRIC,CARDIOVASCULAR,GLYCEMIC,HEPATIC,LIPIDS,METABOLITE,RENAL,MPCA2 predictor,MPCA2strong predictor, MPCA2 leading clusters


library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(writexl)
setwd("C:/ChouchaniLab/Rtemp/huge_mpca_INDIVIDUALmetabolic")

cats <- c("ANTHROPOMETRIC","CARDIOVASCULAR","GLYCEMIC","HEPATIC","LIPIDS","METABOLITE","RENAL")
base <- setNames(c(51, 169, 100, 22, 53, 33, 95), cats)    # HuGE sum with no evidence
TOP  <- 0.01                                                # top 1% of genes

# Data
d <- read_excel("merged_mouse_human_MPCA2.xlsx") %>% filter(!is.na(METABOLITE))
for (c in cats) d[[c]] <- pmax(d[[c]] - base[c], 0)        # excess over baseline
grp <- ifelse(d$MPCA2 == 0, "not", ifelse(d$`MPCA2,strong` == 1, "strong", "notstrong"))
inM <- grp != "not"; isS <- grp == "strong"; isN <- grp == "not"

# Statistics table
fisher_top <- function(y, a, b) {           # y = in top 1%; group a vs group b
  ft <- fisher.test(matrix(c(sum(y & a), sum(!y & a), sum(y & b), sum(!y & b)), 2))
  c(OR = unname(ft$estimate), P = ft$p.value)
}
stats <- bind_rows(lapply(cats, function(c) {
  x <- d[[c]]; thr <- quantile(x, 1 - TOP); y <- x >= thr
  fA <- fisher_top(y, inM, isN); fB <- fisher_top(y, isS, isN)
  tibble(category = c, top1pct_threshold = unname(thr),
         n_not = sum(isN), n_MPCA2 = sum(inM), n_strong = sum(isS),
         top1_n_not = sum(y & isN), top1_n_MPCA2 = sum(y & inM), top1_n_strong = sum(y & isS),
         top1_pct_not = 100 * mean(y[isN]), top1_pct_MPCA2 = 100 * mean(y[inM]), top1_pct_strong = 100 * mean(y[isS]),
         top1_OR_MPCA2_vs_not = fA["OR"], top1_P_MPCA2_vs_not = fA["P"],
         top1_OR_strong_vs_not = fB["OR"], top1_P_strong_vs_not = fB["P"],
         median_excess_not = median(x[isN]), median_excess_MPCA2 = median(x[inM]),
         all_P_wilcoxon_MPCA2_vs_not = wilcox.test(x[inM], x[isN])$p.value)
})) %>%
  mutate(top1_q_MPCA2_vs_not = p.adjust(top1_P_MPCA2_vs_not, "BH"),
         top1_q_strong_vs_not = p.adjust(top1_P_strong_vs_not, "BH"),
         all_q_wilcoxon_MPCA2_vs_not = p.adjust(all_P_wilcoxon_MPCA2_vs_not, "BH"))
print(stats %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), width = Inf)
write_xlsx(list(stats = stats, README = data.frame(note = c(
  "Excess = summed HuGE score minus the no-evidence baseline (51,169,100,22,53,33,95).",
  "not = quantified proteins without metabolite association; MPCA2 = proteins with >=1 association; strong = peak coefficient > 0.257 or < -0.255.",
  "top1: genes at or above the 99th percentile of excess (all genes pooled); two-sided Fisher exact test.",
  "all_P_wilcoxon: two-sided Wilcoxon rank-sum test over all genes.",
  "q = Benjamini-Hochberg across the 7 categories."))),
  "SupplTable_MPCA2_HuGE_stats.xlsx")

# Plot
lev  <- c("Not in MPCA2", "MPCA2", "MPCA2 strong")
cols <- setNames(c("grey45", "#3B7DD8", "#D8452F"), lev)
xs   <- 10^seq(0, 5.5, by = 0.02)
surv <- bind_rows(lapply(cats, function(c) bind_rows(lapply(lev, function(g) {
  sel <- switch(g, "Not in MPCA2" = isN, "MPCA2" = inM, "MPCA2 strong" = isS)
  x <- d[[c]][sel]; N <- length(x); n <- sapply(xs, function(t) sum(x >= t))
  tibble(category = c, group = g, x = xs, frac = n / N,
         lo = qbeta(0.025, n, N - n + 1), hi = qbeta(0.975, n + 1, N - n))[n > 0, ]
})))) %>% mutate(category = factor(category, cats), group = factor(group, lev))

fmtP <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), as.character(signif(p, 2)))
lab <- stats %>% transmute(category = factor(category, cats), thr = top1pct_threshold,
  txt = paste0("Top 1%, MPCA2: P = ", fmtP(top1_P_MPCA2_vs_not),
               "\nTop 1%, strong: P = ", fmtP(top1_P_strong_vs_not),
               "\nAll genes, MPCA2: P = ", fmtP(all_P_wilcoxon_MPCA2_vs_not)))

PT_LAB <- 5.25; PT_P <- 5            # font sizes in points
p <- ggplot(surv, aes(x, 100 * frac, colour = group, fill = group)) +
  geom_vline(data = lab, aes(xintercept = thr), linetype = "22", linewidth = 0.25, colour = "grey30") +
  geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.15, colour = NA) +
  geom_step(linewidth = 0.35) +
  geom_label(data = lab, aes(x = 1.15, y = 0.0058, label = txt), inherit.aes = FALSE, fill = "white", label.size = 0, label.padding = unit(0.4, "mm"),
            hjust = 0, vjust = 0, size = PT_P / .pt, lineheight = 0.95) +
  facet_wrap(~ category, nrow = 2) +
  scale_x_log10(breaks = c(1, 10, 100, 1e3, 1e4, 1e5), labels = c("1", "10", "100", "1,000", "10,000", "100,000")) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100), labels = c("0.01%", "0.1%", "1%", "10%", "100%")) +
  coord_cartesian(ylim = c(0.005, 100), xlim = c(1, 2.5e5)) +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  labs(x = "Excess HuGE score (x)", y = expression("Genes with excess" >= x), colour = NULL, fill = NULL) +
  theme_bw(base_size = PT_LAB) +
  theme(text = element_text(size = PT_LAB), axis.text = element_text(size = PT_LAB, colour = "black"),
        strip.text = element_text(size = PT_LAB), legend.text = element_text(size = PT_LAB),
        strip.background = element_rect(fill = "grey92", linewidth = 0.25),
        panel.border = element_rect(linewidth = 0.25), panel.grid = element_line(linewidth = 0.15),
        panel.grid.minor = element_blank(), axis.ticks = element_line(linewidth = 0.25),
        legend.position = c(0.875, 0.25), legend.key.size = unit(2.5, "mm"),
        legend.background = element_blank())
ggsave("SupplFig_MPCA2_HuGE_reverse_cumulative.pdf", p, width = 180, height = 85, units = "mm", device = "pdf", useDingbats = FALSE)
