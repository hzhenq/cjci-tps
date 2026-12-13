#!/usr/bin/env Rscript
# Generate Main Figures 2, 3, 4, and 5 (embedded Arial PDF, SVG, and 300 dpi PNG)
# directly from data/precomputed/ into outputs/figures/.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
  library(scales)
  library(data.table)
})

script_dir <- tryCatch(
  dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
  error = function(e) file.path(getwd(), "reproducibility", "03_figures")
)
source(file.path(script_dir, "helpers.R"))
REPO_ROOT <- find_repo_root()
P1_OUT <- file.path(REPO_ROOT, "data", "precomputed")
P2_OUT <- file.path(REPO_ROOT, "data", "precomputed")
FIG_DIR <- file.path(REPO_ROOT, "outputs", "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Unified BIB/Nature house theme override (bold titles + crisp dark slate text)
bib_theme <- function(base_size = 10) {
  cjci_theme(base_size = base_size) +
    theme(text = element_text(family = "Arial")) +
    theme(
      plot.title = element_text(size = base_size * 1.04, face = "bold", colour = "#1A202C", hjust = 0),
      axis.title = element_text(size = base_size * 0.96, face = "bold", colour = "#1A202C"),
      axis.text = element_text(size = base_size * 0.85, colour = "#1A202C"),
      panel.border = element_rect(colour = "#334155", fill = NA, linewidth = 0.6),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
      legend.text = element_text(size = base_size * 0.82, colour = "#1A202C"),
      legend.title = element_text(size = base_size * 0.85, face = "bold", colour = "#1A202C")
    )
}

tag_theme <- theme(plot.tag = element_text(family = "Arial", face = "bold", size = 14, colour = "#1A202C"))
# Unified Arial typography across all geoms, themes, annotations, and devices
update_geom_defaults("text", list(family = "Arial"))
update_geom_defaults("label", list(family = "Arial"))
update_geom_defaults("text_repel", list(family = "Arial"))
update_geom_defaults("label_repel", list(family = "Arial"))

save_arial <- function(p, name, dir = FIG_DIR, width = 7, height = 5, dpi = 300) {
  dir.create(dir, showWarnings = FALSE)
  ggsave(file.path(dir, paste0(name, ".pdf")), p,
         width = width, height = height, device = cairo_pdf, family = "Arial")
  ggsave(file.path(dir, paste0(name, ".svg")), p,
         width = width, height = height, device = svglite::svglite,
         system_fonts = list(sans = "Arial"))
  ggsave(file.path(dir, paste0(name, ".png")), p,
         width = width, height = height, dpi = dpi)
  cat(sprintf("  [Arial] Exported %s: PDF+SVG+PNG (%.1fx%.1f in)\n", name, width, height))
}


clean_pheno <- function(p) {
  fcase(
    p == "all_glioma", "All glioma",
    p == "non_GBM",    "Non-GBM",
    default = as.character(p)
  )
}

clean_cell_short <- function(ct) {
  fcase(
    ct == "Astrocytes",         "Astro",
    ct == "Oligodendrocytes",   "Oligo",
    ct == "Excitatory.neurons", "ExcN",
    ct == "Inhibitory.neurons", "InhN",
    ct == "Microglia",          "Micro",
    ct == "OPCs...COPs",        "OPCs",
    ct == "Endothelial.cells",  "Endo",
    ct == "Pericytes",          "Peri",
    default = as.character(ct)
  )
}

clean_cell_full <- function(ct) {
  fcase(
    ct == "Astrocytes",         "Astrocytes",
    ct == "Oligodendrocytes",   "Oligodendrocytes",
    ct == "Excitatory.neurons", "Excitatory",
    ct == "Inhibitory.neurons", "Inhibitory",
    ct == "Microglia",          "Microglia",
    ct == "OPCs...COPs",        "OPCs/COPs",
    ct == "Endothelial.cells",  "Endothelial",
    ct == "Pericytes",          "Pericytes",
    default = as.character(ct)
  )
}

# Locked global 6-method palette (100% synced with Fig S1 & Fig S6!)
method_labels <- c(
  "cJCI_Conservative"      = "cJCI (Cons)",
  "cJCI_Extended"       = "cJCI (Ext)",
  "INTACT"              = "INTACT (2023)",
  "coloc_PPH4_075"      = "coloc.abf (>0.75)",
  "Sequential_MR_coloc" = "Sequential MR+coloc",
  "Naive_Indep_cJCI"    = "Naive-Indep (Ablation)"
)
method_cols <- c(
  "cJCI (Cons)"            = "#E64B35",
  "cJCI (Ext)"             = "#F28E2B",
  "INTACT (2023)"          = "#3C5488",
  "coloc.abf (>0.75)"      = "#8491B4",
  "Sequential MR+coloc"    = "#4DBBD5",
  "Naive-Indep (Ablation)" = "#9E6B99"
)

# Locked 4-dimension TPS palette (100% synced with GA & Fig 1!)
tps_dim_cols <- c(
  "Causal"        = "#E64B35",
  "Expression"    = "#3C5488",
  "Communication" = "#4DBBD5",
  "Druggability"  = "#E69F00"
)

# ==============================================================================
# FIGURE 2: Real 1000G EUR SNP-Level LD Simulation Benchmark
# ==============================================================================
cat("[Fig 2] Building Figure_2_benchmark...\n")

bm_rep <- fread(file.path(P2_OUT, "benchmark_snp_level_by_rep.csv"))
bm_cal <- fread(file.path(P2_OUT, "benchmark_calibration_curve.csv"))
bm_rep[, method_lbl := factor(method_labels[method], levels = unname(method_labels))]

# Panel a: Dot-and-whisker point-range plot (eliminates truncated bar-chart bias!)
glob_long <- bm_rep %>%
  select(rep, method_lbl, AUROC, AUPRC, F1, Precision) %>%
  pivot_longer(cols = c(AUROC, AUPRC, F1, Precision), names_to = "metric", values_to = "val") %>%
  group_by(method_lbl, metric) %>%
  summarise(mean_v = mean(val), sd_v = sd(val), .groups = "drop") %>%
  mutate(metric = factor(metric, levels = c("AUROC", "AUPRC", "F1", "Precision")))

p2a <- ggplot(glob_long, aes(x = metric, y = mean_v, color = method_lbl, fill = method_lbl)) +
  geom_vline(xintercept = c(1.5, 2.5, 3.5), colour = "grey88", linewidth = 0.4) +
  geom_errorbar(aes(ymin = pmax(0, mean_v - sd_v), ymax = pmin(1, mean_v + sd_v)),
                position = position_dodge(width = 0.72), width = 0.18, linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.72), shape = 21, size = 3.1,
             colour = "#1A202C", stroke = 0.45) +
  # Paired two-sided t-test callouts (Cons cJCI vs INTACT) — plotmath superscripts stay 100% Arial-BoldMT!
  annotate("text", x = 1.0, y = 1.018, label = 'bold("vs INTACT: P = 2.27\u00d710"^-5)',
           parse = TRUE, size = 2.45, colour = "#E64B35") +
  annotate("text", x = 2.0, y = 1.018, label = 'bold("P = 3.96\u00d710"^-4)',
           parse = TRUE, size = 2.45, colour = "#E64B35") +
  annotate("text", x = 4.0, y = 1.018, label = "93.7% Prec.",
           size = 2.45, fontface = "bold", colour = "#E64B35") +
  scale_fill_manual(values = method_cols, name = "Method") +
  scale_color_manual(values = method_cols, name = "Method") +
  coord_cartesian(ylim = c(0.65, 1.04)) +
  scale_y_continuous(breaks = seq(0.65, 1.00, by = 0.05)) +
  labs(x = NULL, y = "Score (mean \u00b1 SD, 10 replicates)", title = "Global Discrimination & Precision") +
  bib_theme(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.major.x = element_blank())

# Panel b: Type-I Error & LD-Duplication Control (with bracket & H3 comparison)
fpr_long <- bm_rep %>%
  select(rep, method_lbl,
         `Null (1-Cell\nWinner's Curse)` = rate_null_single,
         `Null (Shared-SNP\n4-Cell Dup)` = rate_null_shared_snp,
         `H3 LD-Confounded\nPleiotropy` = rate_H3_confounded) %>%
  pivot_longer(cols = -c(rep, method_lbl), names_to = "regime", values_to = "val") %>%
  group_by(method_lbl, regime) %>%
  summarise(mean_v = mean(val, na.rm = TRUE) * 100, sd_v = sd(val, na.rm = TRUE) * 100, .groups = "drop") %>%
  mutate(regime = factor(regime, levels = c("Null (1-Cell\nWinner's Curse)",
                                            "Null (Shared-SNP\n4-Cell Dup)",
                                            "H3 LD-Confounded\nPleiotropy")))

p2b <- ggplot(fpr_long, aes(x = regime, y = mean_v, fill = method_lbl)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72, color = "#1A202C", linewidth = 0.25) +
  geom_errorbar(aes(ymin = pmax(0, mean_v - sd_v), ymax = pmin(100, mean_v + sd_v)),
                position = position_dodge(width = 0.78), width = 0.22, linewidth = 0.35) +
  # Bracket highlighting 68x reduction on Shared-SNP 4-Cell Dup
  annotate("segment", x = 1.675, xend = 2.325, y = 105, yend = 105, colour = "#E64B35", linewidth = 0.55) +
  annotate("segment", x = 1.675, xend = 1.675, y = 102, yend = 105, colour = "#E64B35", linewidth = 0.55) +
  annotate("segment", x = 2.325, xend = 2.325, y = 102, yend = 105, colour = "#E64B35", linewidth = 0.55) +
  annotate("text", x = 2.00, y = 110.5, label = 'bold("68\u00d7 \u2193 (P = 1.86\u00d710"^-9*")")',
           parse = TRUE, size = 2.65, color = "#E64B35") +
  annotate("text", x = 2.325, y = 93.0, label = "88.2%", size = 2.55,
           color = "#7B4676", fontface = "bold", hjust = 1.15) +
  annotate("text", x = 1.675, y = 11.5, label = "1.3%", size = 2.75,
           color = "#E64B35", fontface = "bold") +
  # H3 comparison highlight
  annotate("text", x = 3.00, y = 76.2, label = "cJCI 22.3% vs INTACT 37.2%",
           size = 2.35, color = "#3C5488", fontface = "bold") +
  annotate("text", x = 3.00, y = 70.6, label = 'bold("(P = 9.13\u00d710"^-3*")")',
           parse = TRUE, size = 2.35, color = "#3C5488") +
  scale_fill_manual(values = method_cols, name = "Method") +
  coord_cartesian(ylim = c(0, 118)) +
  scale_y_continuous(breaks = seq(0, 100, by = 20)) +
  labs(x = NULL, y = "False Positive Rate (%)", title = "Type-I Error & LD-Duplication Control") +
  bib_theme(base_size = 10) +
  theme(legend.position = "none")

# Panel c: Causal Detection Power Across Architectures (with weak-signal gain bracket!)
pwr_long <- bm_rep %>%
  select(rep, method_lbl,
         `Single-Cell\nStrong Causal` = rate_causal_single_strong,
         `Multi-Cell\nShared-SNP Mod.` = rate_causal_shared_snp,
         `Multi-Cell\nIndep-eQTL Weak` = rate_causal_indep_weak) %>%
  pivot_longer(cols = -c(rep, method_lbl), names_to = "regime", values_to = "val") %>%
  group_by(method_lbl, regime) %>%
  summarise(mean_v = mean(val, na.rm = TRUE) * 100, sd_v = sd(val, na.rm = TRUE) * 100, .groups = "drop") %>%
  mutate(regime = factor(regime, levels = c("Single-Cell\nStrong Causal",
                                            "Multi-Cell\nShared-SNP Mod.",
                                            "Multi-Cell\nIndep-eQTL Weak")))

p2c <- ggplot(pwr_long, aes(x = regime, y = mean_v, fill = method_lbl)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72, color = "#1A202C", linewidth = 0.25) +
  geom_errorbar(aes(ymin = pmax(0, mean_v - sd_v), ymax = pmin(100, mean_v + sd_v)),
                position = position_dodge(width = 0.78), width = 0.22, linewidth = 0.35) +
  # Highlight +22.1% gain on Multi-Cell Indep-eQTL Weak (Ext 71.2% vs Seq 49.1%)
  annotate("segment", x = 2.805, xend = 3.195, y = 93, yend = 93, colour = "#E64B35", linewidth = 0.55) +
  annotate("segment", x = 2.805, xend = 2.805, y = 89, yend = 93, colour = "#E64B35", linewidth = 0.55) +
  annotate("segment", x = 3.195, xend = 3.195, y = 89, yend = 93, colour = "#E64B35", linewidth = 0.55) +
  annotate("text", x = 2.98, y = 105.5,
           label = "67.8–71.2% vs 49.1%",
           size = 2.45, color = "#E64B35", fontface = "bold") +
  annotate("text", x = 2.98, y = 99.3,
           label = 'bold("(+18.7–22.1%, P = 1.33\u00d710"^-4*")")',
           parse = TRUE, size = 2.45, color = "#E64B35") +
  scale_fill_manual(values = method_cols, name = "Method") +
  coord_cartesian(ylim = c(0, 113)) +
  scale_y_continuous(breaks = seq(0, 100, by = 25)) +
  labs(x = NULL, y = "Sensitivity / Power (%)", title = "Causal Detection Power Across Architectures") +
  bib_theme(base_size = 10) +
  theme(legend.position = "none")

# Panel d: Posterior Calibration Curve — move summary box to EMPTY UPPER-LEFT + include coloc.abf!
cal_lbls <- c(
  "cJCI_Conservative"   = "cJCI (Cons)",
  "cJCI_Extended"    = "cJCI (Ext)",
  "INTACT"           = "INTACT (2023)",
  "coloc_PP.H4"      = "coloc.abf (>0.75)",
  "Naive_Indep_cJCI" = "Naive-Indep (Ablation)"
)
bm_cal[, method_lbl := factor(cal_lbls[method], levels = unname(cal_lbls))]

brier_ord <- c("cJCI_Conservative", "cJCI_Extended", "INTACT", "coloc_PPH4_075", "Naive_Indep_cJCI")
brier_short <- c(
  "cJCI_Conservative"   = "cJCI (Cons)",
  "cJCI_Extended"    = "cJCI (Ext)",
  "INTACT"           = "INTACT",
  "coloc_PPH4_075"   = "coloc.abf",
  "Naive_Indep_cJCI" = "Naive-Indep"
)
brier_df <- bm_rep %>%
  filter(method %in% brier_ord) %>%
  mutate(m_ord = factor(method, levels = brier_ord)) %>%
  group_by(m_ord, method) %>%
  summarise(b = mean(Brier), e = mean(ECE), .groups = "drop") %>%
  arrange(m_ord) %>%
  mutate(
    name_lbl = paste0(brier_short[method], ":"),
    stat_lbl = sprintf("Brier %.3f  |  ECE %.3f", b, e),
    y_pos = seq(1.046, 0.834, length.out = n()),
    fface = ifelse(grepl("^cJCI", method), "bold", "plain")
  )

p2d <- ggplot(bm_cal[n >= 5], aes(x = pred_mean, y = obs_frac, color = method_lbl)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.55) +
  geom_line(linewidth = 0.95, alpha = 0.92) +
  geom_point(aes(size = n), alpha = 0.92) +
  scale_color_manual(values = method_cols, name = "Method") +
  scale_size_continuous(range = c(1.6, 4.4), guide = "none") +
  # Clean two-column Arial summary box in empty upper-left — ZERO curve overlap, ZERO mono font!
  annotate("rect", xmin = 0.008, xmax = 0.500, ymin = 0.802, ymax = 1.078,
           fill = "white", alpha = 0.94, colour = "#334155", linewidth = 0.35) +
  annotate("text", x = 0.022, y = brier_df$y_pos, label = brier_df$name_lbl,
           hjust = 0, vjust = 0.5, size = 2.05, family = "Arial",
           fontface = brier_df$fface, colour = "#1A202C") +
  annotate("text", x = 0.486, y = brier_df$y_pos, label = brier_df$stat_lbl,
           hjust = 1, vjust = 0.5, size = 2.05, family = "Arial",
           fontface = brier_df$fface, colour = "#1A202C") +
  coord_cartesian(xlim = c(0, 1.01), ylim = c(0, 1.09)) +
  scale_y_continuous(breaks = seq(0, 1.0, by = 0.25)) +
  labs(x = "Predicted Causal Probability", y = "Observed Causal Fraction",
       title = "Posterior Calibration (1000G EUR LD)") +
  bib_theme(base_size = 10) +
  theme(legend.position = "none")

# Single unified bottom legend (keep ONLY the bar fill legend from p2b so zero duplicate/overflow legends!)
p2a_clean <- p2a + guides(fill = "none", color = "none")
p2b_clean <- p2b + theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 1))
p2c_clean <- p2c + guides(fill = "none")
p2d_clean <- p2d + guides(color = "none")

fig2 <- ((p2a_clean | p2b_clean) / (p2c_clean | p2d_clean)) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  tag_theme &
  theme(legend.position = "bottom")

save_arial(fig2, "Figure_2_benchmark", dir = FIG_DIR, width = 12.6, height = 8.8)

# ==============================================================================
# FIGURE 3: Real 144-Locus Discovery Landscape & Cell-Type Propensity u_c
# ==============================================================================
cat("[Fig 3] Building Figure_3_discovery...\n")

res144 <- fread(file.path(P1_OUT, "glioma_cjci_all144_results.csv"))
u_df   <- fread(file.path(P1_OUT, "glioma_cell_random_effect_u.csv"))
res144[, gene_sym := sub("_ENSG.*", "", gene)]
res144[, neglog10p := pmin(-log10(pmax(mr_p, 1e-35)), 15)]

res144[, category := fifelse(
  cjci_cons_causal == 1 & seq_causal == 0, "cJCI Rescued (8 loci)",
  fifelse(cjci_cons_causal == 1 & seq_causal == 1, "Both cJCI & Sequential (13 loci)",
          fifelse(CPP_cons >= 0.20, "Tier-2 Suggestive (0.20 \u2264 CPP < 0.50)*",
                  fifelse(PP.H3 > 0.75, "Rejected H3 LD-Confounded", "Rejected Null")))
)]
cat_levels <- c(
  "cJCI Rescued (8 loci)",
  "Both cJCI & Sequential (13 loci)",
  "Tier-2 Suggestive (0.20 \u2264 CPP < 0.50)*",
  "Rejected H3 LD-Confounded",
  "Rejected Null"
)
cat_cols <- c(
  "cJCI Rescued (8 loci)"                   = "#E64B35",
  "Both cJCI & Sequential (13 loci)"        = "#3C5488",
  "Tier-2 Suggestive (0.20 \u2264 CPP < 0.50)*" = "#F28E2B",
  "Rejected H3 LD-Confounded"               = "#9E6B99",
  "Rejected Null"                           = "#C9CED8"
)
res144[, category := factor(category, levels = cat_levels)]

label_genes <- c("EGFR", "GALNT6", "SLC4A8", "SLC16A8", "JAK1", "POLR2F",
                 "PICK1", "AL022322.1", "TPTEP2-CSNK1E", "BAIAP2L2",
                 "GAL3ST2", "CCDC88B", "HMBOX1", "TGFA", "HSD17B13",
                 "SCFD1", "SCAPER", "MIR4300HG")
lbl_dt <- res144[gene_sym %in% label_genes][order(-CPP_cons, mr_p)][!duplicated(gene_sym)]
lbl_dt[, tag_expr := ifelse(
  gene_sym == "EGFR",
  'bolditalic("EGFR")*bold(" (P = 2\u00d710"^{-31}*")")',
  sprintf('bolditalic("%s")', gene_sym)
)]

lbl_dt[, nx := fcase(
  gene_sym == "TPTEP2-CSNK1E", -0.06,
  gene_sym == "AL022322.1",    -0.06,
  gene_sym == "GAL3ST2",       +0.09,
  gene_sym == "CCDC88B",       +0.08,
  gene_sym == "HMBOX1",        -0.04,
  gene_sym == "MIR4300HG",      0.00,
  default = 0
)]
lbl_dt[, ny := fcase(
  gene_sym == "AL022322.1",    -0.55,
  gene_sym == "GAL3ST2",       +0.45,
  gene_sym == "CCDC88B",       -0.65,
  gene_sym == "HMBOX1",        -0.75,
  gene_sym == "MIR4300HG",     +0.75,
  default = 0
)]

p3a <- ggplot(res144, aes(x = PP.H4, y = neglog10p, color = category, size = CPP_cons)) +
  geom_vline(xintercept = 0.75, linetype = "dashed", color = "grey45", linewidth = 0.5) +
  geom_hline(yintercept = -log10(5e-5), linetype = "dotted", color = "grey45", linewidth = 0.5) +
  annotate("text", x = 0.735, y = 15.4, label = "PP.H4 = 0.75", hjust = 1, vjust = 1,
           size = 2.65, color = "grey35", fontface = "italic") +
  # Placed cleanly in empty middle corridor -> ZERO collision with MIR4300HG!
  annotate("text", x = 0.30, y = -log10(5e-5) + 0.35, label = "Approx. BH-FDR = 0.05",
           hjust = 0.5, vjust = 0, size = 2.55, color = "grey35", fontface = "italic") +
  geom_point(alpha = 0.88) +
  geom_text_repel(
    data = lbl_dt, aes(label = tag_expr), parse = TRUE, size = 2.72,
    nudge_x = lbl_dt$nx, nudge_y = lbl_dt$ny,
    seed = 2026, max.overlaps = 40, force = 7.5, force_pull = 0.30,
    box.padding = 0.50, point.padding = 0.38, min.segment.length = 0,
    segment.color = "grey55", segment.size = 0.30, show.legend = FALSE
  ) +
  scale_color_manual(values = cat_cols, name = "Discovery Category") +
  scale_size_continuous(range = c(1.6, 4.4), name = "CPP") +
  coord_cartesian(xlim = c(-0.04, 1.11), ylim = c(2.1, 15.9)) +
  labs(
    x = "Harmonized coloc.abf PP.H4",
    y = expression(-log[10](P[MR]) ~ "(capped at 15)"),
    title = "Joint MR + Colocalization Landscape (144 Ascertained / 10,924 Genome Tests)",
    caption = "*Tier-2 includes 2 Sequential-only hits recalibrated by cJCI (SCFD1 GBM, TGFA All glioma; 15 Seq = 13 Both + 2 Tier-2; 21 cJCI = 13 Both + 8 Rescued)"
  ) +
  bib_theme(base_size = 10) +
  theme(
    legend.position = "right",
    plot.caption = element_text(size = 7.6, colour = "#4A5568", hjust = 0, face = "italic")
  )

# Panel b: Real-Data LD & Genome Calibration Ablation (clean italic labels + leader lines)
lbl_b <- res144[gene_sym %in% c("EGFR", "GALNT6", "SLC16A8", "JAK1", "PICK1",
                                "BAIAP2L2", "GAL3ST2", "HMBOX1", "TGFA",
                                "HSD17B13", "SCFD1")][order(-abs(CPP_cons - CPP_uncalibrated_naive))][!duplicated(gene_sym)]
lbl_b[, tag_expr := sprintf('bolditalic("%s")', gene_sym)]

p3b <- ggplot(res144, aes(x = CPP_uncalibrated_naive, y = CPP_cons, color = category)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.45) +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "#E64B35", linewidth = 0.55) +
  geom_vline(xintercept = 0.5, linetype = "dotted", color = "grey55", linewidth = 0.5) +
  annotate("text", x = 0.02, y = 0.535, label = "Rescued by cJCI", hjust = 0, vjust = 0,
           size = 2.45, color = "#E64B35", fontface = "italic") +
  annotate("text", x = 0.99, y = 0.03, label = "LD-recalibrated", hjust = 1, vjust = 0,
           size = 2.45, color = "#B85A14", fontface = "italic") +
  geom_point(size = 2.35, alpha = 0.88) +
  geom_text_repel(
    data = lbl_b, aes(label = tag_expr), parse = TRUE, size = 2.65,
    color = "#1A202C", seed = 42, max.overlaps = 30, force = 7.0,
    box.padding = 0.50, point.padding = 0.32, min.segment.length = 0,
    segment.color = "grey55", segment.size = 0.30, show.legend = FALSE
  ) +
  scale_color_manual(values = cat_cols, guide = "none") +
  coord_cartesian(xlim = c(-0.02, 1.04), ylim = c(-0.02, 1.06)) +
  labs(x = "Uncalibrated Naive CPP (No LD Corr.)",
       y = "Calibrated cJCI CPP (LD + Genome)",
       title = "Real-Data LD & Genome Calibration Ablation") +
  bib_theme(base_size = 10)

# Panel c: Power-Adjusted Cell-Type Random Effect u_c (labels placed cleanly right of 95% CrI!)
u_df[, cell_clean := gsub("\\.", " ", gsub("\\.\\.\\.", "/", cell_type))]
u_df[, cell_lbl := sprintf("%s\n(n = %d / %d)", cell_clean, n_selected, n_tested)]
u_df[, cell_lbl := factor(cell_lbl, levels = rev(cell_lbl))]
u_df[, dir_col := ifelse(u_mean >= 0, "Positive", "Negative")]

p3c <- ggplot(u_df, aes(x = u_mean, y = cell_lbl, color = dir_col)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.5) +
  geom_errorbar(aes(xmin = u_lo95, xmax = u_hi95), width = 0.25, linewidth = 0.75, orientation = "y") +
  geom_point(size = 3.2) +
  # Placed at right end of 95% CrI bar -> ZERO collision with x = 0 line!
  geom_text(aes(x = u_hi95 + 0.08, label = sprintf("%+.2f", u_mean)),
            hjust = 0, size = 2.75, color = "#1A202C", fontface = "bold") +
  scale_color_manual(values = dir_cols, guide = "none") +
  coord_cartesian(xlim = c(-1.75, 2.25)) +
  labs(x = expression("Power-Adjusted Cell Propensity " * u[c] * " (Posterior Mean & 95% CrI)"),
       y = NULL,
       title = "Exploratory Cell-Type Propensity (All 95% CrIs Cross 0)") +
  bib_theme(base_size = 10)

fig3 <- p3a / (p3b + p3c + plot_layout(widths = c(1.0, 1.18))) +
  plot_layout(heights = c(1.20, 1.0)) +
  plot_annotation(tag_levels = "a") &
  tag_theme
save_arial(fig3, "Figure_3_discovery", dir = FIG_DIR, width = 12.4, height = 9.4)

# ==============================================================================
# FIGURE 4: Dual-Model Concordance, Sensitivities & coloc.susie Fine-Mapping
# ==============================================================================
cat("[Fig 4] Building Figure_4_dualmodel...\n")

sub_sens   <- fread(file.path(P1_OUT, "glioma_subtypes_only_sensitivity.csv"))
prior_sens <- fread(file.path(P1_OUT, "glioma_prior_sensitivity.csv"))
susie_df   <- fread(file.path(P2_OUT, "coloc_susie_fine_mapping_summary.csv"))

res144[, agree_dual := ifelse(cjci_cons_causal == cjci_ext_causal,
                              ifelse(cjci_cons_causal == 1, "Dual Confirmed (21)", "Dual Negative (122)"),
                              "Discrepant (TGFA GBM)")]
res144[, agree_dual := factor(agree_dual, levels = c("Dual Confirmed (21)", "Discrepant (TGFA GBM)", "Dual Negative (122)"))]
dual_cols <- c(
  "Dual Confirmed (21)"   = "#E64B35",
  "Discrepant (TGFA GBM)" = "#9E6B99",
  "Dual Negative (122)"   = "#8491B4"
)

lbl_4a <- res144[gene_sym %in% c("TGFA", "HMBOX1", "HSD17B13", "GAL3ST2") &
                   phenotype %in% c("GBM", "non_GBM")][order(-CPP_ext)][!duplicated(gene_sym)]
lbl_4a[, tag_expr := sprintf('bolditalic("%s")*bold(" (%s)")', gene_sym, clean_pheno(phenotype))]
lbl_4a[, nx := fcase(gene_sym == "TGFA", -0.14, gene_sym == "HSD17B13", +0.16, gene_sym == "GAL3ST2", -0.12, default = +0.12)]
lbl_4a[, ny := fcase(gene_sym == "TGFA", +0.09, gene_sym == "HSD17B13", -0.07, gene_sym == "GAL3ST2", +0.08, default = -0.09)]

r_dual <- cor(res144$CPP_cons, res144$CPP_ext)
p4a <- ggplot(res144, aes(x = CPP_cons, y = CPP_ext, color = agree_dual)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45") +
  geom_vline(xintercept = 0.5, linetype = "dotted", color = "grey55") +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "grey55") +
  geom_point(size = 2.4, alpha = 0.88) +
  geom_text_repel(
    data = lbl_4a, aes(label = tag_expr), parse = TRUE, size = 2.65,
    nudge_x = lbl_4a$nx, nudge_y = lbl_4a$ny,
    seed = 101, force = 6, box.padding = 0.50, point.padding = 0.35,
    min.segment.length = 0, segment.color = "grey55", segment.size = 0.30,
    show.legend = FALSE
  ) +
  scale_color_manual(values = dual_cols, name = NULL) +
  annotate("label", x = 0.01, y = 0.99, hjust = 0, vjust = 1,
           label = sprintf("Pearson r = %.4f\nAgreement = 99.3%% (143/144)\n0 divergences (both models)", r_dual),
           size = 2.7, fill = "white", alpha = 0.93, linewidth = 0.35) +
  coord_cartesian(xlim = c(-0.02, 1.04), ylim = c(-0.02, 1.04)) +
  labs(x = "Conservative cJCI (CPP)", y = "Extended cJCI (Horseshoe + LKJ)",
       title = "Dual-Model Structural Concordance") +
  bib_theme(base_size = 10) +
  theme(legend.position = "bottom")

# Panel b: Subtypes-Only vs All-3 Phenotypes Sensitivity (clean labels, flush layout!)
r_sub <- cor(sub_sens$CPP_cons, sub_sens$CPP_cons_all3)
sub_sens[, st_col := factor(ifelse(CPP_cons > 0.5, "Confirmed (15)", "Non-confirmed"),
                            levels = c("Confirmed (15)", "Non-confirmed"))]
p4b <- ggplot(sub_sens, aes(x = CPP_cons_all3, y = CPP_cons, color = st_col)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45") +
  geom_vline(xintercept = 0.5, linetype = "dotted", color = "grey55") +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "grey55") +
  geom_point(size = 2.4, alpha = 0.88) +
  scale_color_manual(values = c("Confirmed (15)" = "#E64B35", "Non-confirmed" = "#8491B4"), name = NULL) +
  annotate("label", x = 0.01, y = 0.99, hjust = 0, vjust = 1,
           label = sprintf("Pearson r = %.4f\nAgreement = 100.0%% (15/15)\nZero All-glioma overlap bias", r_sub),
           size = 2.7, fill = "white", alpha = 0.93, linewidth = 0.35) +
  coord_cartesian(xlim = c(-0.02, 1.04), ylim = c(-0.02, 1.04)) +
  labs(x = "All 3 Phenotypes CPP", y = "Mutually Exclusive Subtypes Only CPP",
       title = "Phenotype-Overlap Sensitivity (GBM + Non-GBM)") +
  bib_theme(base_size = 10) +
  theme(legend.position = "bottom")

# Panel c: Slab Prior Scale Sensitivity (Top 22 Loci) — clean italic genes + clean phenotype names + tau_slab legend!
prior_sens[, gene_sym := sub("_ENSG.*", "", gene)]
prior_top <- prior_sens[order(-CPP_slab045)][1:22]
prior_top[, uid := sprintf("R%02d", seq_len(.N))]
prior_top[, uid := factor(uid, levels = rev(uid))]
prior_top[, pm_lbl := sprintf('italic("%s")*" (%s, %s)"',
                              gene_sym, clean_cell_full(cell_type), clean_pheno(phenotype))]
y_lab_4c <- setNames(parse(text = prior_top$pm_lbl), prior_top$uid)

p4c <- ggplot(prior_top, aes(y = uid)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey45", linewidth = 0.45) +
  geom_segment(aes(x = pmin(CPP_slab030, CPP_slab045, CPP_slab100),
                   xend = pmax(CPP_slab030, CPP_slab045, CPP_slab100), yend = uid),
               color = "grey65", linewidth = 0.9) +
  geom_point(aes(x = CPP_slab030, color = "s030"), size = 2.15) +
  geom_point(aes(x = CPP_slab045, color = "s045"), size = 2.65) +
  geom_point(aes(x = CPP_slab100, color = "s100"), size = 2.15) +
  scale_y_discrete(labels = y_lab_4c) +
  scale_color_manual(
    values = c("s030" = "#4DBBD5", "s045" = "#E64B35", "s100" = "#27456B"),
    labels = c("s030" = expression(tau[slab] == "0.30"),
               "s045" = expression(tau[slab] == "0.45 (Primary)"),
               "s100" = expression(tau[slab] == "1.00")),
    name = NULL
  ) +
  coord_cartesian(xlim = c(0.16, 1.02)) +
  labs(x = "Posterior Causal Probability (CPP)", y = NULL,
       title = "Slab Prior Scale Sensitivity (Top 22 Loci)") +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7.4))

# Panel d: Multi-Signal coloc.susie Fine-Mapping (ZERO label collisions + clean ΔPP.H4 & s_RSS!)
susie_v <- susie_df[!is.na(susie_max_PPH4)]
susie_v[, grp := factor(ifelse(CPP_cons > 0.5, "cJCI Confirmed (13 loci)", "H3 Neg. Control (2 loci)"),
                        levels = c("cJCI Confirmed (13 loci)", "H3 Neg. Control (2 loci)"))]
susie_v[, lbl_pm := ""]
susie_v[gene == "GALNT6" & phenotype == "GBM",       lbl_pm := 'bolditalic("GALNT6")*bold("/")*bolditalic("SLC4A8")*bold(" (GBM; 0.994)")']
susie_v[gene == "EGFR" & phenotype == "all_glioma",  lbl_pm := 'bolditalic("EGFR")*bold(" (All glioma; CS = 1, 3)")']
susie_v[gene == "CCDC88B" & phenotype == "GBM",      lbl_pm := 'bolditalic("CCDC88B")']
susie_v[gene == "JAK1" & phenotype == "GBM",         lbl_pm := 'bolditalic("JAK1")*bold(" (GBM)")']
susie_v[gene == "POLR2F" & phenotype == "GBM",       lbl_pm := 'bolditalic("POLR2F")']
susie_v[gene == "TPTEP2-CSNK1E" & phenotype == "GBM",lbl_pm := 'bolditalic("TPTEP2-CSNK1E")*bold(" (CS = 2, 1)")']
susie_v[gene == "PICK1" & phenotype == "GBM",        lbl_pm := 'bolditalic("PICK1")']
susie_v[gene == "SCAPER",                            lbl_pm := 'bolditalic("SCAPER")*bold(" (H3 = 0.999)")']
susie_v[gene == "MIR4300HG",                         lbl_pm := 'bolditalic("MIR4300HG")*bold(" (H3 = 0.997)")']

r_sus <- cor(susie_v$abf_PPH4, susie_v$susie_max_PPH4)
mad_sus <- mean(abs(susie_v$abf_PPH4 - susie_v$susie_max_PPH4))

susie_v[, nx := fcase(gene == "POLR2F", -0.10, gene == "TPTEP2-CSNK1E", -0.14, gene == "EGFR", -0.16, gene == "CCDC88B", +0.08, default = 0)]
susie_v[, ny := fcase(gene == "POLR2F", +0.09, gene == "TPTEP2-CSNK1E", +0.08, gene == "PICK1", -0.09, gene == "CCDC88B", -0.06, default = 0)]

p4d <- ggplot(susie_v, aes(x = abf_PPH4, y = susie_max_PPH4, color = grp)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45") +
  geom_point(size = 3.1, alpha = 0.90) +
  geom_text_repel(
    data = susie_v[lbl_pm != ""], aes(label = lbl_pm), parse = TRUE, size = 2.55,
    nudge_x = susie_v[lbl_pm != ""]$nx, nudge_y = susie_v[lbl_pm != ""]$ny,
    seed = 77, max.overlaps = 30, force = 8.0, force_pull = 0.25,
    box.padding = 0.52, point.padding = 0.38, min.segment.length = 0,
    segment.color = "grey55", segment.size = 0.30, show.legend = FALSE
  ) +
  scale_color_manual(values = c("cJCI Confirmed (13 loci)" = "#E64B35",
                                "H3 Neg. Control (2 loci)" = "#9E6B99"), name = NULL) +
  annotate("label", x = 1.03, y = -0.02, hjust = 1, vjust = 0,
           label = sprintf("Pearson r = %.4f\nMean |\u0394PP.H4| = %.4f\nMax s(RSS) = %.3f",
                           r_sus, mad_sus, max(susie_v$s_rss_gwas)),
           size = 2.65, fill = "white", alpha = 0.94, linewidth = 0.35) +
  coord_cartesian(xlim = c(-0.05, 1.07), ylim = c(-0.05, 1.09)) +
  labs(x = "Harmonized coloc.abf PP.H4", y = "Multi-Signal coloc.susie Max PP.H4",
       title = "SuSiE Fine-Mapping (15 Dual-CS Loci)") +
  bib_theme(base_size = 10) +
  theme(legend.position = "bottom")

# Decouple top row & bottom row left margins via wrap_elements so Panel a is flush left (ZERO dead whitespace)!
row_top <- wrap_elements(full = (p4a + labs(tag = "a") + tag_theme) | (p4b + labs(tag = "b") + tag_theme))
row_bot <- wrap_elements(full = ((p4c + labs(tag = "c") + tag_theme) | (p4d + labs(tag = "d") + tag_theme)) +
                           plot_layout(widths = c(1.15, 1.0)))
fig4 <- (row_top / row_bot) + plot_layout(heights = c(0.95, 1.18))
save_arial(fig4, "Figure_4_dualmodel", dir = FIG_DIR, width = 12.6, height = 9.6)

# ==============================================================================
# FIGURE 5: 4D TPS Prioritization & Weight Sensitivity
# ==============================================================================
cat("[Fig 5] Building Figure_5_tps...\n")

tps_c <- fread(file.path(P1_OUT, "glioma_tps_confirmed_targets.csv"))
rk_c  <- fread(file.path(P1_OUT, "glioma_tps_sensitivity_ranks_confirmed.csv"))

tps_c[, uid := sprintf("T%02d", rank_confirmed)]
tps_c[, uid := factor(uid, levels = rev(uid))]
tps_c[, cell_short := clean_cell_short(best_cell)]
tps_c[, pm_lbl := sprintf('"#%d "*italic("%s")*" [%s, %s%s]"',
                          rank_confirmed, gene, cell_short, locus_id,
                          ifelse(shared_lead_snp_flag == 1, "*", ""))]
y_lab_5a <- setNames(parse(text = tps_c$pm_lbl), tps_c$uid)

# Panel a: 4-Dimension Stacked Bar Chart (locked Gold Druggability + Cell Type + Italic Genes!)
tps_long <- tps_c %>%
  transmute(
    uid,
    Causal        = 0.40 * causal_norm,
    Expression    = 0.25 * expr_norm,
    Communication = 0.15 * comm_norm,
    Druggability  = 0.20 * drugg_norm
  ) %>%
  pivot_longer(cols = -uid, names_to = "Dimension", values_to = "contrib") %>%
  mutate(Dimension = factor(Dimension, levels = c("Druggability", "Communication", "Expression", "Causal")))

p5a <- ggplot(tps_long, aes(x = contrib, y = uid, fill = Dimension)) +
  geom_col(color = "#1A202C", linewidth = 0.28, width = 0.72) +
  geom_text(data = tps_c, aes(x = TPS + 0.014, y = uid, label = sprintf("%.3f", TPS)),
            inherit.aes = FALSE, hjust = 0, size = 2.95, fontface = "bold", colour = "#1A202C") +
  scale_y_discrete(labels = y_lab_5a) +
  scale_x_continuous(breaks = seq(0, 0.80, by = 0.20)) +
  scale_fill_manual(values = tps_dim_cols, name = "TPS Dimension",
                    breaks = c("Causal", "Expression", "Communication", "Druggability")) +
  coord_cartesian(xlim = c(0, 0.88)) +
  labs(x = "Weighted TPS Score (0.40 Causal + 0.25 Expression + 0.15 Communication + 0.20 Druggability)",
       y = NULL,
       title = "4D Target Prioritization of 13 Dual-Confirmed Causal Genes (* Shared Lead SNP)") +
  bib_theme(base_size = 10) +
  theme(legend.position = "bottom")

# Panel b: Rank Rescue — FIX Unchanged dot color to match legend + Unicode arrows + italic genes!
tps_shift <- tps_c %>%
  select(gene, rank_confirmed, rank_sparse_baseline, clinical_drug_count) %>%
  mutate(
    delta = rank_sparse_baseline - rank_confirmed,
    shift_grp = factor(
      ifelse(delta > 0, "Improved Rank", ifelse(delta == 0, "Unchanged", "Lowered Rank")),
      levels = c("Improved Rank", "Lowered Rank", "Unchanged")
    ),
    gene_ord = factor(gene, levels = rev(gene))
  )
y_lab_5b <- setNames(parse(text = sprintf('italic("%s")', levels(tps_shift$gene_ord))), levels(tps_shift$gene_ord))

shift_cols <- c(
  "Improved Rank" = "#E64B35",
  "Lowered Rank"  = "#27456B",
  "Unchanged"     = "#8491B4"
)

p5b <- ggplot(tps_shift, aes(y = gene_ord)) +
  geom_segment(
    data = filter(tps_shift, delta != 0),
    aes(x = rank_sparse_baseline, xend = rank_confirmed, yend = gene_ord, color = shift_grp),
    linewidth = 1.05, arrow = arrow(length = unit(0.16, "cm"), type = "closed")
  ) +
  geom_point(
    data = filter(tps_shift, delta != 0),
    aes(x = rank_sparse_baseline), color = "#94A3B8", size = 2.5
  ) +
  # Color endpoint by shift_grp so Unchanged (EGFR 1->1, GALNT6 2->2) matches legend slate-blue!
  geom_point(aes(x = rank_confirmed, color = shift_grp), size = 3.1) +
  geom_text(aes(x = pmax(rank_sparse_baseline, rank_confirmed) + 1.4,
                label = sprintf("%d \u2192 %d", rank_sparse_baseline, rank_confirmed)),
            hjust = 0, size = 2.7, fontface = "bold", color = "#1A202C") +
  scale_y_discrete(labels = y_lab_5b) +
  scale_color_manual(values = shift_cols, name = NULL, drop = FALSE) +
  coord_cartesian(xlim = c(0, 44)) +
  labs(x = "Rank Position (Sparse \u2192 Complete 71-Gene TPS; lower = higher)", y = NULL,
       title = "Rank Rescue After Complete 71-Gene Annotation") +
  bib_theme(base_size = 10) +
  theme(legend.position = "bottom")

# Panel c: Weight Sensitivity — Unicode ρ, ±, en-dash, italic genes, Top-5 shaded band!
rk_plot <- merge(rk_c, tps_c[, .(gene, rank_confirmed)], by = "gene")
setorder(rk_plot, rank_confirmed)
rk_plot[, gene_f := factor(gene, levels = rev(gene))]
rk_plot[, top5 := factor(ifelse(rank_base <= 5, "Top-5 Core Targets", "Rank 6\u201313 Targets"),
                         levels = c("Top-5 Core Targets", "Rank 6\u201313 Targets"))]
y_lab_5c <- setNames(parse(text = sprintf('italic("%s")', levels(rk_plot$gene_f))), levels(rk_plot$gene_f))

p5c <- ggplot(rk_plot, aes(y = gene_f, color = top5)) +
  annotate("rect", xmin = 0.5, xmax = 5.5, ymin = 8.5, ymax = 13.5,
           fill = "#E64B35", alpha = 0.06) +
  geom_vline(xintercept = 5.5, linetype = "dashed", color = "#E64B35", alpha = 0.5, linewidth = 0.45) +
  geom_segment(aes(x = rank_min, xend = rank_max, yend = gene_f), linewidth = 2.7, alpha = 0.55) +
  geom_point(aes(x = rank_base), size = 3.2) +
  scale_y_discrete(labels = y_lab_5c) +
  scale_x_continuous(breaks = 1:13) +
  scale_color_manual(values = c("Top-5 Core Targets" = "#E64B35",
                                "Rank 6\u201313 Targets" = "#8491B4"), name = NULL) +
  annotate("label", x = 13.3, y = 13.2, hjust = 1, vjust = 1,
           label = "10 Structured Schemes:\n  Top-5 overlap: 100.0%\n  Spearman \u03c1: 0.984\u20131.000\n1,000 Dirichlet MC:\n  Top-5: 96.7% \u00b1 7.4%\n  Mean \u03c1: 0.979",
           size = 2.65, fill = "white", alpha = 0.95, linewidth = 0.35) +
  labs(x = "Rank Range Across 10 Weight Perturbations (\u00b120% & Equal)", y = NULL,
       title = "Multi-Dimensional Weight Sensitivity") +
  bib_theme(base_size = 10) +
  theme(legend.position = "bottom")

fig5 <- p5a / (p5b | p5c) +
  plot_layout(heights = c(1.16, 1.0)) +
  plot_annotation(tag_levels = "a") &
  tag_theme
save_arial(fig5, "Figure_5_tps", dir = FIG_DIR, width = 12.4, height = 9.2)

cat("\n[Main Figures] All 4 main figures (Figs. 2-5) exported successfully.\n")
