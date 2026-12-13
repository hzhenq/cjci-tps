#!/usr/bin/env Rscript
# Generate Supplementary Figures S1 to S5 (embedded Arial PDF, SVG, and 300 dpi PNG)
# directly from data/ into outputs/figures/.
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
P1_DATA <- file.path(REPO_ROOT, "data", "glioma")
P1_OUT  <- file.path(REPO_ROOT, "data", "precomputed")
P2_DATA <- file.path(REPO_ROOT, "data", "benchmark")
P2_OUT  <- file.path(REPO_ROOT, "data", "precomputed")
FIG_DIR <- file.path(REPO_ROOT, "outputs", "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

bib_theme <- function(base_size = 9.5) {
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

# Locked global 6-method palette (100% synced with Fig 2 & Fig S6!)
m_all <- c("cJCI_Conservative", "cJCI_Extended", "INTACT", "coloc_PPH4_075",
           "Sequential_MR_coloc", "Naive_Indep_cJCI")
m_lbls <- c(
  "cJCI_Conservative"      = "cJCI (Cons)",
  "cJCI_Extended"       = "cJCI (Ext)",
  "INTACT"              = "INTACT (2023)",
  "coloc_PPH4_075"      = "coloc.abf (>0.75)",
  "Sequential_MR_coloc" = "Sequential MR+coloc",
  "Naive_Indep_cJCI"    = "Naive-Indep (Ablation)"
)
m_cols <- c(
  "cJCI (Cons)"            = "#E64B35",
  "cJCI (Ext)"             = "#F28E2B",
  "INTACT (2023)"          = "#3C5488",
  "coloc.abf (>0.75)"      = "#8491B4",
  "Sequential MR+coloc"    = "#4DBBD5",
  "Naive-Indep (Ablation)" = "#9E6B99"
)

# ==============================================================================
# FIGURE S1: Empirical Glioma Multi-Cell LD Trap & Per-Replicate 1000G Benchmark
# ==============================================================================
cat("[Fig S1] Building Supplementary_Figure_S1_ld_benchmark_detail...\n")

res144 <- fread(file.path(P1_OUT, "glioma_cjci_all144_results.csv"))
ld_tab <- fread(file.path(P1_DATA, "multicell_lead_snp_ld.csv"))
bm_rep <- fread(file.path(P2_OUT, "benchmark_snp_level_by_rep.csv"))
ld_blk <- fread(file.path(P2_DATA, "real_1kg_ld_blocks_summary.csv"))

res144[, gene_sym := sub("_ENSG.*", "", gene)]
res144[, gp := paste(gene_sym, phenotype, sep = " | ")]

# Panel a: 23 Multi-cell blocks — italic genes, clean phenotype names, subscript W_eff!
mc_blk <- res144[, .(K = .N, W_eff = mean(W_eff_block), n_snps = uniqueN(lead_snp),
                     snps = list(unique(lead_snp))), by = .(gp, gene_sym, phenotype)][K >= 2]
mc_blk[, mean_r2 := sapply(seq_len(.N), function(i) {
  us <- snps[[i]]
  if (length(us) == 1) return(1.0)
  sub_ld <- ld_tab[snp_a %in% us & snp_b %in% us & snp_a < snp_b]
  if (nrow(sub_ld) > 0) mean(sub_ld$r2) else NA_real_
})]
setorder(mc_blk, -K, -W_eff)
mc_blk[, uid := sprintf("M%02d", seq_len(.N))]
mc_blk[, uid := factor(uid, levels = rev(uid))]
mc_blk[, pm_lbl := sprintf('italic("%s")*" (%s)"', gene_sym, clean_pheno(phenotype))]
y_lab_S1a <- setNames(parse(text = mc_blk$pm_lbl), mc_blk$uid)
mc_blk[, r2_txt := ifelse(is.na(mean_r2), "1KG trunc.", sprintf("r\u00b2=%.2f", mean_r2))]

pS1a <- ggplot(mc_blk, aes(y = uid)) +
  geom_segment(aes(x = W_eff, xend = K, yend = uid), color = "grey65", linewidth = 1.15) +
  geom_point(aes(x = K, color = "K"), size = 2.8) +
  geom_point(aes(x = W_eff, color = "Weff"), size = 3.1) +
  geom_text(aes(x = K + 0.14, label = sprintf("W=%.2f (%s)", W_eff, r2_txt)),
            hjust = 0, size = 2.45, color = "#1A202C") +
  scale_y_discrete(labels = y_lab_S1a) +
  scale_color_manual(
    values = c("Weff" = "#E64B35", "K" = "#9E6B99"),
    labels = c("Weff" = expression("Effective independent tests " * W[eff]),
               "K"    = expression("Nominal cell count " * K)),
    breaks = c("Weff", "K"),
    name = NULL
  ) +
  scale_x_continuous(breaks = 1:6, limits = c(0.8, 6.95)) +
  labs(x = "Effective Independent GWAS Tests vs Nominal Cell Count", y = NULL,
       title = "All 23 Glioma Multi-Cell Blocks: Severe LD Compression") +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7.6))

# Panel b: Per-replicate trajectories across all 6 methods (locked palette + Y breathing room!)
rep_long <- bm_rep[method %in% m_all] %>%
  transmute(
    rep = rep + 1L,
    method_lbl = factor(m_lbls[method], levels = unname(m_lbls)),
    AUROC = AUROC,
    AUPRC = AUPRC,
    `Shared-SNP Null FPR` = rate_null_shared_snp
  ) %>%
  pivot_longer(cols = c(AUROC, AUPRC, `Shared-SNP Null FPR`), names_to = "metric", values_to = "val") %>%
  mutate(metric = factor(metric, levels = c("AUROC", "AUPRC", "Shared-SNP Null FPR")))

pS1b <- ggplot(rep_long, aes(x = rep, y = val, color = method_lbl)) +
  geom_line(linewidth = 0.78, alpha = 0.88) +
  geom_point(size = 1.9) +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = 1:10) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.10))) +
  scale_color_manual(values = m_cols, name = NULL) +
  guides(color = guide_legend(nrow = 2)) +
  labs(x = "Independent 1000G EUR Simulation Replicate (7,502 tests / rep)", y = "Metric Value",
       title = "Per-Replicate Stability Across 10 Full-Genome Screens") +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "bottom")

# Panel c: 20 Real 1000G EUR LD Blocks — NATURAL NUMERIC CHROMOSOME ORDER + ZERO OVERLAP!
chr_num_order <- c("chr1", "chr4", "chr7", "chr8", "chr11", "chr12", "chr15", "chr22")
ld_blk[, chr := factor(chr, levels = chr_num_order)]
ld_blk[, block := as.character(block)]

pS1c <- ggplot(ld_blk, aes(x = span_kb, y = mean_r2, size = frac_high_ld, color = chr)) +
  geom_point(alpha = 0.88) +
  geom_text_repel(
    aes(label = block), size = 2.45, fontface = "bold",
    seed = 2026, max.overlaps = 30, force = 6.5, box.padding = 0.45, point.padding = 0.35,
    min.segment.length = 0, segment.color = "grey55", segment.size = 0.28,
    show.legend = FALSE
  ) +
  scale_size_continuous(range = c(2.4, 6.2), name = "% pairs r\u00b2 > 0.8") +
  scale_color_brewer(palette = "Dark2", name = "Chr") +
  coord_cartesian(xlim = c(160, 820), ylim = c(0.05, 0.305)) +
  labs(x = "Genomic Window Span (kb; M = 200 common SNPs)", y = "Mean Pairwise r\u00b2",
       title = "20 Real 1000G EUR cis-LD Blocks Used in Benchmark") +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "right")

figS1 <- (pS1a | pS1b) / pS1c +
  plot_layout(heights = c(1.55, 0.90)) +
  plot_annotation(tag_levels = "a") &
  tag_theme
save_arial(figS1, "Supplementary_Figure_S1_ld_benchmark_detail", dir = FIG_DIR, width = 12.6, height = 10.8)

# ==============================================================================
# FIGURE S2: 21 Confirmed Loci MR Forest Plot + 2-Column Readable 144-Locus Audit
# ==============================================================================
cat("[Fig S2] Building Supplementary_Figure_S2_full144_and_mr_forest...\n")

# Panel a: Natural numeric chromosome order!
conf21 <- res144[cjci_cons_causal == 1]
conf21[, ci_lo := mr_b - 1.96 * mr_se]
conf21[, ci_hi := mr_b + 1.96 * mr_se]
conf21[, chr_num := as.integer(sub("^chr([0-9]+)_.*", "\\1", locus_id))]
conf21[, cell_short := gsub("\\.\\.\\.", "/", gsub("\\.neurons", "", gsub("\\.cells", "", cell_type)))]
setorder(conf21, chr_num, locus_id, -CPP_cons)
conf21[, uid := sprintf("C%02d", seq_len(.N))]
conf21[, uid := factor(uid, levels = rev(uid))]
conf21[, pm_lbl := sprintf('italic("%s")*" (%s, %s) [%s]"',
                           gene_sym, cell_short, clean_pheno(phenotype), locus_id)]
y_lab_S2a <- setNames(parse(text = conf21$pm_lbl), conf21$uid)
conf21[, dir := factor(ifelse(mr_b >= 0, "Positive (Risk-Increasing)", "Negative (Protective)"),
                       levels = c("Negative (Protective)", "Positive (Risk-Increasing)"))]

pS2a <- ggplot(conf21, aes(x = mr_b, y = uid, color = dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.5) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.25, linewidth = 0.70, orientation = "y") +
  geom_point(size = 2.7) +
  geom_text(aes(x = ifelse(mr_b >= 0, ci_hi + 0.035, ci_lo - 0.035),
                hjust = ifelse(mr_b >= 0, 0, 1),
                label = sprintf("%+.2f", mr_b)),
            size = 2.55, fontface = "bold", color = "#1A202C") +
  scale_y_discrete(labels = y_lab_S2a) +
  scale_color_manual(values = c("Negative (Protective)" = C[["dir_neg"]],
                                "Positive (Risk-Increasing)" = C[["dir_pos"]]),
                     name = "MR Direction") +
  coord_cartesian(xlim = c(-1.38, 1.08)) +
  labs(x = expression("MR Causal Effect Estimate " * hat(beta)[MR] * " (95% CI)"), y = NULL,
       title = "21 Confirmed Loci (Ordered by Chr)") +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7.8))

# Panel b: Split 144 loci into 2 readable columns (Glial 78 vs Neuronal/Immune/Vascular 66)!
dt144 <- copy(res144)
dt144[, cell_strip := fcase(
  cell_type == "Oligodendrocytes",   "Oligodendrocytes (48)",
  cell_type == "Astrocytes",         "Astrocytes (17)",
  cell_type == "OPCs...COPs",        "OPCs/COPs (13)",
  cell_type == "Excitatory.neurons", "Excitatory neurons (41)",
  cell_type == "Microglia",          "Microglia (12)",
  cell_type == "Inhibitory.neurons", "Inhibitory neurons (11)",
  cell_type == "Endothelial.cells",  "Endothelial (2)"
)]
dt144[, status_cat := fifelse(
  cjci_cons_causal == 1, "Dual Confirmed (CPP > 0.50)",
  fifelse(CPP_cons >= 0.20, "Tier-2 Suggestive (0.20\u20130.50)",
          fifelse(PP.H3 > 0.75, "Rejected H3 Confounded", "Rejected Null"))
)]
dt144[, status_cat := factor(status_cat, levels = c(
  "Dual Confirmed (CPP > 0.50)", "Tier-2 Suggestive (0.20\u20130.50)",
  "Rejected H3 Confounded", "Rejected Null"
))]
dt144[, pm_lbl := sprintf('italic("%s")*" (%s)"', gene_sym, clean_pheno(phenotype))]

status_cols_S2 <- c(
  "Dual Confirmed (CPP > 0.50)"     = "#E64B35",
  "Tier-2 Suggestive (0.20\u20130.50)" = "#F28E2B",
  "Rejected H3 Confounded"          = "#9E6B99",
  "Rejected Null"                   = "#8491B4"
)

build_lollipop_col <- function(sub_dt, strip_levels, title_txt) {
  sub_dt <- copy(sub_dt)
  sub_dt[, cell_strip := factor(cell_strip, levels = strip_levels)]
  setorder(sub_dt, cell_strip, CPP_cons)
  sub_dt[, uid := factor(sprintf("U%03d", seq_len(.N)), levels = sprintf("U%03d", seq_len(.N)))]
  y_labs <- setNames(parse(text = sub_dt$pm_lbl), sub_dt$uid)

  ggplot(sub_dt, aes(x = CPP_cons, y = uid, color = status_cat)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "#E64B35", linewidth = 0.45) +
    geom_segment(aes(x = 0, xend = CPP_cons, yend = uid), linewidth = 0.42, alpha = 0.88) +
    geom_point(size = 1.75) +
    facet_grid(cell_strip ~ ., scales = "free_y", space = "free_y") +
    scale_y_discrete(labels = y_labs) +
    scale_x_continuous(limits = c(0, 1.03), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
    scale_color_manual(values = status_cols_S2, name = NULL, drop = FALSE) +
    labs(x = "cJCI Causal Posterior Probability (CPP)", y = NULL, title = title_txt) +
    bib_theme(base_size = 9.0) +
    theme(
      legend.position = "bottom",
      axis.text.y = element_text(size = 6.9),
      strip.text.y = element_text(angle = 0, size = 7.6, face = "bold"),
      panel.spacing.y = unit(0.28, "lines")
    )
}

glia_lvls <- c("Oligodendrocytes (48)", "Astrocytes (17)", "OPCs/COPs (13)")
other_lvls <- c("Excitatory neurons (41)", "Microglia (12)", "Inhibitory neurons (11)", "Endothelial (2)")

pS2b <- build_lollipop_col(dt144[cell_strip %in% glia_lvls], glia_lvls,
                           "Complete Audit: Glial Lineages (78 Loci)")
pS2c <- build_lollipop_col(dt144[cell_strip %in% other_lvls], other_lvls,
                           "Complete Audit: Neuronal, Microglial & Vascular (66 Loci)")

figS2 <- (pS2a | pS2b | pS2c) +
  plot_layout(widths = c(1.08, 1.0, 1.0), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  tag_theme &
  theme(legend.position = "bottom")
save_arial(figS2, "Supplementary_Figure_S2_full144_and_mr_forest", dir = FIG_DIR, width = 16.5, height = 13.5)

# ==============================================================================
# FIGURE S3: 4-Cohort scRNA-seq Expression Specificity (15 Core Genes + Yanai tau)
# ==============================================================================
cat("[Fig S3] Building Supplementary_Figure_S3_scrna_validation...\n")

sc_by  <- fread(file.path(P1_DATA, "scrna_all71_by_dataset.csv"))
sc_sum <- fread(file.path(P1_DATA, "scrna_all71_summary.csv"))
tps_c  <- fread(file.path(P1_OUT, "glioma_tps_confirmed_targets.csv"))

key15_meta <- data.table(
  gene = c("EGFR",
           "GALNT6", "SLC4A8",
           "SLC16A8", "PICK1", "POLR2F", "BAIAP2L2", "AL022322.1", "TPTEP2-CSNK1E",
           "JAK1", "GAL3ST2", "CCDC88B", "HMBOX1",
           "TGFA", "HSD17B13"),
  grp = c("chr7_L3",
          "chr12_L3*", "chr12_L3*",
          "chr22_L1*", "chr22_L1*", "chr22_L1*", "chr22_L1", "chr22_L1*", "chr22_L1*",
          "chr1_L1", "chr2_L4", "chr11_L4", "chr8_L1",
          "Tier-2 Boundary", "Tier-2 Suggestive")
)
key15_meta[, uid := sprintf("G%02d", seq_len(.N))]
key15_meta[, uid := factor(uid, levels = rev(uid))]
key15_meta[, pm_lbl := sprintf('italic("%s")*"  [%s]"', gene, grp)]
y_lab_S3 <- setNames(parse(text = key15_meta$pm_lbl), key15_meta$uid)

# Exact cohort names matching Section 2.1 & Supplementary Table S4a!
ds_map <- c(
  "GBM_GSE131928" = "GBM\n(GSE131928)",
  "LGG_GSE89567"  = "IDH-mut LGG\n(GSE89567)",
  "LGG_GSE141982" = "Glioma Atlas\n(GSE141982)",
  "LGG_GSE117891" = "Multiregional\n(GSE117891)"
)
grid15 <- CJ(gene = key15_meta$gene, dataset = names(ds_map))
grid15 <- merge(grid15, key15_meta, by = "gene", all.x = TRUE)
grid15 <- merge(grid15, sc_by[, .(gene, dataset, target_cell, target_fc, target_wilcox_fdr)],
                by = c("gene", "dataset"), all.x = TRUE)
grid15[, ds_lbl := factor(ds_map[dataset], levels = unname(ds_map))]
grid15[, detected := is.finite(target_fc) & target_fc > 0]
grid15[, log2fc := ifelse(detected, log2(pmax(target_fc, 0.1)), NA_real_)]
grid15[, abs_log2fc := pmin(abs(log2fc), 4.5)]
grid15[, dir_sig := fifelse(
  !detected, "Not Detected",
  fifelse(target_fc > 1 & is.finite(target_wilcox_fdr) & target_wilcox_fdr < 0.05, "Sig. Enriched (FDR < 0.05)",
          fifelse(target_fc >= 1, "Up (NS)", "Down / Depleted"))
)]
grid15[, dir_sig := factor(dir_sig, levels = c(
  "Sig. Enriched (FDR < 0.05)", "Up (NS)", "Down / Depleted", "Not Detected"
))]
grid15[, fc_txt := ifelse(
  !detected, "ND",
  sprintf("%.1f\u00d7%s", target_fc, ifelse(is.finite(target_wilcox_fdr) & target_wilcox_fdr < 0.05 & target_fc > 1, "*", ""))
)]

pS3a <- ggplot(grid15, aes(x = ds_lbl, y = uid)) +
  geom_point(data = grid15[detected == TRUE],
             aes(size = abs_log2fc, fill = dir_sig),
             shape = 21, color = "#1A202C", stroke = 0.45, alpha = 0.92) +
  geom_point(data = grid15[detected == FALSE],
             shape = 4, size = 2.3, color = "grey65") +
  geom_text(aes(label = fc_txt), nudge_y = 0.42, size = 2.45,
            fontface = ifelse(grid15$dir_sig == "Sig. Enriched (FDR < 0.05)", "bold", "plain"),
            color = ifelse(grid15$detected, "#1A202C", "grey55")) +
  scale_y_discrete(limits = levels(key15_meta$uid), labels = y_lab_S3, drop = FALSE) +
  scale_fill_manual(values = c(
    "Sig. Enriched (FDR < 0.05)" = "#E64B35",
    "Up (NS)"                    = C[["dir_pos"]],
    "Down / Depleted"            = C[["dir_neg"]],
    "Not Detected"               = "grey85"
  ), name = NULL) +
  scale_size_continuous(range = c(2.4, 7.5), name = expression("|"*log[2]*"(FC)|")) +
  guides(fill = guide_legend(override.aes = list(size = 3.2))) +
  labs(x = NULL, y = NULL,
       title = "Target-Cell Enrichment Across 4 Glioma scRNA-seq Cohorts (* Wilcoxon FDR < 0.05)") +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 8.4))

# Panel b: Explicit compound legend condition so GAL3ST2 (0.83, 1/4) is 100% self-explanatory!
tau_dt <- merge(key15_meta, sc_sum[, .(gene, mean_tau, n_datasets_target_sig_up, n_datasets_detected)],
                by = "gene", all.x = TRUE)
tau_dt[is.na(mean_tau), mean_tau := 0]
tau_dt[is.na(n_datasets_target_sig_up), n_datasets_target_sig_up := 0L]
tau_dt[is.na(n_datasets_detected), n_datasets_detected := 0L]
tau_dt[, bar_col := factor(
  ifelse(mean_tau >= 0.70 & n_datasets_target_sig_up >= 3,
         "High & Replicated (\u03c4\u0304 \u2265 0.70, \u22653/4 cohorts)",
         "Other / Low Replication"),
  levels = c("High & Replicated (\u03c4\u0304 \u2265 0.70, \u22653/4 cohorts)", "Other / Low Replication")
)]

pS3b <- ggplot(tau_dt, aes(x = mean_tau, y = uid, fill = bar_col)) +
  geom_col(width = 0.68, color = "#1A202C", linewidth = 0.25) +
  geom_text(aes(x = mean_tau + 0.025,
                label = sprintf("%.2f (%d/4)", mean_tau, n_datasets_target_sig_up)),
            hjust = 0, size = 2.6, fontface = "bold", color = "#1A202C") +
  scale_y_discrete(limits = levels(key15_meta$uid), drop = FALSE) +
  scale_fill_manual(values = c(
    "High & Replicated (\u03c4\u0304 \u2265 0.70, \u22653/4 cohorts)" = "#E64B35",
    "Other / Low Replication"                                    = "#8491B4"
  ), name = NULL) +
  guides(fill = guide_legend(ncol = 1)) +
  scale_x_continuous(limits = c(0, 1.28), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  labs(x = expression("Mean Yanai Specificity " * bar(tau) * " (Sig. Cohorts)"), y = NULL,
       title = "Cell-Type Specificity Index") +
  bib_theme(base_size = 9.5) +
  theme(
    legend.position = "bottom",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(5.5, 8, 5.5, 14)
  )

figS3 <- (pS3a | pS3b) +
  plot_layout(widths = c(1.62, 0.90)) +
  plot_annotation(tag_levels = "a") &
  tag_theme
save_arial(figS3, "Supplementary_Figure_S3_scrna_validation", dir = FIG_DIR, width = 12.8, height = 8.4)

# ==============================================================================
# FIGURE S4: Full-Network GBM CellChat Scan (93 Pathways) & EGFR Axis Dissection
# ==============================================================================
cat("[Fig S4] Building Supplementary_Figure_S4_cellchat_network...\n")

cc_cent <- fread(file.path(P1_DATA, "cellchat_centrality_all71.csv"))
cc_pair <- fread(file.path(P1_DATA, "cellchat_all_sig_pairs_GBM.csv"))
tps_all <- fread(file.path(P1_OUT, "glioma_tps_all71_genes.csv"))

cc_in <- merge(cc_cent[in_cellchat_db == TRUE],
               tps_all[, .(gene, cpp_cons_max, cpp_ext_max, cons_confirmed)],
               by = "gene", all.x = TRUE)
cc_in[, gate_status := factor(
  ifelse(cons_confirmed == 1, "Causal Confirmed (Passes Gate)",
         ifelse(cpp_ext_max > 0.5, "Boundary (Extended Only)",
                "Non-Causal (Filtered by Gate)")),
  levels = c("Causal Confirmed (Passes Gate)", "Boundary (Extended Only)", "Non-Causal (Filtered by Gate)")
)]
cc_in[, lbl_pm := sprintf('bolditalic("%s")*bold(" (%s; %d pairs)")',
                          gene, ifelse(pathways == "", "inactive", pathways), n_sig_pairs)]

# Explicit clean non-overlapping positions so TGFA stays strictly left of x = 0.50!
cc_in[, nx := fifelse(gene == "TGFA", -0.22,
              fifelse(gene == "EGFR", -0.10,
              fifelse(gene == "WNT7A", 0.14, 0.08)))]
cc_in[, ny := fifelse(gene == "TGFA", 2.0,
              fifelse(gene == "EGFR", -1.4,
              fifelse(gene == "WNT7A", 0.3, 0.4)))]

pS4a <- ggplot(cc_in, aes(x = cpp_cons_max, y = n_sig_pairs, color = gate_status)) +
  annotate("rect", xmin = 0.5, xmax = 1.06, ymin = -1.5, ymax = 18.8,
           fill = "#E64B35", alpha = 0.06) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "#E64B35", linewidth = 0.6) +
  annotate("text", x = 0.52, y = 18.2, label = "Causal Gate (CPP = 0.50)",
           hjust = 0, vjust = 1, size = 2.6, color = "#E64B35", fontface = "italic") +
  geom_point(size = 4.3, alpha = 0.92) +
  geom_text_repel(
    aes(label = lbl_pm), parse = TRUE, size = 2.8,
    nudge_x = cc_in$nx, nudge_y = cc_in$ny,
    seed = 42, force = 4, box.padding = 0.45, point.padding = 0.35,
    min.segment.length = 0.1, segment.color = "grey55", segment.size = 0.30,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "Causal Confirmed (Passes Gate)" = "#E64B35",
    "Boundary (Extended Only)"       = "#9E6B99",
    "Non-Causal (Filtered by Gate)"  = "#8491B4"
  ), name = NULL) +
  coord_cartesian(xlim = c(-0.05, 1.08), ylim = c(-1.5, 18.8)) +
  labs(x = "cJCI Max Causal Posterior Probability (CPP)",
       y = "Active Significant Pairs in GBM CellChat (93 Pathways)",
       title = "Full-Network Scan of All 71 Genes (5 in CellChatDB)") +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "bottom")

# Panel b: ZERO bubble overlap via explicit deterministic x-offsets + clean heterodimer notation!
egfr_pairs <- cc_pair[grepl("EGFR", receptor) | grepl("EGFR", ligand)]
egfr_pairs[, source_clean := ifelse(source == "Oligodendro", "Oligodendrocyte", as.character(source))]
egfr_pairs[, source_clean := factor(source_clean, levels = c("Astrocyte", "Macrophage", "Oligodendrocyte", "OPC"))]
egfr_pairs[, target := factor(target, levels = c("Astrocyte", "Malignant", "OPC"))]
egfr_pairs[, pair_lbl := fcase(
  interaction_name == "EPGN_EGFR",        "EPGN \u2192 EGFR",
  interaction_name == "HBEGF_EGFR",       "HBEGF \u2192 EGFR",
  interaction_name == "HBEGF_EGFR_ERBB2", "HBEGF \u2192 (EGFR + ERBB2)",
  default = gsub("_", " \u2192 ", interaction_name)
)]
egfr_pairs[, pair_lbl := factor(pair_lbl, levels = c(
  "EPGN \u2192 EGFR", "HBEGF \u2192 EGFR", "HBEGF \u2192 (EGFR + ERBB2)"
))]

# Compute exact clean numeric x positions: when 2 pairs share (source, target), offset by -0.22 / +0.22!
egfr_pairs[, x_base := as.numeric(source_clean)]
egfr_pairs[, n_cell := .N, by = .(source_clean, target)]
egfr_pairs[, idx_cell := seq_len(.N), by = .(source_clean, target)]
egfr_pairs[, x_pos := ifelse(n_cell == 1, x_base, x_base + ifelse(idx_cell == 1, -0.22, +0.22))]

pS4b <- ggplot(egfr_pairs, aes(x = x_pos, y = target, color = pair_lbl, size = prob)) +
  geom_point(alpha = 0.92) +
  scale_x_continuous(breaks = 1:4, labels = levels(egfr_pairs$source_clean), limits = c(0.55, 4.45)) +
  scale_color_manual(values = c(
    "EPGN \u2192 EGFR"              = "#0072B2",
    "HBEGF \u2192 EGFR"             = "#009E73",
    "HBEGF \u2192 (EGFR + ERBB2)"   = "#E69F00"
  ), name = "Ligand \u2192 Receptor") +
  scale_size_continuous(range = c(2.8, 8.8), trans = "log10",
                        breaks = c(1e-11, 1e-9, 1e-7),
                        labels = c("1e-11", "1e-9", "1e-7"),
                        name = "CellChat Prob.\n(log10 scale)") +
  guides(color = guide_legend(override.aes = list(size = 3.6))) +
  labs(x = "Signal Source Cell Type", y = "Signal Target Cell Type",
       title = sprintf("EGFR Axis Communication Strength (%d Significant GBM Pairs)", nrow(egfr_pairs))) +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "right", axis.text.x = element_text(angle = 18, hjust = 1))

figS4 <- (pS4a | pS4b) +
  plot_layout(widths = c(1.02, 1.18)) +
  plot_annotation(tag_levels = "a") &
  tag_theme
save_arial(figS4, "Supplementary_Figure_S4_cellchat_network", dir = FIG_DIR, width = 12.8, height = 6.0)

# ==============================================================================
# FIGURE S5: OpenTargets v4 Multi-Modal Druggability & Translational Quadrant
# ==============================================================================
cat("[Fig S5] Building Supplementary_Figure_S5_druggability...\n")

ot71 <- fread(file.path(P1_DATA, "druggability_opentargets_all71.csv"))
focus_genes <- c("EGFR", "GALNT6", "SLC16A8", "JAK1", "PICK1", "SLC4A8",
                 "POLR2F", "BAIAP2L2", "GAL3ST2", "AL022322.1",
                 "TPTEP2-CSNK1E", "CCDC88B", "HMBOX1", "TGFA", "HSD17B13")

f_tps <- tps_all[gene %in% focus_genes]
tps_c_map <- setNames(tps_c$TPS, tps_c$gene)
f_tps[, tps_plot := ifelse(gene %in% names(tps_c_map), tps_c_map[gene], TPS)]
f_tps[, y_plot := drugg_score_tiered]
# Tiny deterministic vertical offset solely for coincident (0.388/0.389, 0.0) pair so BOTH points are visible!
f_tps[gene == "AL022322.1",    y_plot := +0.015]
f_tps[gene == "TPTEP2-CSNK1E", y_plot := -0.015]

f_tps[, tier := fifelse(
  cons_confirmed == 1 & drugg_score_tiered >= 0.80, "Confirmed + Clinical Drug",
  fifelse(cons_confirmed == 1 & drugg_score_tiered > 0, "Confirmed + Struct./Surface",
          fifelse(cons_confirmed == 1, "Confirmed (Emerging Modality)",
                  "Tier-2 Boundary / Suggestive"))
)]
f_tps[, tier := factor(tier, levels = c(
  "Confirmed + Clinical Drug", "Confirmed + Struct./Surface",
  "Confirmed (Emerging Modality)", "Tier-2 Boundary / Suggestive"
))]
f_tps[, lbl_pm := ifelse(
  clinical_drug_count == 1,
  sprintf('bolditalic("%s")*bold(" (1 drug)")', gene),
  ifelse(clinical_drug_count > 1,
         sprintf('bolditalic("%s")*bold(" (%d drugs)")', gene, clinical_drug_count),
         sprintf('bolditalic("%s")', gene))
)]

# Deterministic label nudges so ZERO labels cross x = 0.50 or y = 0.50 dashed lines!
f_tps[, nx := fcase(
  gene == "TGFA",          -0.08,
  gene == "POLR2F",         0.06,
  gene == "BAIAP2L2",      -0.06,
  gene == "HSD17B13",       0.04,
  gene == "SLC16A8",       -0.04,
  gene == "GALNT6",         0.04,
  gene == "AL022322.1",     0.06,
  gene == "TPTEP2-CSNK1E", -0.04,
  default = 0
)]
f_tps[, ny := fcase(
  gene == "TGFA",           0.07,
  gene == "POLR2F",        -0.05,
  gene == "BAIAP2L2",      -0.07,
  gene == "HSD17B13",      -0.08,
  gene == "SLC16A8",        0.07,
  gene == "GALNT6",        -0.07,
  gene == "AL022322.1",     0.07,
  gene == "TPTEP2-CSNK1E", -0.06,
  gene == "EGFR",          -0.07,
  gene == "JAK1",          -0.07,
  default = 0
)]

pS5a <- ggplot(f_tps, aes(x = tps_plot, y = y_plot, color = tier, shape = tier)) +
  # Strictly aligned Immediate Repurposing Zone (x >= 0.50, y >= 0.70) + dashed boundary extension for TGFA
  annotate("rect", xmin = 0.50, xmax = 0.85, ymin = 0.70, ymax = 1.07,
           fill = "#E64B35", alpha = 0.07) +
  annotate("rect", xmin = 0.39, xmax = 0.50, ymin = 0.70, ymax = 1.07,
           fill = "#9E6B99", alpha = 0.05) +
  annotate("text", x = 0.84, y = 0.72, hjust = 1, vjust = 0,
           label = "Immediate Repurposing Zone", size = 2.75, fontface = "bold", color = "#E64B35") +
  geom_vline(xintercept = 0.50, linetype = "dashed", color = "grey45", linewidth = 0.45) +
  geom_hline(yintercept = 0.50, linetype = "dashed", color = "grey45", linewidth = 0.45) +
  geom_point(size = 3.5, alpha = 0.92) +
  geom_text_repel(
    aes(label = lbl_pm), parse = TRUE, size = 2.65,
    nudge_x = f_tps$nx, nudge_y = f_tps$ny,
    seed = 2026, max.overlaps = 30, force = 6, box.padding = 0.42, point.padding = 0.32,
    min.segment.length = 0, segment.color = "grey55", segment.size = 0.28,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "Confirmed + Clinical Drug"     = "#E64B35",
    "Confirmed + Struct./Surface"   = "#3C5488",
    "Confirmed (Emerging Modality)" = "#8491B4",
    "Tier-2 Boundary / Suggestive"  = "#9E6B99"
  ), name = NULL) +
  scale_shape_manual(values = c(16, 16, 16, 17), name = NULL) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  coord_cartesian(xlim = c(0.17, 0.87), ylim = c(-0.09, 1.09)) +
  labs(x = "Target Prioritization Score (TPS)", y = "OpenTargets v4 Broad-Spectrum Druggability",
       title = "Translational Actionability Quadrant (13 Confirmed + 2 Tier-2)") +
  bib_theme(base_size = 9.5) +
  theme(legend.position = "bottom")

# Panel b: 7-Modality OpenTargets v4 Tractability Matrix (italic genes + clean legend borders!)
ot_sub <- merge(
  data.table(gene = focus_genes, ord = seq_along(focus_genes)),
  ot71[, .(gene, tract_approved, tract_adv_clinical, tract_sm_struct_ligand,
           tract_sm_pocket, tract_sm_family, tract_ab_accessible, tract_pr_supported,
           clinical_drug_count)],
  by = "gene", all.x = TRUE
)
setorder(ot_sub, ord)
ot_sub[, uid := sprintf("O%02d", ord)]
ot_sub[, uid := factor(uid, levels = rev(uid))]
ot_sub[, pm_lbl := ifelse(clinical_drug_count > 0,
                          sprintf('italic("%s")*" (%d)"', gene, clinical_drug_count),
                          sprintf('italic("%s")', gene))]
y_lab_S5b <- setNames(parse(text = ot_sub$pm_lbl), ot_sub$uid)

mat_long <- ot_sub %>%
  transmute(
    uid,
    `Approved\nDrug`       = as.logical(tract_approved),
    `Advanced\nClinical`   = as.logical(tract_adv_clinical),
    `SM Ligand\nStructure` = as.logical(tract_sm_struct_ligand),
    `SM High-Q\nPocket`    = as.logical(tract_sm_pocket),
    `SM Drugg.\nFamily`    = as.logical(tract_sm_family),
    `AB Surface\nAccess.`  = as.logical(tract_ab_accessible),
    `PROTAC\nEvidence`     = as.logical(tract_pr_supported)
  ) %>%
  pivot_longer(cols = -uid, names_to = "modality", values_to = "flag") %>%
  mutate(
    modality = factor(modality, levels = c(
      "Approved\nDrug", "Advanced\nClinical", "SM Ligand\nStructure",
      "SM High-Q\nPocket", "SM Drugg.\nFamily", "AB Surface\nAccess.", "PROTAC\nEvidence"
    )),
    flag_lbl = factor(ifelse(flag, "Supported", "Not Reported"), levels = c("Supported", "Not Reported"))
  )

pS5b <- ggplot(mat_long, aes(x = modality, y = uid, fill = flag_lbl)) +
  geom_tile(color = "white", linewidth = 0.85) +
  scale_y_discrete(labels = y_lab_S5b) +
  scale_fill_manual(values = c("Supported" = "#E64B35", "Not Reported" = "grey91"), name = NULL) +
  guides(fill = guide_legend(override.aes = list(color = "#64748B", linewidth = 0.4))) +
  labs(x = NULL, y = NULL,
       title = "OpenTargets v4 Multi-Modal Tractability Profile (Clinical Drug Count)") +
  bib_theme(base_size = 9.2) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = 7.7, lineheight = 0.95),
    axis.text.y = element_text(size = 8.4),
    panel.grid = element_blank()
  )

figS5 <- (pS5a | pS5b) +
  plot_layout(widths = c(1.08, 1.12)) +
  plot_annotation(tag_levels = "a") &
  tag_theme
save_arial(figS5, "Supplementary_Figure_S5_druggability", dir = FIG_DIR, width = 13.8, height = 7.0)

cat("\n[Supp Figures] All 5 supplementary figures (Figs. S1-S5) exported successfully.\n")
