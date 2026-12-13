#!/usr/bin/env Rscript
# Extract four-cohort glioma scRNA-seq cell-type enrichment (with Yanai tau specificity)
# and full-network GBM CellChat communication centrality across all 71 candidate genes.
# Requires CJCI_EXTERNAL_DATA_DIR containing processed Seurat & CellChat .rds cohorts.
suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(data.table)
  library(Matrix)
})

find_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
    cand <- normalizePath(file.path(script_dir, "..", ".."))
    if (dir.exists(file.path(cand, "results", "scrnaseq"))) return(cand)
  }
  wd <- normalizePath(getwd())
  if (dir.exists(file.path(wd, "results", "scrnaseq"))) return(wd)
  stop("Cannot locate project root")
}

REPO_ROOT <- normalizePath(getwd())
ROOT <- Sys.getenv("CJCI_EXTERNAL_DATA_DIR", unset = REPO_ROOT)
OUT_DIR <- file.path(REPO_ROOT, "outputs", "glioma_application")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# 1. Load all 71 unique candidate genes and their MR-implicated cell types
in144 <- fread(file.path(REPO_ROOT, "data", "glioma", "cjci_input_144.csv"))
in144[, gene_sym := sub("_ENSG.*", "", gene)]
all_genes <- sort(unique(in144$gene_sym))
cat(sprintf("[scRNA/CellChat] Candidate genes: %d\n", length(all_genes)))

# Map Bryois cell types -> Seurat annotation cell_type labels
BRYOIS_TO_SCRNA <- list(
  "Astrocytes"         = c("Astrocyte"),
  "Oligodendrocytes"   = c("Oligodendro"),
  "OPCs...COPs"        = c("OPC"),
  "Excitatory.neurons" = c("Neuron"),
  "Inhibitory.neurons" = c("Neuron"),
  "Microglia"          = c("Microglia"),
  "Endothelial.cells"  = c("Endothelial"),
  "Pericytes"          = c("Endothelial")
)

# For each gene, determine its primary MR-implicated cell type(s) (and strongest MR cell type)
in144[, absz := abs(mr_b / mr_se)]
gene_primary_ct <- in144[order(-absz), .(
  primary_bryois_cell = cell_type[1],
  all_bryois_cells = paste(unique(cell_type), collapse = ";")
), by = gene_sym]

# Helper: Yanai et al. (2005) tissue/cell-type specificity index tau in [0, 1]
compute_tau <- function(means_vec) {
  means_vec <- as.numeric(means_vec)
  means_vec[!is.finite(means_vec) | means_vec < 0] <- 0
  k <- length(means_vec)
  mx <- max(means_vec)
  if (k <= 1 || mx <= 0) return(0.0)
  sum(1 - means_vec / mx) / (k - 1)
}

# ==============================================================================
# PART A: Full 71-gene scRNA-seq Expression Profiling across 4 Glioma Cohorts
# ==============================================================================
COHORTS <- list(
  GBM_GSE131928 = file.path(ROOT, "results", "scrnaseq", "GBM_GSE131928_seurat.rds"),
  LGG_GSE89567  = file.path(ROOT, "results", "scrnaseq", "LGG_GSE89567_seurat.rds"),
  LGG_GSE141982 = file.path(ROOT, "results", "scrnaseq", "LGG_GSE141982_seurat.rds"),
  LGG_GSE117891 = file.path(ROOT, "results", "scrnaseq", "LGG_GSE117891_seurat.rds")
)

cohort_rows <- list()

for (cname in names(COHORTS)) {
  rds_path <- COHORTS[[cname]]
  cat(sprintf("\n[Step03-scRNA] Loading %s (%s)...\n", cname, basename(rds_path)))
  t0 <- proc.time()[3]
  obj <- readRDS(rds_path)
  expr_mat <- GetAssayData(obj, assay = "RNA", layer = "data")
  ct_vec <- as.character(obj$cell_type)
  cts <- sort(unique(ct_vec))
  cat(sprintf("  Cells=%d, Features=%d, Cell types (%d): %s (loaded %.1fs)\n",
              ncol(obj), nrow(expr_mat), length(cts), paste(cts, collapse = ", "),
              proc.time()[3] - t0))

  present_genes <- intersect(all_genes, rownames(expr_mat))
  cat(sprintf("  Matched %d / %d candidate genes\n", length(present_genes), length(all_genes)))

  # Precompute per-cell-type index lists
  ct_idx <- lapply(cts, function(x) which(ct_vec == x))
  names(ct_idx) <- cts

  # Extract only the matched genes as dense matrix (<=71 rows x <=25k cols -> tiny!)
  sub_mat <- as.matrix(expr_mat[present_genes, , drop = FALSE])

  # Compute mean expression & pct positive per cell type for all matched genes
  mean_by_ct <- sapply(cts, function(x) rowMeans(sub_mat[, ct_idx[[x]], drop = FALSE]))
  pct_by_ct  <- sapply(cts, function(x) rowMeans(sub_mat[, ct_idx[[x]], drop = FALSE] > 0))
  if (length(present_genes) == 1) {
    mean_by_ct <- matrix(mean_by_ct, nrow = 1, dimnames = list(present_genes, cts))
    pct_by_ct  <- matrix(pct_by_ct,  nrow = 1, dimnames = list(present_genes, cts))
  }

  for (g in present_genes) {
    v <- sub_mat[g, ]
    m_vec <- mean_by_ct[g, ]
    p_vec <- pct_by_ct[g, ]
    tau_val <- compute_tau(m_vec)

    # Best cell type overall in this cohort (by mean expression)
    best_ct <- cts[which.max(m_vec)]
    in_best <- (ct_vec == best_ct)
    mean_best <- mean(v[in_best])
    mean_best_other <- mean(v[!in_best])
    fc_best <- if (mean_best_other > 0) mean_best / mean_best_other else if (mean_best > 0) Inf else 1.0
    w_best <- tryCatch(wilcox.test(v[in_best], v[!in_best])$p.value, error = function(e) NA_real_)

    # MR-implicated cell type(s) for this gene
    b_cells <- strsplit(gene_primary_ct[gene_sym == g]$all_bryois_cells[1], ";")[[1]]
    mapped_cts <- unique(unlist(BRYOIS_TO_SCRNA[b_cells]))
    mapped_cts <- intersect(mapped_cts, cts)

    # Evaluate primary mapped cell type (or best among implicated cell types in this cohort)
    if (length(mapped_cts) > 0) {
      # Pick the implicated cell type with highest mean expression if multi-cell
      t_ct <- mapped_cts[which.max(m_vec[mapped_cts])]
      in_t <- (ct_vec == t_ct)
      mean_t <- mean(v[in_t])
      mean_o <- mean(v[!in_t])
      pct_t  <- mean(v[in_t] > 0)
      pct_o  <- mean(v[!in_t] > 0)
      fc_t   <- if (mean_o > 0) mean_t / mean_o else if (mean_t > 0) Inf else 1.0
      w_p    <- tryCatch(wilcox.test(v[in_t], v[!in_t])$p.value, error = function(e) NA_real_)
      # Corrected Fisher 2x2 table: (target pos, target neg) vs (other pos, other neg)
      a11 <- sum(v[in_t] > 0);  a12 <- sum(in_t) - a11
      a21 <- sum(v[!in_t] > 0); a22 <- sum(!in_t) - a21
      f_p <- tryCatch(fisher.test(matrix(c(a11, a21, a12, a22), nrow = 2))$p.value, error = function(e) NA_real_)
    } else {
      t_ct <- NA_character_; mean_t <- NA_real_; mean_o <- NA_real_
      pct_t <- NA_real_; pct_o <- NA_real_; fc_t <- NA_real_
      w_p <- NA_real_; f_p <- NA_real_
    }

    cohort_rows[[length(cohort_rows) + 1L]] <- data.table(
      dataset = cname,
      gene = g,
      target_cell = t_ct,
      mean_target = mean_t,
      mean_other = mean_o,
      target_fc = fc_t,
      pct_target = pct_t,
      pct_other = pct_o,
      target_wilcox_p = w_p,
      target_fisher_p = f_p,
      best_cell = best_ct,
      mean_best = mean_best,
      mean_best_other = mean_best_other,
      best_fc = fc_best,
      best_wilcox_p = w_best,
      tau_specificity = tau_val,
      n_celltypes_in_cohort = length(cts),
      mean_global = mean(v),
      pct_global = mean(v > 0)
    )
  }

  rm(obj, expr_mat, sub_mat); gc(verbose = FALSE)
}

sc_by_ds <- rbindlist(cohort_rows, use.names = TRUE, fill = TRUE)
sc_by_ds[, target_wilcox_fdr := p.adjust(target_wilcox_p, method = "BH"), by = dataset]
sc_by_ds[, best_wilcox_fdr   := p.adjust(best_wilcox_p,   method = "BH"), by = dataset]

sc_ds_f <- file.path(OUT_DIR, "scrna_all71_by_dataset.csv")
fwrite(sc_by_ds, sc_ds_f)
cat(sprintf("\n[Step03-scRNA] Saved per-dataset expression (%d rows) -> %s\n", nrow(sc_by_ds), sc_ds_f))

# Summarize per gene across all 4 datasets
# Handle Inf FC safely by capping finite FC at 99th percentile or max finite value (e.g. 50)
sc_by_ds[, target_fc_capped := ifelse(is.finite(target_fc), pmin(target_fc, 50),
                                      ifelse(!is.na(target_fc) & target_fc > 0, 50, NA_real_))]
sc_by_ds[, best_fc_capped   := ifelse(is.finite(best_fc), pmin(best_fc, 50),
                                      ifelse(!is.na(best_fc) & best_fc > 0, 50, NA_real_))]

sc_summary <- rbindlist(lapply(all_genes, function(g) {
  sub <- sc_by_ds[gene == g]
  if (nrow(sub) == 0) {
    return(data.table(
      gene = g, n_datasets_detected = 0L, n_datasets_target_tested = 0L,
      n_datasets_target_sig_up = 0L,
      max_target_fc = NA_real_, median_target_fc = NA_real_,
      max_best_fc = NA_real_, mean_tau = 0.0, max_tau = 0.0,
      expr_score_raw_fc = 0.0, expr_score_tau_weighted = 0.0,
      best_dataset = NA_character_, best_cell_overall = NA_character_
    ))
  }
  t_valid <- sub[!is.na(target_fc_capped)]
  # Only count SIGNIFICANT UP-ENRICHMENT (FC > 1 & FDR < 0.05) in MR-implicated cell type
  n_sig_up <- sum(t_valid$target_fc_capped > 1 & t_valid$target_wilcox_fdr < 0.05, na.rm = TRUE)

  max_t_fc <- if (nrow(t_valid) > 0) max(t_valid$target_fc_capped, na.rm = TRUE) else NA_real_
  med_t_fc <- if (nrow(t_valid) > 0) median(t_valid$target_fc_capped, na.rm = TRUE) else NA_real_
  max_b_fc <- max(sub$best_fc_capped, na.rm = TRUE)
  mean_tau <- mean(sub$tau_specificity, na.rm = TRUE)
  max_tau  <- max(sub$tau_specificity, na.rm = TRUE)

  # Use MR-implicated cell type FC when available; fallback to best cell FC ONLY if target cell missing across all 4 cohorts (e.g., Neuron missing in LGG if not present in GBM)
  eff_fc <- if (is.finite(max_t_fc)) max_t_fc else if (is.finite(max_b_fc)) max_b_fc else 1.0
  eff_fc <- max(1.0, eff_fc)

  # Raw log2(FC) vs breadth-penalized log2(FC) * mean_tau (faithfully implementing §4.6!)
  raw_sc <- log2(eff_fc)
  tau_sc <- log2(eff_fc) * mean_tau

  best_row <- sub[which.max(ifelse(is.na(target_fc_capped), best_fc_capped, target_fc_capped))]
  data.table(
    gene = g,
    n_datasets_detected = nrow(sub),
    n_datasets_target_tested = nrow(t_valid),
    n_datasets_target_sig_up = as.integer(n_sig_up),
    max_target_fc = max_t_fc,
    median_target_fc = med_t_fc,
    max_best_fc = max_b_fc,
    mean_tau = mean_tau,
    max_tau = max_tau,
    expr_score_raw_fc = raw_sc,
    expr_score_tau_weighted = tau_sc,
    best_dataset = best_row$dataset[1],
    best_cell_overall = best_row$best_cell[1]
  )
}))

sc_sum_f <- file.path(OUT_DIR, "scrna_all71_summary.csv")
fwrite(sc_summary, sc_sum_f)
cat(sprintf("[Step03-scRNA] Saved 71-gene summary -> %s\n", sc_sum_f))
cat(sprintf("  Detected in >=1 dataset: %d / 71\n", sum(sc_summary$n_datasets_detected > 0)))
cat(sprintf("  Target cell tested in >=1 dataset: %d / 71\n", sum(sc_summary$n_datasets_target_tested > 0)))
cat(sprintf("  Significantly enriched (FC>1, FDR<0.05) in target cell: %d / 71\n",
            sum(sc_summary$n_datasets_target_sig_up > 0)))
print(sc_summary[order(-expr_score_tau_weighted)][1:15,
  .(gene, n_det = n_datasets_detected, n_sig = n_datasets_target_sig_up,
    max_t_fc = round(max_target_fc, 2), tau = round(mean_tau, 3),
    expr_tau = round(expr_score_tau_weighted, 3), best_cell = best_cell_overall)])

# ==============================================================================
# PART B: Full-Network CellChat Communication Centrality (ALL Pathways, GBM)
# ==============================================================================
cc_rds <- file.path(ROOT, "results", "cellchat", "cellchat_GBM_GSE131928.rds")
cat(sprintf("\n[Step03-CellChat] Loading full CellChat object: %s...\n", basename(cc_rds)))
cellchat <- readRDS(cc_rds)
df_net <- as.data.table(subsetCommunication(cellchat, thresh = 0.05))
cat(sprintf("  Total significant L-R interactions across ALL pathways: %d pairs (%d pathways)\n",
            nrow(df_net), uniqueN(df_net$pathway_name)))

cc_all_f <- file.path(OUT_DIR, "cellchat_all_sig_pairs_GBM.csv")
fwrite(df_net, cc_all_f)

# Build symbol-unpacking helper using CellChatDB.human$complex + underscore split
cc_db <- CellChatDB.human
complex_df <- cc_db$complex
complex_map <- list()
if (!is.null(complex_df) && nrow(complex_df) > 0) {
  for (rn in rownames(complex_df)) {
    subunits <- as.character(unlist(complex_df[rn, ]))
    subunits <- subunits[!is.na(subunits) & nzchar(subunits)]
    complex_map[[toupper(rn)]] <- unique(toupper(subunits))
  }
}

unpack_genes <- function(token) {
  tok <- toupper(trimws(as.character(token)))
  out <- c(tok)
  if (tok %in% names(complex_map)) out <- c(out, complex_map[[tok]])
  parts <- unlist(strsplit(tok, "_"))
  out <- c(out, parts)
  for (p in parts) {
    if (p %in% names(complex_map)) out <- c(out, complex_map[[p]])
  }
  unique(out[nzchar(out)])
}

# Pre-unpack every interaction row into ligand gene sets & receptor gene sets
lig_genes_list <- lapply(df_net$ligand, unpack_genes)
rec_genes_list <- lapply(df_net$receptor, unpack_genes)

# Also check which of our 71 genes exist anywhere in CellChatDB.human$interaction
db_all_tokens <- unique(c(
  unlist(lapply(cc_db$interaction$ligand, unpack_genes)),
  unlist(lapply(cc_db$interaction$receptor, unpack_genes))
))

cc_rows <- lapply(all_genes, function(g) {
  gu <- toupper(g)
  in_db <- gu %in% db_all_tokens
  is_lig <- vapply(lig_genes_list, function(s) gu %in% s, logical(1))
  is_rec <- vapply(rec_genes_list, function(s) gu %in% s, logical(1))
  hit <- is_lig | is_rec
  if (!any(hit)) {
    return(data.table(
      gene = g, in_cellchat_db = in_db, role = "none",
      n_sig_pairs = 0L, n_celltype_edges = 0L, n_pathways = 0L,
      pathways = "", total_prob = 0.0, max_prob = 0.0,
      log_strength = 0.0
    ))
  }
  sub_net <- df_net[hit]
  roles <- c()
  if (any(is_lig)) roles <- c(roles, "ligand")
  if (any(is_rec)) roles <- c(roles, "receptor")
  edges <- uniqueN(paste(sub_net$source, sub_net$target, sep = "->"))
  pws <- sort(unique(sub_net$pathway_name))
  tot_p <- sum(sub_net$prob, na.rm = TRUE)
  max_p <- max(sub_net$prob, na.rm = TRUE)
  data.table(
    gene = g,
    in_cellchat_db = in_db,
    role = paste(roles, collapse = "/"),
    n_sig_pairs = nrow(sub_net),
    n_celltype_edges = edges,
    n_pathways = length(pws),
    pathways = paste(pws, collapse = ";"),
    total_prob = tot_p,
    max_prob = max_p,
    log_strength = log1p(nrow(sub_net))
  )
})

cc_summary <- rbindlist(cc_rows)
# Continuous centrality score combining network degree (log1p(n_sig_pairs)) & total probability rank
# Only among active signaling genes (n_sig_pairs > 0)
if (any(cc_summary$n_sig_pairs > 0)) {
  pos_idx <- cc_summary$n_sig_pairs > 0
  # Composite centrality: 0.5 * normalized log1p(n_sig_pairs) + 0.5 * normalized log-prob shift
  deg_norm <- cc_summary$log_strength / max(cc_summary$log_strength)
  min_p <- min(cc_summary$total_prob[pos_idx])
  logp_shift <- ifelse(pos_idx, log10(cc_summary$total_prob / min_p) + 1.0, 0.0)
  prob_norm <- if (max(logp_shift) > 0) logp_shift / max(logp_shift) else 0.0
  cc_summary[, comm_centrality_norm := 0.5 * deg_norm + 0.5 * prob_norm]
} else {
  cc_summary[, comm_centrality_norm := 0.0]
}

cc_sum_f <- file.path(OUT_DIR, "cellchat_centrality_all71.csv")
fwrite(cc_summary, cc_sum_f)
cat(sprintf("[Step03-CellChat] Saved 71-gene CellChat centrality -> %s\n", cc_sum_f))
cat(sprintf("  In CellChatDB: %d / 71 | Active in GBM network: %d / 71\n",
            sum(cc_summary$in_cellchat_db), sum(cc_summary$n_sig_pairs > 0)))
print(cc_summary[in_cellchat_db == TRUE | n_sig_pairs > 0][order(-comm_centrality_norm)])
cat("\n[scRNA/CellChat] DONE.\n")
