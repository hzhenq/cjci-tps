#!/usr/bin/env Rscript
# Full cis-window coloc.abf harmonization across all 144 ascertained glioma loci:
#   - Bryois et al. 2022 brain snRNA-seq cis-eQTL: type = "quant", N = 192, sdY = 1
#   - Melin et al. 2017 glioma GWAS: type = "cc" with phenotype-specific N and case fraction s
#   - Exact allele harmonization and data-only Bayes factors (log_BF_43) plus p12 = 5e-5 sensitivity
# Requires CJCI_EXTERNAL_DATA_DIR pointing to a directory with data/bryois_eqtl and data/preprocessed.
suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
})

REPO_ROOT <- normalizePath(getwd())
ROOT <- Sys.getenv("CJCI_EXTERNAL_DATA_DIR", unset = REPO_ROOT)
OUT_DIR <- file.path(REPO_ROOT, "outputs", "glioma_application")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("[coloc] Project root: %s\n", ROOT))

# Exact Melin et al. 2017 sample sizes verified from data/preprocessed/*_ldsc.txt
GWAS_META <- list(
  all_glioma = list(N = 30657, n_cas = 12488, n_con = 18169, s = 12488 / 30657),
  GBM        = list(N = 24352, n_cas =  6183, n_con = 18169, s =  6183 / 24352),
  non_GBM    = list(N = 23989, n_cas =  5820, n_con = 18169, s =  5820 / 23989)
)

# Bryois et al. 2022 donor sample size (Nat Neurosci 2022;25:1104-1112; INT expression => sdY = 1)
EQTL_N   <- 192
EQTL_SDY <- 1.0

# Mapping from MR cell_type name to mr_ready/{stem}_mr.txt stem
MR_TO_STEM <- c(
  "Astrocytes"         = "Astrocytes",
  "Endothelial.cells"  = "Endothelial",
  "Excitatory.neurons" = "Excitatory",
  "Inhibitory.neurons" = "Inhibitory",
  "Microglia"          = "Microglia",
  "OPCs...COPs"        = "OPCs",
  "Oligodendrocytes"   = "Oligodendrocytes",
  "Pericytes"          = "Pericytes"
)

logsum_vec <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}

logdiff_val <- function(a, b) {
  # log(exp(a) - exp(b)) safely for a > b
  if (!is.finite(a) || !is.finite(b)) return(NA_real_)
  if (a <= b) return(-Inf)
  a + log1p(-exp(b - a))
}

# 1. Load ascertained 144 loci and lead SNP metadata
cat("[coloc] Loading 144 loci input & MR lead SNPs...\n")
in144 <- fread(file.path(REPO_ROOT, "data", "glioma", "cjci_input_144.csv"))
in144 <- unique(in144, by = "key")
cat(sprintf("[coloc] Unique loci to process: %d (genes=%d, cells=%d, phenos=%d)\n",
            nrow(in144), uniqueN(in144$gene), uniqueN(in144$cell_type), uniqueN(in144$phenotype)))

mr_all <- fread(file.path(REPO_ROOT, "data", "glioma", "mr_all_10924.csv"))
mr_all[, key := paste(cell_type, gene, phenotype, sep = "|")]
mr_all[, absz := abs(b / se)]
setorder(mr_all, -absz)
mr_lead <- unique(mr_all, by = "key")
in144 <- merge(in144, mr_lead[, .(key, lead_snp = SNP, beta_exposure, beta_outcome)],
               by = "key", all.x = TRUE)

# 2. Load SNP positions (hg38 & hg19) and alleles
cat("[coloc] Loading snp_pos.txt.gz...\n")
snp_pos <- fread(file.path(ROOT, "data", "bryois_eqtl", "snp_pos.txt.gz"))
snp_pos[, chr := sub(":.*", "", SNP_id_hg38)]
snp_pos[, pos := as.integer(sub(".*:", "", SNP_id_hg38))]
snp_pos <- snp_pos[!is.na(chr) & !is.na(pos), .(SNP, chr, pos, ref_maf = MAF)]
snp_pos <- unique(snp_pos, by = "SNP")
setkey(snp_pos, "SNP")
cat(sprintf("[coloc] Loaded %d unique SNPs with hg38 positions\n", nrow(snp_pos)))

# Annotate lead SNP chr/pos for locus clustering
in144 <- merge(in144, snp_pos[, .(lead_snp = SNP, lead_chr = chr, lead_pos = pos)],
               by = "lead_snp", all.x = TRUE)

# 3. Load 3 GWAS outcomes
cat("[coloc] Loading Melin et al. 2017 GWAS summary statistics...\n")
outcomes <- list()
for (ph in names(GWAS_META)) {
  f <- file.path(ROOT, "data", "preprocessed", paste0(ph, "_mr.txt"))
  dt <- fread(f, header = TRUE)
  setnames(dt, c("SNP", "effect_allele", "other_allele", "eaf", "beta", "se", "pval"))
  dt <- dt[is.finite(beta) & is.finite(se) & se > 0]
  setkey(dt, "SNP")
  outcomes[[ph]] <- dt
  cat(sprintf("  %s: %d variants (N=%d, s=%.4f)\n", ph, nrow(dt), GWAS_META[[ph]]$N, GWAS_META[[ph]]$s))
}

# 4. Run corrected coloc.abf serially by cell type
run_one_coloc <- function(eq_dt, gene_id, pheno, lead_snp) {
  # Avoid data.table NSE collision by using local variable name target_gene
  target_gene <- gene_id
  e_sub <- eq_dt[gene == target_gene]
  if (nrow(e_sub) < 3) return(NULL)

  # Deduplicate by SNP keeping lowest eQTL p-value
  setorder(e_sub, pval)
  e_sub <- unique(e_sub, by = "SNP")

  # Merge hg38 positions
  e_sub <- merge(e_sub, snp_pos, by = "SNP", all.x = FALSE)
  if (nrow(e_sub) < 3) return(NULL)

  # Determine window center (±500 kb around lead SNP)
  lead_row <- e_sub[SNP == lead_snp]
  if (nrow(lead_row) == 0) lead_row <- e_sub[which.min(pval)]
  c_chr <- lead_row$chr[1]
  c_pos <- lead_row$pos[1]
  e_win <- e_sub[chr == c_chr & abs(pos - c_pos) <= 500000L]
  if (nrow(e_win) < 3) return(NULL)

  # Merge with GWAS outcome
  o_dt <- outcomes[[pheno]]
  m <- merge(e_win, o_dt, by = "SNP", suffixes = c(".e", ".o"))
  if (nrow(m) < 3) return(NULL)

  # Allele harmonization: require exact match or exact allele swap
  ea_e <- toupper(as.character(m$effect_allele.e))
  oa_e <- toupper(as.character(m$other_allele.e))
  ea_o <- toupper(as.character(m$effect_allele.o))
  oa_o <- toupper(as.character(m$other_allele.o))
  h_sign <- ifelse(ea_e == ea_o & oa_e == oa_o,  1L,
            ifelse(ea_e == oa_o & oa_e == ea_o, -1L, NA_integer_))
  m[, h_sign := h_sign]
  m <- m[!is.na(h_sign)]
  if (nrow(m) < 3) return(NULL)

  # Harmonized GWAS beta aligned to eQTL effect allele
  m[, beta_o_harm := beta.o * h_sign]

  # MAF: use Bryois EUR eaf, fallback to ref_maf; clamp away from 0/1
  maf_val <- ifelse(is.finite(m$eaf.e) & m$eaf.e > 0 & m$eaf.e < 1, m$eaf.e, m$ref_maf)
  maf_val <- pmin(maf_val, 1 - maf_val)
  m[, maf_clean := maf_val]
  m <- m[is.finite(maf_clean) & maf_clean > 1e-4 & maf_clean < 0.5 &
         is.finite(beta.e) & is.finite(se.e) & se.e > 0 &
         is.finite(beta_o_harm) & is.finite(se.o) & se.o > 0]
  if (nrow(m) < 3) return(NULL)

  # Order by position
  setorder(m, pos)

  gm <- GWAS_META[[pheno]]
  d1 <- list(
    beta     = m$beta.e,
    varbeta  = m$se.e^2,
    snp      = m$SNP,
    position = m$pos,
    MAF      = m$maf_clean,
    type     = "quant",
    N        = EQTL_N,
    sdY      = EQTL_SDY
  )
  d2 <- list(
    beta     = m$beta_o_harm,
    varbeta  = m$se.o^2,
    snp      = m$SNP,
    position = m$pos,
    MAF      = m$maf_clean,
    type     = "cc",
    N        = gm$N,
    s        = gm$s
  )

  # Default coloc priors (p1=1e-4, p2=1e-4, p12=1e-5)
  res_def <- tryCatch(
    suppressMessages(coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)),
    error = function(e) { message("  coloc err: ", e$message); NULL }
  )
  if (is.null(res_def)) return(NULL)

  # Sensitivity prior (p12 = 5e-5)
  res_s5 <- tryCatch(
    suppressMessages(coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 5e-5)),
    error = function(e) NULL
  )

  # Exact data-only log Bayes Factors directly from per-SNP lABF vectors
  l1 <- res_def$results$lABF.df1
  l2 <- res_def$results$lABF.df2
  M  <- length(l1)
  ls1  <- logsum_vec(l1)
  ls2  <- logsum_vec(l2)
  ls12 <- logsum_vec(l1 + l2)
  ls_h3_sum <- logdiff_val(ls1 + ls2, ls12)

  # Hypothesis-level marginal Bayes Factors relative to H0 (averaging over SNP configs):
  #   H1: average over M SNPs => log_BF_H1 = ls1 - log(M)
  #   H2: average over M SNPs => log_BF_H2 = ls2 - log(M)
  #   H4: average over M SNPs => log_BF_H4 = ls12 - log(M)
  #   H3: average over M*(M-1) ordered pairs => log_BF_H3 = ls_h3_sum - log(M) - log(M - 1)
  log_BF_H1 <- ls1 - log(M)
  log_BF_H2 <- ls2 - log(M)
  log_BF_H4 <- ls12 - log(M)
  log_BF_H3 <- if (M > 1) ls_h3_sum - log(M) - log(M - 1) else -Inf

  # Scale-invariant architecture Bayes Factor H4 vs H3:
  #   BF_43 = P(data | H4) / P(data | H3) = (M-1) * sum(w1 * w2) / (1 - sum(w1 * w2))
  # Note: invariant to overall GWAS Z^2 magnitude (zero double-counting with MR!)
  log_BF_43 <- log_BF_H4 - log_BF_H3
  log_BF_41 <- log_BF_H4 - log_BF_H1
  log_BF_31 <- log_BF_H3 - log_BF_H1

  # Fine-mapping PIP overlap (sum_j w_e,j * w_g,j)
  w1 <- exp(l1 - ls1)
  w2 <- exp(l2 - ls2)
  pip_overlap <- sum(w1 * w2)

  # Top colocalized SNP
  top_idx <- which.max(res_def$results$SNP.PP.H4)
  top_snp <- res_def$results$snp[top_idx]
  max_snp_pph4 <- res_def$results$SNP.PP.H4[top_idx]

  data.table(
    nsnps          = as.integer(M),
    PP.H0          = as.numeric(res_def$summary["PP.H0.abf"]),
    PP.H1          = as.numeric(res_def$summary["PP.H1.abf"]),
    PP.H2          = as.numeric(res_def$summary["PP.H2.abf"]),
    PP.H3          = as.numeric(res_def$summary["PP.H3.abf"]),
    PP.H4          = as.numeric(res_def$summary["PP.H4.abf"]),
    PP.H4_p12_5e5  = if (!is.null(res_s5)) as.numeric(res_s5$summary["PP.H4.abf"]) else NA_real_,
    log_BF_H1      = log_BF_H1,
    log_BF_H2      = log_BF_H2,
    log_BF_H3      = log_BF_H3,
    log_BF_H4      = log_BF_H4,
    log_BF_43      = log_BF_43,
    log_BF_41      = log_BF_41,
    log_BF_31      = log_BF_31,
    pip_overlap    = pip_overlap,
    top_coloc_snp  = top_snp,
    max_snp_pp_h4  = max_snp_pph4,
    window_chr     = c_chr,
    window_center  = c_pos
  )
}

all_res <- list()
cells_present <- sort(unique(in144$cell_type))
t_start <- proc.time()[3]

for (ct in cells_present) {
  stem <- MR_TO_STEM[[ct]]
  eq_f <- file.path(ROOT, "data", "bryois_eqtl", "mr_ready", paste0(stem, "_mr.txt"))
  sub_loci <- in144[cell_type == ct]
  target_genes <- unique(sub_loci$gene)
  cat(sprintf("\n[coloc] Cell=%s (stem=%s): %d loci / %d genes — loading %s\n",
              ct, stem, nrow(sub_loci), length(target_genes), basename(eq_f)))
  t0 <- proc.time()[3]
  eq_dt <- fread(eq_f)
  setnames(eq_dt, c("gene", "SNP", "effect_allele", "other_allele", "eaf", "beta", "se", "pval"))
  # Immediately filter to only the target genes of this cell type to save memory & speed up
  eq_dt <- eq_dt[gene %in% target_genes]
  setkey(eq_dt, "gene")
  cat(sprintf("  Filtered eQTL rows: %d (loaded in %.1fs)\n", nrow(eq_dt), proc.time()[3] - t0))

  for (i in seq_len(nrow(sub_loci))) {
    row_i <- sub_loci[i]
    r <- run_one_coloc(eq_dt, row_i$gene, row_i$phenotype, row_i$lead_snp)
    if (!is.null(r)) {
      r[, `:=`(
        key       = row_i$key,
        cell_type = row_i$cell_type,
        gene      = row_i$gene,
        phenotype = row_i$phenotype
      )]
      all_res[[length(all_res) + 1L]] <- r
    } else {
      cat(sprintf("  WARN: coloc returned NULL for %s\n", row_i$key))
    }
  }
  rm(eq_dt); gc(verbose = FALSE)
  cat(sprintf("  Done %s (elapsed %.1fs)\n", ct, proc.time()[3] - t0))
}

coloc_out <- rbindlist(all_res, use.names = TRUE, fill = TRUE)
coloc_out_f <- file.path(OUT_DIR, "coloc_all144.csv")
fwrite(coloc_out, coloc_out_f)
cat(sprintf("\n[coloc] Saved %d harmonized coloc rows -> %s (total %.1fs)\n",
            nrow(coloc_out), coloc_out_f, proc.time()[3] - t_start))

# 5. Merge harmonized coloc Bayes factors into unified cJCI input table
merged <- merge(
  in144[, .(key, cell_type, gene, phenotype, lead_snp, lead_chr, lead_pos,
            mr_b, mr_se, mr_p, fdr, F, beta_exposure, beta_outcome,
            smr_b, smr_se, smr_p, heidi_p, is_known)],
  coloc_out[, .(key, nsnps, PP.H0, PP.H1, PP.H2, PP.H3, PP.H4, PP.H4_p12_5e5,
                log_BF_H1, log_BF_H2, log_BF_H3, log_BF_H4,
                log_BF_43, log_BF_41, log_BF_31, pip_overlap,
                top_coloc_snp, max_snp_pp_h4, window_chr, window_center)],
  by = "key", all.x = TRUE
)

# Flag shared lead SNPs across distinct genes within same phenotype
snp_gene_counts <- merged[, .(n_genes_same_lead_snp = uniqueN(gene)), by = .(lead_snp, phenotype)]
merged <- merge(merged, snp_gene_counts, by = c("lead_snp", "phenotype"), all.x = TRUE)
merged[, shared_lead_snp_flag := as.integer(n_genes_same_lead_snp > 1)]

# Also assign genomic locus cluster ID (single-linkage 1 Mb clustering per chr)
setorder(merged, window_chr, window_center)
merged[, locus_cluster := {
  if (.N == 0) integer()
  else {
    cid <- integer(.N)
    cur <- 1L
    cid[1] <- cur
    if (.N > 1) {
      for (k in 2:.N) {
        if (is.na(window_center[k]) || is.na(window_center[k - 1L]) ||
            abs(window_center[k] - window_center[k - 1L]) > 1000000L) {
          cur <- cur + 1L
        }
        cid[k] <- cur
      }
    }
    cid
  }
}, by = window_chr]
merged[, locus_id := paste0(window_chr, "_L", locus_cluster)]

input_out_f <- file.path(OUT_DIR, "cjci_input_144.csv")
fwrite(merged, input_out_f)
cat(sprintf("[coloc] Saved harmonized cJCI input (%d rows) -> %s\n", nrow(merged), input_out_f))

# 6. Print harmonized colocalization summary
cat("\n=== Harmonized Colocalization Summary ===\n")
cat(sprintf("Total loci: %d | Colocalized: %d\n", nrow(merged), sum(!is.na(merged$PP.H4))))
cat(sprintf("PP.H4 > 0.75: %d (p12=5e-5: %d) | PP.H3 > 0.50: %d\n",
            sum(merged$PP.H4 > 0.75, na.rm = TRUE),
            sum(merged$PP.H4_p12_5e5 > 0.75, na.rm = TRUE),
            sum(merged$PP.H3 > 0.50, na.rm = TRUE)))
cat(sprintf("Independent chromosomal locus clusters (1 Mb): %d\n", uniqueN(merged$locus_id)))
cat("\n[coloc] DONE.\n")
