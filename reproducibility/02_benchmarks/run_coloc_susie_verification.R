#!/usr/bin/env Rscript
# Multi-signal fine-mapping verification (coloc.susie + susieR::estimate_s_rss)
# across confirmed glioma causal loci, co-regulated blocks, boundary candidates,
# and H3 negative controls using signed 1000G EUR LD matrices.
# Requires PLINK 1.9 (PLINK_BIN or PATH) and external 1000G/Bryois/GWAS files in CJCI_EXTERNAL_DATA_DIR.
suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
  library(data.table)
})

REPO_ROOT <- normalizePath(getwd())
ROOT <- Sys.getenv("CJCI_EXTERNAL_DATA_DIR", unset = REPO_ROOT)
PLINK <- Sys.getenv("PLINK_BIN", unset = Sys.which("plink"))
if (!nzchar(PLINK)) stop("PLINK binary not found; set PLINK_BIN or add plink to PATH.")

OUT_DIR <- file.path(REPO_ROOT, "outputs", "benchmarks")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

GWAS_META <- list(
  all_glioma = list(N = 30657, s = 12488 / 30657),
  GBM        = list(N = 24352, s =  6183 / 24352),
  non_GBM    = list(N = 23989, s =  5820 / 23989)
)
EQTL_N   <- 192
EQTL_SDY <- 1.0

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

cat("[coloc.susie] Loading cJCI results & selecting target loci for coloc.susie...\n")
cjci <- fread(file.path(REPO_ROOT, "data", "precomputed", "glioma_cjci_all144_results.csv"))
cjci[, gene_sym := sub("_ENSG.*", "", gene)]

# Select: ALL 21 dual-confirmed loci + TGFA (GBM & all_glioma) + HSD17B13 (Oligo non_GBM)
#         + SCFD1 (Inhibitory GBM) + negative controls SCAPER (OPCs non_GBM) & MIR4300HG (Excitatory GBM)
target_loci <- cjci[
  CPP_cons > 0.5 |
  (gene_sym == "TGFA" & cell_type == "OPCs...COPs") |
  (gene_sym == "HSD17B13" & cell_type == "Oligodendrocytes" & phenotype == "non_GBM") |
  (gene_sym == "SCFD1" & cell_type == "Inhibitory.neurons" & phenotype == "GBM") |
  (gene_sym == "SCAPER" & cell_type == "OPCs...COPs" & phenotype == "non_GBM") |
  (gene_sym == "MIR4300HG" & cell_type == "Excitatory.neurons" & phenotype == "GBM")
]
cat(sprintf("[coloc.susie] Selected %d target loci across %d unique genes\n",
            nrow(target_loci), uniqueN(target_loci$gene_sym)))

cat("[coloc.susie] Loading snp_pos.txt.gz (hg19 positions + MAF)...\n")
snp_pos <- fread(file.path(ROOT, "data", "bryois_eqtl", "snp_pos.txt.gz"))
snp_pos[, chr19 := sub("^chr", "", sub(":.*", "", SNP_id_hg19))]
snp_pos[, pos19 := as.integer(sub(".*:", "", SNP_id_hg19))]
snp_pos <- snp_pos[!is.na(pos19), .(SNP, chr19, pos19, ref_maf = MAF)]
snp_pos <- unique(snp_pos, by = "SNP")
setkey(snp_pos, "SNP")

cat("[coloc.susie] Loading Melin 2017 GWAS outcomes...\n")
outcomes <- list()
for (ph in names(GWAS_META)) {
  dt <- fread(file.path(ROOT, "data", "preprocessed", paste0(ph, "_mr.txt")), header = TRUE)
  setnames(dt, c("SNP", "g_ea", "g_oa", "g_eaf", "g_beta", "g_se", "g_pval"))
  dt <- dt[is.finite(g_beta) & is.finite(g_se) & g_se > 0]
  setkey(dt, "SNP")
  outcomes[[ph]] <- dt
}

# Cache bim tables per chromosome
bim_cache <- list()
get_bim <- function(ch) {
  if (is.null(bim_cache[[ch]])) {
    bfile <- file.path(ROOT, "data", "1kg_eur_rsid", paste0("1kg_eur_chr", ch))
    bim <- fread(paste0(bfile, ".bim"), header = FALSE)
    setnames(bim, c("chr", "id", "cm", "pos", "a1", "a2"))
    # Verify intact .bed max SNP index (chr2.bed truncated at SNP 4,500,785)
    fam_n <- length(readLines(paste0(bfile, ".fam")))
    bps <- ceiling(fam_n / 4)
    bed_sz <- file.info(paste0(bfile, ".bed"))$size
    max_idx <- floor((bed_sz - 3) / bps)
    bim[, row_idx := .I]
    bim[, bed_ok := row_idx <= max_idx]
    bim_cache[[ch]] <<- bim
  }
  bim_cache[[ch]]
}

run_one_susie <- function(eq_dt, row_meta) {
  target_gene <- row_meta$gene
  ph <- row_meta$phenotype
  ct <- row_meta$cell_type
  gsym <- row_meta$gene_sym

  e <- eq_dt[gene == target_gene & is.finite(beta) & is.finite(se) & se > 0]
  if (nrow(e) < 30) return(list(status = "too_few_eqtl"))
  e <- unique(e, by = "SNP")
  g <- outcomes[[ph]][SNP %in% e$SNP]
  if (nrow(g) < 30) return(list(status = "too_few_overlap"))

  m <- merge(e[, .(SNP, e_ea = toupper(effect_allele), e_oa = toupper(other_allele),
                   e_beta = beta, e_se = se, e_pval = pval, e_eaf = eaf)],
             g[, .(SNP, g_ea = toupper(g_ea), g_oa = toupper(g_oa),
                   g_beta, g_se, g_pval)],
             by = "SNP")
  # Harmonize GWAS beta strictly to eQTL effect_allele
  same_dir <- (m$e_ea == m$g_ea & m$e_oa == m$g_oa)
  flip_dir <- (m$e_ea == m$g_oa & m$e_oa == m$g_ea)
  m <- m[same_dir | flip_dir]
  m[flip_dir[same_dir | flip_dir], g_beta := -g_beta]
  m <- merge(m, snp_pos, by = "SNP")
  if (nrow(m) < 30) return(list(status = "too_few_pos"))

  # Restrict to +/- 500 kb around lead eQTL SNP (standard cis-fine-mapping window; keeps LD matrix <= ~2000 SNPs)
  lead_i <- which.min(m$e_pval)
  ch <- m$chr19[lead_i]
  lead_pos <- m$pos19[lead_i]
  m <- m[chr19 == ch & abs(pos19 - lead_pos) <= 500000]
  # Keep common variants (MAF >= 0.01) for clean SuSiE-RSS reference LD
  m[, maf := ifelse(is.finite(ref_maf) & ref_maf > 0 & ref_maf < 1, pmin(ref_maf, 1 - ref_maf),
             ifelse(is.finite(e_eaf) & e_eaf > 0 & e_eaf < 1, pmin(e_eaf, 1 - e_eaf), 0.2))]
  m <- m[maf >= 0.01]

  bim <- get_bim(ch)
  bim_reg <- bim[pos %in% m$pos19 & bed_ok == TRUE]
  if (nrow(bim_reg) < 30) return(list(status = "not_in_intact_1kg_bed"))

  # Exact (pos + allele pair) match to 1KG EUR bim; record flip relative to bim A1
  m2 <- merge(m, bim_reg[, .(pos19 = pos, bim_id = id, ba1 = toupper(a1), ba2 = toupper(a2))],
              by = "pos19", allow.cartesian = TRUE)
  m2[, ld_flip := ifelse(e_ea == ba1 & e_oa == ba2, 1L,
                  ifelse(e_ea == ba2 & e_oa == ba1, -1L, NA_integer_))]
  m2 <- m2[!is.na(ld_flip)]
  # Drop duplicate bim_id or duplicate SNP
  m2 <- unique(m2, by = "SNP")
  m2 <- unique(m2, by = "bim_id")
  setorder(m2, pos19)
  if (nrow(m2) < 30) return(list(status = "too_few_ld_snps"))

  # If > 2000 SNPs in +/-500 kb window, trim to +/-300 kb around lead SNP so PLINK+SuSiE stay crisp & fast
  if (nrow(m2) > 2000) {
    m2_trim <- m2[abs(pos19 - lead_pos) <= 300000]
    if (nrow(m2_trim) >= 100) m2 <- m2_trim
  }

  # Compute exact SIGNED LD r using PLINK --keep-allele-order --r square
  bfile <- file.path(ROOT, "data", "1kg_eur_rsid", paste0("1kg_eur_chr", ch))
  tmp_snps <- tempfile(fileext = ".snps")
  tmp_out  <- tempfile()
  writeLines(m2$bim_id, tmp_snps)
  system2(PLINK, c("--bfile", bfile, "--keep-allele-order", "--extract", tmp_snps,
                   "--r", "square", "--out", tmp_out), stdout = FALSE, stderr = FALSE)
  ld_f <- paste0(tmp_out, ".ld")
  if (!file.exists(ld_f)) {
    unlink(c(tmp_snps, paste0(tmp_out, c(".ld", ".log", ".nosex"))))
    return(list(status = "plink_failed"))
  }
  R_raw <- as.matrix(fread(ld_f, header = FALSE))
  unlink(c(tmp_snps, paste0(tmp_out, c(".ld", ".log", ".nosex"))))

  # PLINK outputs SNPs in exact .bim file order of extracted IDs
  ext_bim <- bim[id %in% m2$bim_id]
  if (nrow(R_raw) != nrow(ext_bim)) return(list(status = "ld_dim_mismatch"))
  ord <- match(ext_bim$id, m2$bim_id)
  m2 <- m2[ord]

  # Align R strictly to eQTL effect_allele using ld_flip
  R <- R_raw * outer(m2$ld_flip, m2$ld_flip)
  R[is.na(R)] <- 0
  diag(R) <- 1.0
  R <- 0.5 * (R + t(R))
  rownames(R) <- m2$SNP
  colnames(R) <- m2$SNP

  # Estimate SuSiE-RSS LD consistency diagnostic s (0 = perfect alignment; >0.2 = LD/allele discrepancy)
  z_e <- m2$e_beta / m2$e_se
  z_g <- m2$g_beta / m2$g_se
  s_e <- tryCatch(estimate_s_rss(z_e, R, n = EQTL_N), error = function(e) NA_real_)
  s_g <- tryCatch(estimate_s_rss(z_g, R, n = GWAS_META[[ph]]$N), error = function(e) NA_real_)

  # Build exact coloc datasets for runsusie()
  # Use estimate_residual_variance = FALSE (recommended by Zou et al. 2022 for reference-panel LD!)
  d_eqtl <- list(
    beta = m2$e_beta, varbeta = m2$e_se^2, snp = m2$SNP, position = m2$pos19,
    type = "quant", N = EQTL_N, sdY = EQTL_SDY, MAF = m2$maf, LD = R
  )
  d_gwas <- list(
    beta = m2$g_beta, varbeta = m2$g_se^2, snp = m2$SNP, position = m2$pos19,
    type = "cc", N = GWAS_META[[ph]]$N, s = GWAS_META[[ph]]$s, MAF = m2$maf, LD = R
  )

  S_e <- tryCatch(
    runsusie(d_eqtl, L = 10, estimate_residual_variance = FALSE, max_iter = 200,
             repeat_until_convergence = FALSE, verbose = FALSE),
    error = function(err) NULL
  )
  S_g <- tryCatch(
    runsusie(d_gwas, L = 10, estimate_residual_variance = FALSE, max_iter = 200,
             repeat_until_convergence = FALSE, verbose = FALSE),
    error = function(err) NULL
  )

  n_cs_e <- if (!is.null(S_e) && !is.null(S_e$sets$cs)) length(S_e$sets$cs) else 0L
  n_cs_g <- if (!is.null(S_g) && !is.null(S_g$sets$cs)) length(S_g$sets$cs) else 0L

  pair_dt <- NULL
  max_pph4 <- NA_real_
  pph3_at_max <- NA_real_
  top_hit1 <- NA_character_
  top_hit2 <- NA_character_
  n_pairs <- 0L

  if (n_cs_e > 0 && n_cs_g > 0) {
    cs_res <- tryCatch(coloc.susie(S_e, S_g), error = function(err) NULL)
    if (!is.null(cs_res) && !is.null(cs_res$summary) && nrow(cs_res$summary) > 0) {
      sm <- as.data.table(cs_res$summary)
      n_pairs <- nrow(sm)
      best_i <- which.max(sm$PP.H4.abf)
      max_pph4 <- sm$PP.H4.abf[best_i]
      pph3_at_max <- sm$PP.H3.abf[best_i]
      top_hit1 <- as.character(sm$hit1[best_i])
      top_hit2 <- as.character(sm$hit2[best_i])
      sm[, `:=`(cell_type = ct, gene = gsym, phenotype = ph, locus_id = row_meta$locus_id)]
      pair_dt <- sm
    }
  }

  # Top SuSiE PIP SNPs for eQTL & GWAS individually
  top_e_snp <- if (!is.null(S_e)) m2$SNP[which.max(S_e$pip)] else NA_character_
  top_e_pip <- if (!is.null(S_e)) max(S_e$pip) else NA_real_
  top_g_snp <- if (!is.null(S_g)) m2$SNP[which.max(S_g$pip)] else NA_character_
  top_g_pip <- if (!is.null(S_g)) max(S_g$pip) else NA_real_

  list(
    status = "ok",
    n_snps_ld = nrow(m2),
    s_rss_eqtl = as.numeric(s_e),
    s_rss_gwas = as.numeric(s_g),
    n_cs_eqtl = n_cs_e,
    n_cs_gwas = n_cs_g,
    n_cs_pairs = n_pairs,
    susie_max_PPH4 = as.numeric(max_pph4),
    susie_PPH3_at_max = as.numeric(pph3_at_max),
    susie_hit1 = top_hit1,
    susie_hit2 = top_hit2,
    top_eqtl_pip_snp = top_e_snp,
    top_eqtl_pip = as.numeric(top_e_pip),
    top_gwas_pip_snp = top_g_snp,
    top_gwas_pip = as.numeric(top_g_pip),
    pair_dt = pair_dt
  )
}

sum_rows <- list()
all_pairs <- list()

for (ct in unique(target_loci$cell_type)) {
  stem <- MR_TO_STEM[[ct]]
  eq_f <- file.path(ROOT, "data", "bryois_eqtl", "mr_ready", paste0(stem, "_mr.txt"))
  cat(sprintf("\n[coloc.susie] Loading %s eQTLs...\n", ct))
  eq_dt <- fread(eq_f, header = TRUE)
  setnames(eq_dt, c("gene", "SNP", "effect_allele", "other_allele", "eaf", "beta", "se", "pval"))
  sub <- target_loci[cell_type == ct]
  for (i in seq_len(nrow(sub))) {
    rm <- sub[i]
    t0 <- proc.time()[3]
    res <- run_one_susie(eq_dt, rm)
    el <- proc.time()[3] - t0
    if (res$status == "ok") {
      cat(sprintf("  %-14s %-10s (%-8s) | M=%4d | s=(%.3f,%.3f) | CS=(%d,%d) | SuSiE_H4=%6s (ABF=%.3f) | %.1fs\n",
                  rm$gene_sym, rm$phenotype, rm$locus_id, res$n_snps_ld,
                  ifelse(is.na(res$s_rss_eqtl), -1, res$s_rss_eqtl),
                  ifelse(is.na(res$s_rss_gwas), -1, res$s_rss_gwas),
                  res$n_cs_eqtl, res$n_cs_gwas,
                  ifelse(is.na(res$susie_max_PPH4), "no_CS", sprintf("%.3f", res$susie_max_PPH4)),
                  rm$PP.H4, el))
      sum_rows[[length(sum_rows) + 1L]] <- data.table(
        cell_type = ct, gene = rm$gene_sym, phenotype = rm$phenotype, locus_id = rm$locus_id,
        shared_lead_snp_flag = rm$shared_lead_snp_flag,
        CPP_cons = rm$CPP_cons, CPP_ext = rm$CPP_ext,
        abf_PPH4 = rm$PP.H4, abf_PPH3 = rm$PP.H3,
        status = res$status, n_snps_ld = res$n_snps_ld,
        s_rss_eqtl = res$s_rss_eqtl, s_rss_gwas = res$s_rss_gwas,
        n_cs_eqtl = res$n_cs_eqtl, n_cs_gwas = res$n_cs_gwas, n_cs_pairs = res$n_cs_pairs,
        susie_max_PPH4 = res$susie_max_PPH4, susie_PPH3_at_max = res$susie_PPH3_at_max,
        susie_hit1 = res$susie_hit1, susie_hit2 = res$susie_hit2,
        top_eqtl_pip_snp = res$top_eqtl_pip_snp, top_eqtl_pip = res$top_eqtl_pip,
        top_gwas_pip_snp = res$top_gwas_pip_snp, top_gwas_pip = res$top_gwas_pip
      )
      if (!is.null(res$pair_dt)) all_pairs[[length(all_pairs) + 1L]] <- res$pair_dt
    } else {
      cat(sprintf("  %-14s %-10s (%-8s) | SKIPPED: %s\n", rm$gene_sym, rm$phenotype, rm$locus_id, res$status))
      sum_rows[[length(sum_rows) + 1L]] <- data.table(
        cell_type = ct, gene = rm$gene_sym, phenotype = rm$phenotype, locus_id = rm$locus_id,
        shared_lead_snp_flag = rm$shared_lead_snp_flag,
        CPP_cons = rm$CPP_cons, CPP_ext = rm$CPP_ext,
        abf_PPH4 = rm$PP.H4, abf_PPH3 = rm$PP.H3,
        status = res$status, n_snps_ld = NA_integer_,
        s_rss_eqtl = NA_real_, s_rss_gwas = NA_real_,
        n_cs_eqtl = NA_integer_, n_cs_gwas = NA_integer_, n_cs_pairs = NA_integer_,
        susie_max_PPH4 = NA_real_, susie_PPH3_at_max = NA_real_,
        susie_hit1 = NA_character_, susie_hit2 = NA_character_,
        top_eqtl_pip_snp = NA_character_, top_eqtl_pip = NA_real_,
        top_gwas_pip_snp = NA_character_, top_gwas_pip = NA_real_
      )
    }
  }
}

sum_dt <- rbindlist(sum_rows, fill = TRUE)
setorder(sum_dt, -CPP_cons)
fwrite(sum_dt, file.path(OUT_DIR, "coloc_susie_fine_mapping_summary.csv"))
if (length(all_pairs) > 0) {
  fwrite(rbindlist(all_pairs, fill = TRUE), file.path(OUT_DIR, "coloc_susie_all_cs_pairs.csv"))
}

cat("\n================ COLOC.SUSIE FINE-MAPPING SUMMARY ================\n")
print(sum_dt[, .(cell_type, gene, phenotype, locus_id, n_cs_eqtl, n_cs_gwas,
                 abf_PPH4 = round(abf_PPH4, 3), susie_max_PPH4 = round(susie_max_PPH4, 3),
                 susie_PPH3 = round(susie_PPH3_at_max, 3), CPP_cons = round(CPP_cons, 3),
                 s_g = round(s_rss_gwas, 3), status)])
cat("\n[coloc.susie] DONE.\n")
