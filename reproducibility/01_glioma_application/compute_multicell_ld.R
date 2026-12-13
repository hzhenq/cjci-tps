#!/usr/bin/env Rscript
# Compute exact 1000G EUR effect-allele-aligned signed pairwise LD correlation r_ab
# between lead cis-eQTL SNPs within every multi-cell (gene, phenotype) block.
# Requires PLINK 1.9 (on PATH or via PLINK_BIN) and 1000G EUR genotypes in CJCI_EXTERNAL_DATA_DIR.
suppressPackageStartupMessages({
  library(data.table)
})

REPO_ROOT <- normalizePath(getwd())
ROOT <- Sys.getenv("CJCI_EXTERNAL_DATA_DIR", unset = REPO_ROOT)
PLINK <- Sys.getenv("PLINK_BIN", unset = Sys.which("plink"))
if (!nzchar(PLINK)) stop("PLINK binary not found; set PLINK_BIN or add plink to PATH.")

IN_F  <- file.path(REPO_ROOT, "data", "glioma", "cjci_input_144.csv")
OUT_DIR <- file.path(REPO_ROOT, "outputs", "glioma_application")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
OUT_F <- file.path(OUT_DIR, "multicell_lead_snp_ld.csv")

df <- fread(IN_F)
df[, gp := paste(gene, phenotype, sep = "||")]
gp_counts <- df[, .N, by = gp]
multi_gps <- gp_counts[N >= 2]$gp
sub <- df[gp %in% multi_gps]
need_snps <- unique(sub$lead_snp)
cat(sprintf("[MultiCell-LD] Multi-cell blocks: %d (%d loci, %d unique lead SNPs)\n",
            length(multi_gps), nrow(sub), length(need_snps)))

# Load hg19 positions & alleles from snp_pos.txt.gz
snp_pos <- fread(file.path(ROOT, "data", "bryois_eqtl", "snp_pos.txt.gz"))
sp <- snp_pos[SNP %in% need_snps, .(SNP, SNP_id_hg19, effect_allele, other_allele)]
sp[, chr := sub("^chr", "", sub(":.*", "", SNP_id_hg19))]
sp[, pos19 := as.integer(sub(".*:", "", SNP_id_hg19))]
sp <- unique(sp, by = "SNP")
cat(sprintf("[MultiCell-LD] Mapped %d/%d lead SNPs to hg19 positions\n", nrow(sp), length(need_snps)))

# For each chromosome present, match bim IDs and compute exact signed LD r
ld_pairs <- list()
for (ch in sort(unique(sp$chr))) {
  sp_c <- sp[chr == ch]
  if (nrow(sp_c) < 2) next
  bfile <- file.path(ROOT, "data", "1kg_eur_rsid", paste0("1kg_eur_chr", ch))
  bim <- fread(paste0(bfile, ".bim"), header = FALSE)
  setnames(bim, c("chr", "id", "cm", "pos", "a1", "a2"))

  # Match by hg19 pos + allele pair
  sp_c[, bim_id := NA_character_]
  sp_c[, flip := 1L]
  for (i in seq_len(nrow(sp_c))) {
    cand <- bim[pos == sp_c$pos19[i]]
    if (nrow(cand) == 0) next
    ea <- toupper(sp_c$effect_allele[i])
    oa <- toupper(sp_c$other_allele[i])
    matched <- FALSE
    for (j in seq_len(nrow(cand))) {
      ba1 <- toupper(cand$a1[j]); ba2 <- toupper(cand$a2[j])
      if (ea == ba1 && oa == ba2) {
        sp_c[i, `:=`(bim_id = cand$id[j], flip = 1L)]; matched <- TRUE; break
      } else if (ea == ba2 && oa == ba1) {
        sp_c[i, `:=`(bim_id = cand$id[j], flip = -1L)]; matched <- TRUE; break
      }
    }
    if (!matched) {
      sp_c[i, `:=`(bim_id = cand$id[1], flip = 1L)]
    }
  }
  valid <- sp_c[!is.na(bim_id)]
  if (nrow(valid) < 2) next

  tmp_list <- tempfile(fileext = ".snps")
  tmp_out  <- tempfile()
  writeLines(unique(valid$bim_id), tmp_list)
  cmd_status <- system2(
    PLINK,
    c("--bfile", bfile, "--keep-allele-order", "--extract", tmp_list, "--r", "square", "--out", tmp_out),
    stdout = FALSE, stderr = FALSE
  )
  ld_f <- paste0(tmp_out, ".ld")
  if (!file.exists(ld_f)) next
  R_mat <- as.matrix(fread(ld_f, header = FALSE))
  # PLINK outputs in bim order of extracted SNPs
  ext_bim <- bim[id %in% valid$bim_id]
  ids_ord <- ext_bim$id
  if (nrow(R_mat) != length(ids_ord)) next

  # Map back to rsID pairs
  for (a in seq_len(nrow(valid))) {
    ia <- match(valid$bim_id[a], ids_ord)
    for (b in seq_len(nrow(valid))) {
      ib <- match(valid$bim_id[b], ids_ord)
      if (is.na(ia) || is.na(ib)) next
      # Signed correlation aligned to effect_allele of each SNP in snp_pos
      r_val <- R_mat[ia, ib] * valid$flip[a] * valid$flip[b]
      ld_pairs[[length(ld_pairs) + 1L]] <- data.table(
        snp_a = valid$SNP[a], snp_b = valid$SNP[b],
        chr = ch, r_signed = r_val, r2 = r_val^2
      )
    }
  }
  unlink(c(tmp_list, paste0(tmp_out, c(".ld", ".log", ".nosex"))))
}

ld_dt <- rbindlist(ld_pairs)
fwrite(ld_dt, OUT_F)
cat(sprintf("[MultiCell-LD] Saved %d pairwise LD entries -> %s\n", nrow(ld_dt), OUT_F))

# Print pairwise r^2 for each multi-cell block with >=2 unique SNPs
cat("\n=== Pairwise 1000G EUR LD (r^2) within Multi-Cell Blocks ===\n")
for (gpn in sort(multi_gps)) {
  g_sub <- sub[gp == gpn]
  us <- unique(g_sub$lead_snp)
  if (length(us) < 2) next
  p_sub <- ld_dt[snp_a %in% us & snp_b %in% us & snp_a < snp_b]
  gene_clean <- sub("_ENSG.*", "", g_sub$gene[1])
  ph <- g_sub$phenotype[1]
  if (nrow(p_sub) > 0) {
    cat(sprintf("  %-12s %-10s (K=%d, uniq=%d): r^2 range [%.3f, %.3f] | mean r^2=%.3f\n",
                gene_clean, ph, nrow(g_sub), length(us),
                min(p_sub$r2), max(p_sub$r2), mean(p_sub$r2)))
  } else {
    cat(sprintf("  %-12s %-10s (K=%d, uniq=%d): NOT IN 1KG BIM\n",
                gene_clean, ph, nrow(g_sub), length(us)))
  }
}
cat("[MultiCell-LD] DONE.\n")
