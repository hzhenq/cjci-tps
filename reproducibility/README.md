# Reproducibility Guide

All scripts in `reproducibility/` use repository-relative paths and write newly generated artifacts into `outputs/` (ignored by git) without overwriting `data/precomputed/`.

Run all commands from the repository root (`cjci-tps/`) after installing `cjci-tps`:

```bash
pip install -e ".[dev,figures]"
```

---

## 1. Glioma Discovery & Target Prioritization (`01_glioma_application/`)

### Directly Runnable on Bundled `data/glioma/` (~2.1 min total)

```bash
# Full dual-model cJCI + mutually exclusive subtype & slab-prior sensitivity checks
python reproducibility/01_glioma_application/run_glioma_cjci.py

# Zero-anchored 4D TPS (all 71 genes + 13 confirmed targets + 1,000 Dirichlet MC draws)
python reproducibility/01_glioma_application/compute_glioma_tps.py
```

### Upstream Raw-Data Extraction Scripts (Require External Public Downloads)

Set `CJCI_EXTERNAL_DATA_DIR` to a directory containing the downloaded external public cohorts (Bryois et al. 2022 full cis-eQTL files, Melin et al. 2017 glioma GWAS, 1000G EUR PLINK `.bed/.bim/.fam`, and processed GEO Seurat/CellChat `.rds` objects):

- `run_coloc_harmonization.R` — Full cis-window `coloc.abf` harmonization across all 144 loci.
- `compute_multicell_ld.R` — PLINK 1.9 signed pairwise LD extraction for multi-cell lead SNPs (set `PLINK_BIN` if `plink` is not on `PATH`).
- `query_druggability_opentargets.py` — Live Open Targets Platform v4 GraphQL + ChEMBL `/mechanism.json` query across all 71 genes (requires internet access).
- `extract_scrna_cellchat.R` — Four-cohort scRNA-seq enrichment (with Yanai $\tau$) and full-network GBM CellChat extraction.

---

## 2. Benchmarks, Fine-Mapping, Stress Tests & Runtime (`02_benchmarks/`)

```bash
# Reproduce Table 1 mean (SD) and 11 paired two-sided t-tests (df = 9) in < 1 s
python reproducibility/02_benchmarks/compute_table1_stats.py

# Full 10-replicate real-1000G SNP-level LD benchmark (75,020 tests across 6 methods)
python reproducibility/02_benchmarks/run_snp_level_benchmark.py

# Four non-ideal stress tests (A: pure null, B: partial causal, C: antagonistic, D: N_eQTL gradient)
python reproducibility/02_benchmarks/run_stress_tests.py

# Isolated-process wall-clock runtime, peak RSS memory, and O(C) scaling benchmarks
python reproducibility/02_benchmarks/benchmark_runtime_memory.py
```

Scripts requiring local 1000G Phase 3 EUR PLINK genotypes (`CJCI_EXTERNAL_DATA_DIR`):
- `extract_1kg_ld_blocks.py` — Regenerates `data/benchmark/real_1kg_ld_blocks.npz` from 1000G EUR `.bed/.bim/.fam`.
- `run_coloc_susie_verification.R` — Multi-signal `coloc.susie` fine-mapping and `estimate_s_rss()` diagnostics across confirmed, co-regulated, boundary, and negative-control loci.

---

## 3. Publication Figures (`03_figures/`)

All 12 manuscript figures (Graphical Abstract, Main Figures 1–5, Supplementary Figures S1–S6) can be reproduced directly from `data/` into `outputs/figures/`:

```bash
# Python figures (Graphical Abstract, Figure 1, Supplementary Figure S6)
python reproducibility/03_figures/plot_graphical_abstract.py
python reproducibility/03_figures/plot_fig1_schematic.py
python reproducibility/03_figures/plot_figS6_stress_and_runtime.py

# R figures (Main Figures 2–5 and Supplementary Figures S1–S5)
Rscript reproducibility/03_figures/plot_main_figures_2_to_5.R
Rscript reproducibility/03_figures/plot_supp_figures_s1_to_s5.R
```

All vector PDFs embed `Arial` (and `STIX Sans` math in matplotlib) per *Briefings in Bioinformatics* / Oxford University Press production specifications.
