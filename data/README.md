# Data Provenance and Dictionary

All files in `data/` are de-identified, publicly derived summary statistics, reference linkage disequilibrium (LD) correlation blocks, and precomputed benchmark/discovery tables (~8.5 MB total). No individual-level clinical or genotype records are included.

## 1. `data/glioma/` — Harmonized Glioma Discovery & Multi-Omics Inputs

| File | Rows | Description & Primary Provenance |
| :--- | ---: | :--- |
| `cjci_input_144.csv` | 144 | Ascertained brain cell-type MR loci ($P_{\text{MR}} < 0.005$) harmonized with full cis-window `coloc.abf` Bayes factors ($\log\mathrm{BF}_{43}$, $\mathrm{PP.H0}\text{–}\mathrm{PP.H4}$) across Bryois et al. 2022 (8 cell types, $N=192$) and Melin et al. 2017 glioma GWAS (`all_glioma`, `GBM`, `non_GBM`). |
| `mr_all_10924.csv` | 10,924 | Complete genome-wide single-cell MR summary table across all 8 brain cell types and 3 glioma phenotypes used for exact $\mathcal{O}(C)$ ascertainment calibration. |
| `multicell_lead_snp_ld.csv` | 118 | Effect-allele-aligned signed pairwise LD correlation ($r_{\text{signed}}$, $r^2$) from 1000 Genomes Phase 3 EUR for lead cis-eQTL SNPs within all multi-cell blocks. |
| `coloc_all144.csv` | 144 | Full cis-window `coloc.abf` output table (including $p_{12} = 5\times 10^{-5}$ prior sensitivity). |
| `scrna_all71_summary.csv` | 71 | Gene-level scRNA-seq tumor-vs-normal enrichment and Yanai specificity index ($\bar{\tau}$) aggregated across 4 glioma cohorts (`GSE131928`, `GSE89567`, `GSE141982`, `GSE117891`). |
| `scrna_all71_by_dataset.csv` | 238 | Cohort-stratified single-cell differential expression statistics for all 71 candidate genes. |
| `cellchat_centrality_all71.csv` | 71 | Full-network GBM CellChat ligand–receptor centrality scores across all signaling pathways (`GSE131928`). |
| `cellchat_all_sig_pairs_GBM.csv` | 2,555 | Significant GBM CellChat cell–cell communication interactions used for network centrality and Supplementary Fig. S4. |
| `druggability_opentargets_all71.csv` | 71 | Open Targets Platform v4 target tractability buckets, clinical drug counts, and tiered/strict/broad druggability scores across all 71 candidate genes. |
| `uncalibrated_naive_baseline_cpp.csv` | 144 | Uncalibrated naive cross-cell borrowing posterior probabilities for real-data ablation comparison in Figure 3b. |
| `sparse_annotation_baseline_tps.csv` | 71 | Sparse-annotation baseline TPS ranks for multi-omics rank-shift comparison in Figure 5b. |

## 2. `data/benchmark/` — Real 1000 Genomes EUR Cis-LD Blocks

| File | Description |
| :--- | :--- |
| `real_1kg_ld_blocks.npz` | Compressed NumPy archive containing 20 real 200-SNP European cis-LD correlation matrices ($R_{200\times 200}$) and allele frequencies extracted from 1000 Genomes Phase 3 EUR for realistic SNP-level simulation and stress-test benchmarks. |
| `real_1kg_ld_blocks_summary.csv` | Chromosomal coordinates, SNP counts, and LD structure metrics for the 20 extracted 1000G EUR blocks. |

## 3. `data/precomputed/` — Reference Outputs for Direct Table & Figure Reproduction

Contains the precomputed CSV and JSON outputs from the glioma discovery run, 10-replicate SNP-level simulation benchmark, Table 1 paired $t$-tests, `coloc.susie` multi-signal fine-mapping verification, 4 non-ideal stress tests (A–D), and isolated-process runtime/memory scaling benchmarks. Every figure script in `reproducibility/03_figures/` reads directly from `data/` by default and can optionally read newly generated outputs via environment variable or CLI arguments.
