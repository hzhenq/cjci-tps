# `cjci-tps` (v1.0.0)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org/)
[![Release](https://img.shields.io/badge/Release-v1.0.0-0F766E.svg)](https://github.com/hzhenq/cjci-tps/releases/tag/v1.0.0)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25156243.svg)](https://doi.org/10.5281/zenodo.25156243)

**Cell-type-resolved Joint Causal Inference (`cJCI`) and Four-Dimensional Target Prioritization Scoring (`TPS`)**

Official software package and full reproducibility suite accompanying the *Briefings in Bioinformatics* Problem Solving Protocol:

> *Cell-type-resolved joint causal inference (cJCI) with target prioritization scoring (TPS): an LD-aware hierarchical Bayesian framework for discovering therapeutically targetable glioma genes from single-cell eQTL*

---

## Overview

When multiple brain cell types share identical or high-linkage-disequilibrium (LD) cis-eQTL instruments evaluated against a single disease GWAS, naive cross-cell Mendelian randomization (MR) borrowing duplicates shared GWAS sampling noise and inflates false positives to 88.2%.

`cjci-tps` resolves this bottleneck through four unified methodological components:

1. **Cell-Type Scale-Invariant Wald $Z$-Score Minimal Sufficient Statistics**: Eliminates single-cell expression dropout and inverse-normal transformation (INT) scale distortion across cell types via $W_{gp} = \mathbf{1}^\top \mathbf{R}_{\text{err}, gp}^{-1}\mathbf{1}$, $B_{gp} = \mathbf{1}^\top \mathbf{R}_{\text{err}, gp}^{-1}\mathbf{z}_{gp}$, and $\tilde{Z}_{gp} = B_{gp}/\sqrt{W_{gp}}$.
2. **Effect-Allele-Aligned Signed-LD Shared-GWAS Error Covariance ($\mathbf{R}_{\text{err}, gp}$)**: Compresses effective test counts on high-LD shared haplotypes (cutting shared-SNP multi-cell false positives 68-fold from 88.2% to 1.3%) while preserving full multi-cell statistical power (+22.1 percentage points over sequential MR+coloc) on independent cis-eQTLs ($r^2 < 0.10$).
3. **Calibrated Three-State Model ($H_0 / H_3 / H_4$) with Exact $\mathcal{O}(C)$ Full-Genome Ascertainment Calibration**: Integrates MR with data-only colocalization Bayes factors ($\log \mathrm{BF}_{43}$) and genome-wide unselected testing counts across all $C$ cell types, delivered in dual PyMC NUTS implementations:
   - **Conservative (`fit_cjci_conservative`)**: Spike-and-slab active scale with weakly regularized cell-type random effects $u_c$.
   - **Extended (`fit_cjci_extended`)**: 61-point quantile-quadrature-marginalized Regularized Horseshoe active prior with $\mathrm{LKJ}(\eta=2)$ Cholesky-correlated cell-type covariance.
4. **Causally Gated Zero-Anchored 4D Target Prioritization Score (`compute_tps`)**: Integrates causal posterior support (0.40), Yanai-$\tau$-weighted single-cell expression specificity (0.25), full-network CellChat communication centrality (0.15), and OpenTargets v4 tiered druggability (0.20), with built-in structured weight-perturbation and 1,000-draw Dirichlet Monte Carlo stability checks.

---

## Installation

We recommend Python 3.11 in an isolated conda or virtual environment:

```bash
git clone https://github.com/hzhenq/cjci-tps.git
cd cjci-tps
pip install -e ".[dev,figures]"
```

Run the unit test suite to verify the installation:

```bash
pytest tests -v
```

---

## Quickstart

### Command-Line Interface (`cjci-run`)

Run full dual-model cJCI on the bundled glioma brain cis-eQTL discovery dataset (10,924 genome-wide MR tests; 144 ascertained loci across 8 brain cell types; ~2.1 min on Apple Silicon, <625 MB RAM):

```bash
cjci-run \
  --input data/glioma/cjci_input_144.csv \
  --mr-all data/glioma/mr_all_10924.csv \
  --ld data/glioma/multicell_lead_snp_ld.csv \
  --out-dir outputs/cjci_quickstart
```

Use `--skip-extended` for rapid Conservative-only screening (~9 s).

### Python API

```python
import pandas as pd
from cjci import (
    load_cell_background_stats,
    load_ld_lookup,
    fit_cjci_conservative,
    fit_cjci_extended,
    compute_tps,
    run_weight_sensitivity,
)

# 1. Load ascertained loci, genome-wide MR background, and signed-LD lookup
df = pd.read_csv("data/glioma/cjci_input_144.csv")
bg = load_cell_background_stats("data/glioma/mr_all_10924.csv", df)
ld = load_ld_lookup("data/glioma/multicell_lead_snp_ld.csv")

# 2. Fit dual-model cJCI
res_cons, u_df, meta_cons = fit_cjci_conservative(df, bg_df=bg, ld_lookup=ld)
res_ext, meta_ext = fit_cjci_extended(df, bg_df=bg, ld_lookup=ld)

# 3. Compute causally gated 4D TPS and weight-perturbation stability
tps_in = pd.read_csv("data/precomputed/glioma_tps_confirmed_targets.csv")
tps_ranked = compute_tps(tps_in)
schemes, rank_matrix, mc_stats = run_weight_sensitivity(tps_ranked, n_dirichlet=1000)
```

---

## Repository Structure

```text
cjci-tps/
├── src/cjci/                  # Installable Python package (`cjci-tps` v1.0.0)
│   ├── ld_covariance.py       # Signed-LD error covariance, sufficient stats, exact coloc.abf
│   ├── model.py               # Conservative & Extended cJCI PyMC NUTS models
│   ├── tps.py                 # Zero-anchored 4D TPS & Dirichlet MC rank stability
│   └── cli.py                 # `cjci-run` command-line interface
├── tests/                     # Automated unit & mathematical verification tests
├── data/                      # Public summary statistics, 1000G EUR LD blocks, & reference outputs
│   ├── glioma/                # Harmonized 144-locus inputs, 10,924 MR tests, LD, scRNA, CellChat, OpenTargets
│   ├── benchmark/             # 20 real 1000G EUR cis-LD blocks (5.3 MB .npz)
│   └── precomputed/           # Reference benchmark, stress-test, fine-mapping, & discovery tables
└── reproducibility/           # Complete manuscript reproduction scripts
    ├── 01_glioma_application/ # Harmonization, LD, scRNA/CellChat, OpenTargets, cJCI, TPS
    ├── 02_benchmarks/         # 1000G SNP-level benchmark, coloc.susie, stress tests A-D, runtime scaling
    └── 03_figures/            # All 12 publication figures (Graphical Abstract, Figs 1-5, Figs S1-S6)
```

See [data/README.md](data/README.md) for data provenance and schemas, and [reproducibility/README.md](reproducibility/README.md) for step-by-step commands to reproduce every benchmark, table, and figure in the manuscript.

---

## Primary Data Sources

All analyses rely exclusively on publicly available summary statistics and reference cohorts:

- **Brain single-cell cis-eQTLs**: Bryois et al., *Nat Neurosci* 2022 (`10.5281/zenodo.7276971`)
- **Glioma GWAS**: Melin et al., *Nat Genet* 2017 (`all_glioma`, `GBM`, `non_GBM`)
- **LD reference panel**: 1000 Genomes Project Phase 3 European (EUR)
- **Glioma scRNA-seq cohorts**: NCBI GEO `GSE131928`, `GSE89567`, `GSE141982`, `GSE117891`
- **Target tractability**: Open Targets Platform v4

---

## Software Environment (Verified Reference)

- **Python**: 3.11.15 (`pymc` 5.28.5, `pytensor` 2.38.3, `arviz` 0.23.4, `numpy` 2.4.6, `pandas` 3.0.5, `scipy` 1.17.1, `matplotlib` >= 3.8)
- **R** *(optional, for `coloc`/`susieR` verification and R figures)*: 4.5.3 (`coloc` 5.2.3, `susieR` 0.14.2, `ggplot2` 4.0.3, `data.table` 1.18.4, `patchwork`, `ggrepel`, `scales`, `svglite`)
- **PLINK** *(optional, only for regenerating raw 1000G LD matrices)*: PLINK 1.9

---

## Citation

If you use `cjci-tps` in your work, please cite this software (see [CITATION.cff](CITATION.cff)) and the accompanying manuscript:

> He Z, Zhang J, Zhou Z, Mou Y. *Cell-type-resolved joint causal inference (cJCI) with target prioritization scoring (TPS): an LD-aware hierarchical Bayesian framework for discovering therapeutically targetable glioma genes from single-cell eQTL*. *Briefings in Bioinformatics* (submitted, 2026). Software archive: https://doi.org/10.5281/zenodo.25156243 (GitHub: https://github.com/hzhenq/cjci-tps)

## Authors

- **Zhenqiang He, MD, PhD**<sup>1#</sup>
- **Jie Zhang, BSN, RN**<sup>2#</sup>
- **Zhihuan Zhou, PhD**<sup>1*</sup>
- **Yonggao Mou, MD, PhD**<sup>1*</sup>

<sup>1</sup> Department of Neurosurgery/Neuro-oncology, State Key Laboratory of Oncology in South China, Guangdong Provincial Clinical Research Center for Cancer, Sun Yat-sen University Cancer Center, Guangzhou 510060, P. R. China.  
<sup>2</sup> Department of Gastric Surgery, State Key Laboratory of Oncology in South China, Guangdong Provincial Clinical Research Center for Cancer, Sun Yat-sen University Cancer Center, Guangzhou 510060, P. R. China.  
<sup>#</sup> Equal contribution. <sup>*</sup> Corresponding authors.

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.
