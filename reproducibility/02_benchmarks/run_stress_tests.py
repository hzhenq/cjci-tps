#!/usr/bin/env python3
"""Four non-ideal & model-misspecification stress tests on real 1000G EUR cis-LD blocks:
  - Stress Test A: Global pure null negative control (5 reps x 7,506 tests)
  - Stress Test B: Heterogeneous partial-causal 4-cell blocks (1 causal + 3 null bystanders)
  - Stress Test C: Balanced antagonistic opposite-sign multi-cell blocks (2 positive + 2 negative)
  - Stress Test D: Weak-instrument eQTL sample-size gradient (N_eQTL in {100, 192, 500})
"""
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import cjci as cjci_mod

REPO_ROOT = Path(__file__).resolve().parents[2]
BENCH_DATA = REPO_ROOT / "data" / "benchmark"
OUT_DIR = REPO_ROOT / "outputs" / "benchmarks"
OUT_DIR.mkdir(parents=True, exist_ok=True)

spec_b = importlib.util.spec_from_file_location("bench_mod", Path(__file__).resolve().parent / "run_snp_level_benchmark.py")
bench_mod = importlib.util.module_from_spec(spec_b)
spec_b.loader.exec_module(bench_mod)

CELLS = [f"Cell{c}" for c in range(5)]
P_THRESH = 0.005
N_GWAS = 24352.0
S_CASE = 6183.0 / 24352.0
N_REPS = 5


def compute_bh_fdr(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    order = np.argsort(pvals)
    ranks = np.arange(1, n + 1, dtype=float)
    fdr_raw = pvals[order] * n / ranks
    fdr_mon = np.minimum.accumulate(fdr_raw[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.minimum(fdr_mon, 1.0)
    return out


def run_six_methods(sel_df: pd.DataFrame, bg_df: pd.DataFrame, ld_lookup: dict, n_tot: int, seed: int):
    """Run all 6 methods identically on an ascertained stress-test genome."""
    df = sel_df.copy().reset_index(drop=True)
    if len(df) == 0:
        return df, {"cons_div": 0, "ext_div": 0}

    r_cons, _, m_cons = cjci_mod.fit_cjci_conservative(
        df, bg_df=bg_df, ld_lookup=ld_lookup, slab_sd=0.45,
        draws=500, tune=500, chains=2, seed=seed
    )
    r_ext, m_ext = cjci_mod.fit_cjci_extended(
        df, bg_df=bg_df, ld_lookup=ld_lookup,
        draws=500, tune=500, chains=2, seed=seed
    )
    sel_naive = df.copy()
    sel_naive["lead_snp"] = [f"INDEP_{i}" for i in range(len(sel_naive))]
    zero_ld = {}
    for _, grp in sel_naive.groupby(["gene", "phenotype"]):
        s_list = grp["lead_snp"].tolist()
        for a in range(len(s_list)):
            for b_i in range(a + 1, len(s_list)):
                zero_ld[(s_list[a], s_list[b_i])] = 0.0
                zero_ld[(s_list[b_i], s_list[a])] = 0.0
    r_naive, _, _ = cjci_mod.fit_cjci_conservative(
        sel_naive, bg_df=bg_df, ld_lookup=zero_ld, slab_sd=0.45,
        draws=500, tune=500, chains=2, seed=seed
    )
    p_intact, _ = bench_mod.fit_intact_exact(df, n_tot)
    pred_seq = ((df["fdr"].values < 0.05) & (df["PP.H4"].values > 0.75)).astype(float)

    df["p_cJCI_Cons"] = r_cons["CPP_cons"].values
    df["p_cJCI_Ext"] = r_ext["CPP_ext"].values
    df["p_Naive_Indep"] = r_naive["CPP_cons"].values
    df["p_INTACT"] = p_intact
    df["p_Sequential"] = pred_seq
    df["p_coloc"] = df["PP.H4"].values
    df["W_eff"] = r_cons["W_eff_block"].values
    return df, {"cons_div": int(m_cons.get("divergences", 0)), "ext_div": int(m_ext.get("divergences", 0)), "alpha0": float(m_cons.get("alpha_0_mean", np.nan))}


def build_bg_df(all_cells, all_ses, sel_df):
    arr_c = np.array(all_cells)
    arr_s = np.array(all_ses)
    sel_cnt = sel_df.groupby("cell_type").size().to_dict() if len(sel_df) else {}
    rows = []
    for c in CELLS:
        mask = (arr_c == c)
        nt = int(mask.sum())
        ns = int(sel_cnt.get(c, 0))
        rows.append({
            "cell_type": c,
            "n_tested": nt,
            "n_selected": ns,
            "n_unselected": nt - ns,
            "median_se": float(np.median(arr_s[mask])) if nt > 0 else 0.08,
        })
    return pd.DataFrame(rows)


def sim_block_helper(rng, R_blocks, L_blocks, maf_blocks, n_eqtl, gene_id, regime, cell_subset,
                     causal_e_snps, ncp_e_list, gwas_causal_snps, gwas_ncp_list, true_causal_flags,
                     all_pvals, all_cells, all_ses, sel_records, ld_lookup):
    bi = int(rng.integers(0, len(R_blocks)))
    R, L, maf = R_blocks[bi], L_blocks[bi], maf_blocks[bi]
    m = R.shape[0]
    se_e = 1.0 / np.sqrt(2.0 * maf * (1.0 - maf) * n_eqtl)
    se_g = 1.0 / np.sqrt(2.0 * maf * (1.0 - maf) * N_GWAS * S_CASE * (1.0 - S_CASE))

    mu_g = np.zeros(m)
    for jg, dg in zip(gwas_causal_snps, gwas_ncp_list):
        mu_g += dg * R[:, jg]
    z_g = mu_g + L @ rng.standard_normal(m)
    b_g = z_g * se_g

    blk_snps = []
    for ci, ct in enumerate(cell_subset):
        je = causal_e_snps[ci]
        de = ncp_e_list[ci]
        z_e = de * R[:, je] + L @ rng.standard_normal(m)
        b_e = z_e * se_e
        lead_j = int(np.argmax(np.abs(z_e)))
        be_l, se_el = float(b_e[lead_j]), float(se_e[lead_j])
        bo_l, se_ol = float(b_g[lead_j]), float(se_g[lead_j])
        mr_b = bo_l / be_l
        mr_se = abs(se_ol / be_l)
        mr_p = float(2.0 * stats.norm.sf(abs(mr_b / mr_se)))
        all_pvals.append(mr_p)
        all_cells.append(ct)
        all_ses.append(mr_se)
        if mr_p < P_THRESH:
            pph3, pph4, lbf43 = bench_mod.exact_coloc_abf(b_e, se_e, b_g, se_g)
            sn = f"B{bi}_{gene_id}_C{ci}_S{lead_j}"
            blk_snps.append((sn, lead_j))
            sel_records.append({
                "gene": gene_id, "cell_type": ct, "phenotype": "GBM",
                "regime": regime, "true_causal": int(true_causal_flags[ci]),
                "lead_snp": sn, "beta_exposure": be_l, "beta_outcome": bo_l,
                "F": float((be_l / se_el) ** 2), "mr_b": mr_b, "mr_se": mr_se,
                "mr_p": mr_p, "PP.H3": pph3, "PP.H4": pph4, "log_BF_43": lbf43,
                "p_idx": len(all_pvals) - 1,
            })
    for a in range(len(blk_snps)):
        for b_i in range(a + 1, len(blk_snps)):
            sa, ja = blk_snps[a]
            sb, jb = blk_snps[b_i]
            r_ab = float(R[ja, jb])
            ld_lookup[(sa, sb)] = r_ab
            ld_lookup[(sb, sa)] = r_ab


def add_null_background(rng, R_blocks, L_blocks, maf_blocks, n_eqtl, n_indep_null_genes, n_shared_null_genes,
                        all_pvals, all_cells, all_ses, sel_records, ld_lookup, e_ncp_scale=1.0):
    n_blk, m = R_blocks.shape[0], R_blocks.shape[1]
    # Single-cell pure nulls
    for g in range(n_indep_null_genes):
        bi = int(rng.integers(0, n_blk))
        R, L, maf = R_blocks[bi], L_blocks[bi], maf_blocks[bi]
        se_e = 1.0 / np.sqrt(2.0 * maf * (1.0 - maf) * n_eqtl)
        se_g = 1.0 / np.sqrt(2.0 * maf * (1.0 - maf) * N_GWAS * S_CASE * (1.0 - S_CASE))
        e_snps = bench_mod.pick_indep_snps(R, 5, r2_max=0.10, rng=rng)
        z_g = L @ rng.standard_normal(m)
        b_g = z_g * se_g
        blk_snps = []
        for ci, ct in enumerate(CELLS):
            je = e_snps[ci]
            de = float(rng.uniform(4.5, 7.5) * e_ncp_scale) * (1.0 if rng.random() < 0.5 else -1.0)
            if np.max(np.abs(z_g)) < 2.807033:
                mr_se_approx = float(se_g[je] / (abs(de) * se_e[je]))
                all_pvals.append(max(float(2.0 * stats.norm.sf(abs(z_g[je]))), 0.0051))
                all_cells.append(ct)
                all_ses.append(mr_se_approx)
                continue
            z_e = de * R[:, je] + L @ rng.standard_normal(m)
            b_e = z_e * se_e
            lead_j = int(np.argmax(np.abs(z_e)))
            be_l, bo_l = float(b_e[lead_j]), float(b_g[lead_j])
            mr_b = bo_l / be_l
            mr_se = abs(float(se_g[lead_j]) / be_l)
            mr_p = float(2.0 * stats.norm.sf(abs(mr_b / mr_se)))
            all_pvals.append(mr_p)
            all_cells.append(ct)
            all_ses.append(mr_se)
            if mr_p < P_THRESH:
                pph3, pph4, lbf43 = bench_mod.exact_coloc_abf(b_e, se_e, b_g, se_g)
                sn = f"B{bi}_NullInd_{g}_C{ci}_S{lead_j}"
                blk_snps.append((sn, lead_j))
                sel_records.append({
                    "gene": f"NullInd_{g}", "cell_type": ct, "phenotype": "GBM",
                    "regime": "null_single", "true_causal": 0, "lead_snp": sn,
                    "beta_exposure": be_l, "beta_outcome": bo_l,
                    "F": float((be_l / se_e[lead_j]) ** 2), "mr_b": mr_b, "mr_se": mr_se,
                    "mr_p": mr_p, "PP.H3": pph3, "PP.H4": pph4, "log_BF_43": lbf43,
                    "p_idx": len(all_pvals) - 1,
                })
        for a in range(len(blk_snps)):
            for b_i in range(a + 1, len(blk_snps)):
                sa, ja = blk_snps[a]
                sb, jb = blk_snps[b_i]
                ld_lookup[(sa, sb)] = float(R[ja, jb])
                ld_lookup[(sb, sa)] = float(R[ja, jb])

    # 4-cell shared-SNP pure nulls
    for g in range(n_shared_null_genes):
        bi = int(rng.integers(0, n_blk))
        R, L, maf = R_blocks[bi], L_blocks[bi], maf_blocks[bi]
        se_e = 1.0 / np.sqrt(2.0 * maf * (1.0 - maf) * n_eqtl)
        se_g = 1.0 / np.sqrt(2.0 * maf * (1.0 - maf) * N_GWAS * S_CASE * (1.0 - S_CASE))
        j_shared = int(rng.integers(0, m))
        z_g = L @ rng.standard_normal(m)
        b_g = z_g * se_g
        blk_snps = []
        for ci, ct in enumerate(CELLS[:4]):
            de = float(rng.uniform(5.0, 8.0) * e_ncp_scale)
            if np.max(np.abs(z_g)) < 2.807033:
                all_pvals.append(max(float(2.0 * stats.norm.sf(abs(z_g[j_shared]))), 0.0051))
                all_cells.append(ct)
                all_ses.append(float(se_g[j_shared] / (abs(de) * se_e[j_shared])))
                continue
            z_e = de * R[:, j_shared] + L @ rng.standard_normal(m)
            b_e = z_e * se_e
            lead_j = int(np.argmax(np.abs(z_e)))
            be_l, bo_l = float(b_e[lead_j]), float(b_g[lead_j])
            mr_b = bo_l / be_l
            mr_se = abs(float(se_g[lead_j]) / be_l)
            mr_p = float(2.0 * stats.norm.sf(abs(mr_b / mr_se)))
            all_pvals.append(mr_p)
            all_cells.append(ct)
            all_ses.append(mr_se)
            if mr_p < P_THRESH:
                pph3, pph4, lbf43 = bench_mod.exact_coloc_abf(b_e, se_e, b_g, se_g)
                sn = f"B{bi}_NullSh_{g}_C{ci}_S{lead_j}"
                blk_snps.append((sn, lead_j))
                sel_records.append({
                    "gene": f"NullSh_{g}", "cell_type": ct, "phenotype": "GBM",
                    "regime": "null_shared_snp", "true_causal": 0, "lead_snp": sn,
                    "beta_exposure": be_l, "beta_outcome": bo_l,
                    "F": float((be_l / se_e[lead_j]) ** 2), "mr_b": mr_b, "mr_se": mr_se,
                    "mr_p": mr_p, "PP.H3": pph3, "PP.H4": pph4, "log_BF_43": lbf43,
                    "p_idx": len(all_pvals) - 1,
                })
        for a in range(len(blk_snps)):
            for b_i in range(a + 1, len(blk_snps)):
                sa, ja = blk_snps[a]
                sb, jb = blk_snps[b_i]
                ld_lookup[(sa, sb)] = float(R[ja, jb])
                ld_lookup[(sb, sa)] = float(R[ja, jb])


def finalize_genome(all_pvals, all_cells, all_ses, sel_records):
    p_arr = np.array(all_pvals, dtype=float)
    fdr_all = compute_bh_fdr(p_arr)
    sel_df = pd.DataFrame(sel_records)
    if len(sel_df):
        sel_df["fdr"] = fdr_all[sel_df["p_idx"].values]
        sel_df = sel_df.drop(columns=["p_idx"])
    bg_df = build_bg_df(all_cells, all_ses, sel_df)
    return sel_df, bg_df, len(all_pvals)


def run_stress_A_global_null(R_blocks, L_blocks, maf_blocks):
    """Stress Test A: 100% pure null genome (0 causal genes out of 7,502 tests)."""
    print("\n=== STRESS TEST A: GLOBAL PURE NULL (5 reps x 7,502 tests = 37,510 loci) ===")
    rows = []
    for rep in range(N_REPS):
        rng = np.random.default_rng(31000 + rep * 37)
        all_pvals, all_cells, all_ses, sel_records, ld_lookup = [], [], [], [], {}
        # 1,100 single-cell null genes (5,500) + 500 shared-SNP 4-cell null genes (2,000) + 2 single null = 7,502
        add_null_background(rng, R_blocks, L_blocks, maf_blocks, 192.0, 1100, 500,
                            all_pvals, all_cells, all_ses, sel_records, ld_lookup)
        # Add 2 H3 pure-confounded 3-cell blocks for realism (still 0 true causal!)
        for g in range(2):
            bi = int(rng.integers(0, len(R_blocks)))
            je, jg = bench_mod.pick_ld_pair(R_blocks[bi], 0.45, 0.78, rng)
            sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], 192.0,
                             f"H3Null_{g}", "H3_confounded", CELLS[:3], [je]*3, [6.5]*3, [jg], [5.5], [0]*3,
                             all_pvals, all_cells, all_ses, sel_records, ld_lookup)
        sel_df, bg_df, n_tot = finalize_genome(all_pvals, all_cells, all_ses, sel_records)
        df_r, diag = run_six_methods(sel_df, bg_df, ld_lookup, n_tot, seed=310 + rep)
        for mname, col, thr in [
            ("cJCI_Conservative", "p_cJCI_Cons", 0.50),
            ("cJCI_Extended", "p_cJCI_Ext", 0.50),
            ("Naive_Indep_cJCI", "p_Naive_Indep", 0.50),
            ("INTACT", "p_INTACT", 0.50),
            ("Sequential_MR_coloc", "p_Sequential", 0.50),
            ("coloc_PPH4_075", "p_coloc", 0.75),
        ]:
            calls = (df_r[col].values > thr) if mname != "Sequential_MR_coloc" else (df_r[col].values >= 0.5)
            sh_mask = (df_r["regime"] == "null_shared_snp").values
            rows.append({
                "rep": rep, "method": mname, "n_tested": n_tot, "n_ascertained": len(df_r),
                "n_false_positives": int(calls.sum()),
                "genome_wide_FPR": float(calls.sum() / n_tot),
                "ascertained_FPR": float(calls.mean()) if len(df_r) else 0.0,
                "shared_snp_FPR": float(calls[sh_mask].mean()) if sh_mask.sum() else 0.0,
                "alpha0_cons": diag["alpha0"],
                "cons_div": diag["cons_div"], "ext_div": diag["ext_div"],
            })
    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "stress_A_global_null.csv", index=False)
    print(out.groupby("method")[["n_false_positives", "genome_wide_FPR", "ascertained_FPR", "shared_snp_FPR"]].agg(["mean", "std"]).to_string())
    return out


def run_stress_B_partial_causal(R_blocks, L_blocks, maf_blocks):
    """
    Stress Test B: Heterogeneous 4-cell blocks (ONLY 1 cell causal H4 + 3 bystander cells null H0 in the same gene!)
    Tested under independent cis-eQTLs (r^2 < 0.1) so bystander cells carry independent null variants in the same locus!
    """
    print("\n=== STRESS TEST B: HETEROGENEOUS 1-CAUSAL + 3-NULL MULTI-CELL BLOCKS (5 reps) ===")
    rows = []
    for rep in range(N_REPS):
        rng = np.random.default_rng(32000 + rep * 41)
        all_pvals, all_cells, all_ses, sel_records, ld_lookup = [], [], [], [], {}
        add_null_background(rng, R_blocks, L_blocks, maf_blocks, 192.0, 950, 400,
                            all_pvals, all_cells, all_ses, sel_records, ld_lookup)
        # Standard strong single-cell causal anchors (15 genes) so global priors reflect realistic discovery scan
        for g in range(15):
            bi = int(rng.integers(0, len(R_blocks)))
            j0 = int(rng.integers(0, 200))
            sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], 192.0,
                             f"Anchor_{g}", "causal_anchor", [CELLS[g % 5]], [j0], [6.5], [j0], [5.8], [1],
                             all_pvals, all_cells, all_ses, sel_records, ld_lookup)
        # 25 Heterogeneous 4-cell blocks: Cell0 is truly causal (GWAS causal = je_0, ncp=5.0),
        # while Cell1..Cell3 carry independent cis-eQTLs (r^2 < 0.10) with ZERO direct GWAS effect!
        for g in range(25):
            bi = int(rng.integers(0, len(R_blocks)))
            snps = bench_mod.pick_indep_snps(R_blocks[bi], 4, r2_max=0.10, rng=rng)
            sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], 192.0,
                             f"Partial1of4_{g}", "partial_1of4_indep", CELLS[:4],
                             snps, [6.5, 6.5, 6.5, 6.5], [snps[0]], [5.2], [1, 0, 0, 0],
                             all_pvals, all_cells, all_ses, sel_records, ld_lookup)
        sel_df, bg_df, n_tot = finalize_genome(all_pvals, all_cells, all_ses, sel_records)
        df_r, diag = run_six_methods(sel_df, bg_df, ld_lookup, n_tot, seed=320 + rep)

        pm = (df_r["regime"] == "partial_1of4_indep").values
        pm_pos = pm & (df_r["true_causal"].values == 1)
        pm_byst = pm & (df_r["true_causal"].values == 0)
        for mname, col, thr in [
            ("cJCI_Conservative", "p_cJCI_Cons", 0.50),
            ("cJCI_Extended", "p_cJCI_Ext", 0.50),
            ("Naive_Indep_cJCI", "p_Naive_Indep", 0.50),
            ("INTACT", "p_INTACT", 0.50),
            ("Sequential_MR_coloc", "p_Sequential", 0.50),
            ("coloc_PPH4_075", "p_coloc", 0.75),
        ]:
            calls = (df_r[col].values > thr) if mname != "Sequential_MR_coloc" else (df_r[col].values >= 0.5)
            rows.append({
                "rep": rep, "method": mname,
                "n_causal_asc": int(pm_pos.sum()),
                "n_bystander_asc": int(pm_byst.sum()),
                "partial_causal_recall": float(calls[pm_pos].mean()) if pm_pos.sum() else np.nan,
                "bystander_null_FPR": float(calls[pm_byst].mean()) if pm_byst.sum() else 0.0,
                "overall_AUROC": bench_mod.roc_auc_score(df_r["true_causal"].values, df_r[col].values),
                "cons_div": diag["cons_div"], "ext_div": diag["ext_div"],
            })
    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "stress_B_partial_causal.csv", index=False)
    print(out.groupby("method")[["partial_causal_recall", "bystander_null_FPR", "overall_AUROC"]].agg(["mean", "std"]).to_string())
    return out


def run_stress_C_antagonistic(R_blocks, L_blocks, maf_blocks):
    """
    Stress Test C: Antagonistic (Opposite-Sign) Multi-Cell Causal Blocks (2 positive + 2 negative causal cells)
    Directly violates cJCI's shared-sign eta_gp * 1_K assumption!
    """
    print("\n=== STRESS TEST C: ANTAGONISTIC OPPOSITE-SIGN MULTI-CELL CAUSAL BLOCKS (5 reps) ===")
    rows = []
    for rep in range(N_REPS):
        rng = np.random.default_rng(33000 + rep * 43)
        all_pvals, all_cells, all_ses, sel_records, ld_lookup = [], [], [], [], {}
        add_null_background(rng, R_blocks, L_blocks, maf_blocks, 192.0, 950, 400,
                            all_pvals, all_cells, all_ses, sel_records, ld_lookup)
        for g in range(15):
            bi = int(rng.integers(0, len(R_blocks)))
            j0 = int(rng.integers(0, 200))
            sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], 192.0,
                             f"Anchor_{g}", "causal_anchor", [CELLS[g % 5]], [j0], [6.5], [j0], [5.8], [1],
                             all_pvals, all_cells, all_ses, sel_records, ld_lookup)
        # 20 Antagonistic 4-cell blocks (4 independent SNPs; Cell0 & Cell1 have +4.2 GWAS effect, Cell2 & Cell3 have -4.2!)
        for g in range(20):
            bi = int(rng.integers(0, len(R_blocks)))
            snps = bench_mod.pick_indep_snps(R_blocks[bi], 4, r2_max=0.10, rng=rng)
            sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], 192.0,
                             f"Antag_{g}", "antagonistic_2pos_2neg", CELLS[:4],
                             snps, [6.5, 6.5, 6.5, 6.5], snps, [+4.2, +4.2, -4.2, -4.2], [1, 1, 1, 1],
                             all_pvals, all_cells, all_ses, sel_records, ld_lookup)
        # Also 20 Concordant 4-cell blocks (all +4.2) for direct head-to-head contrast!
        for g in range(20):
            bi = int(rng.integers(0, len(R_blocks)))
            snps = bench_mod.pick_indep_snps(R_blocks[bi], 4, r2_max=0.10, rng=rng)
            sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], 192.0,
                             f"Conc_{g}", "concordant_4pos", CELLS[:4],
                             snps, [6.5, 6.5, 6.5, 6.5], snps, [+4.2, +4.2, +4.2, +4.2], [1, 1, 1, 1],
                             all_pvals, all_cells, all_ses, sel_records, ld_lookup)

        sel_df, bg_df, n_tot = finalize_genome(all_pvals, all_cells, all_ses, sel_records)
        df_r, diag = run_six_methods(sel_df, bg_df, ld_lookup, n_tot, seed=330 + rep)

        am = (df_r["regime"] == "antagonistic_2pos_2neg").values
        cm = (df_r["regime"] == "concordant_4pos").values
        for mname, col, thr in [
            ("cJCI_Conservative", "p_cJCI_Cons", 0.50),
            ("cJCI_Extended", "p_cJCI_Ext", 0.50),
            ("Naive_Indep_cJCI", "p_Naive_Indep", 0.50),
            ("INTACT", "p_INTACT", 0.50),
            ("Sequential_MR_coloc", "p_Sequential", 0.50),
            ("coloc_PPH4_075", "p_coloc", 0.75),
        ]:
            calls = (df_r[col].values > thr) if mname != "Sequential_MR_coloc" else (df_r[col].values >= 0.5)
            rows.append({
                "rep": rep, "method": mname,
                "antagonistic_power": float(calls[am].mean()) if am.sum() else np.nan,
                "concordant_power": float(calls[cm].mean()) if cm.sum() else np.nan,
                "cons_div": diag["cons_div"], "ext_div": diag["ext_div"],
            })
    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "stress_C_antagonistic.csv", index=False)
    print(out.groupby("method")[["antagonistic_power", "concordant_power"]].agg(["mean", "std"]).to_string())
    return out


def run_stress_D_neql_gradient(R_blocks, L_blocks, maf_blocks):
    """
    Stress Test D: Weak-Instrument & eQTL Sample-Size Gradient (N_eQTL in {100, 192, 500}, 5 reps each).
    eQTL non-centrality scales naturally as sqrt(N_eQTL / 192)!
    """
    print("\n=== STRESS TEST D: WEAK-IV & eQTL SAMPLE SIZE GRADIENT (N_eQTL = 100, 192, 500; 5 reps each) ===")
    rows = []
    for n_eqtl in [100.0, 192.0, 500.0]:
        scale = float(np.sqrt(n_eqtl / 192.0))
        for rep in range(N_REPS):
            rng = np.random.default_rng(34000 + int(n_eqtl) * 100 + rep * 29)
            all_pvals, all_cells, all_ses, sel_records, ld_lookup = [], [], [], [], {}
            add_null_background(rng, R_blocks, L_blocks, maf_blocks, n_eqtl, 800, 400,
                                all_pvals, all_cells, all_ses, sel_records, ld_lookup, e_ncp_scale=scale)
            # H3 confounded (10 x 3 cells)
            for g in range(10):
                bi = int(rng.integers(0, len(R_blocks)))
                je, jg = bench_mod.pick_ld_pair(R_blocks[bi], 0.45, 0.78, rng)
                sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], n_eqtl,
                                 f"H3_{g}", "H3_confounded", CELLS[:3], [je]*3, [6.5*scale]*3, [jg], [5.5], [0]*3,
                                 all_pvals, all_cells, all_ses, sel_records, ld_lookup)
            # Single-cell strong causal (10)
            for g in range(10):
                bi = int(rng.integers(0, len(R_blocks)))
                j0 = int(rng.integers(0, 200))
                sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], n_eqtl,
                                 f"CStr_{g}", "causal_single_strong", [CELLS[g % 5]], [j0], [6.5*scale], [j0], [5.5], [1],
                                 all_pvals, all_cells, all_ses, sel_records, ld_lookup)
            # 4-cell shared-SNP moderate causal (10 x 4)
            for g in range(10):
                bi = int(rng.integers(0, len(R_blocks)))
                j0 = int(rng.integers(0, 200))
                sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], n_eqtl,
                                 f"CSh_{g}", "causal_shared_snp", CELLS[:4], [j0]*4, [6.5*scale]*4, [j0], [4.2], [1]*4,
                                 all_pvals, all_cells, all_ses, sel_records, ld_lookup)
            # 4-cell independent cis-eQTL weak causal (10 x 4)
            for g in range(10):
                bi = int(rng.integers(0, len(R_blocks)))
                snps = bench_mod.pick_indep_snps(R_blocks[bi], 4, r2_max=0.10, rng=rng)
                sim_block_helper(rng, R_blocks[bi:bi+1], L_blocks[bi:bi+1], maf_blocks[bi:bi+1], n_eqtl,
                                 f"CInd_{g}", "causal_indep_weak", CELLS[:4], snps, [6.0*scale]*4, snps, [3.3]*4, [1]*4,
                                 all_pvals, all_cells, all_ses, sel_records, ld_lookup)

            sel_df, bg_df, n_tot = finalize_genome(all_pvals, all_cells, all_ses, sel_records)
            df_r, diag = run_six_methods(sel_df, bg_df, ld_lookup, n_tot, seed=340 + rep)
            y = df_r["true_causal"].values
            sh_m = (df_r["regime"] == "null_shared_snp").values
            iw_m = (df_r["regime"] == "causal_indep_weak").values
            med_F = float(df_r["F"].median())
            for mname, col, thr in [
                ("cJCI_Conservative", "p_cJCI_Cons", 0.50),
                ("cJCI_Extended", "p_cJCI_Ext", 0.50),
                ("Naive_Indep_cJCI", "p_Naive_Indep", 0.50),
                ("INTACT", "p_INTACT", 0.50),
                ("Sequential_MR_coloc", "p_Sequential", 0.50),
                ("coloc_PPH4_075", "p_coloc", 0.75),
            ]:
                p = df_r[col].values
                calls = (p > thr) if mname != "Sequential_MR_coloc" else (p >= 0.5)
                rows.append({
                    "N_eQTL": int(n_eqtl), "rep": rep, "method": mname, "median_F": med_F,
                    "AUROC": bench_mod.roc_auc_score(y, p),
                    "AUPRC": bench_mod.average_precision_score(y, p),
                    "Overall_FPR": float(calls[y == 0].mean()) if (y == 0).sum() else 0.0,
                    "Shared_SNP_FPR": float(calls[sh_m].mean()) if sh_m.sum() else 0.0,
                    "Indep_Weak_Power": float(calls[iw_m].mean()) if iw_m.sum() else np.nan,
                    "cons_div": diag["cons_div"], "ext_div": diag["ext_div"],
                })
        print(f"  Completed N_eQTL = {int(n_eqtl)} (median F ~ {med_F:.1f})")
    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "stress_D_neql_gradient.csv", index=False)
    print(out.groupby(["N_eQTL", "method"])[["AUROC", "AUPRC", "Shared_SNP_FPR", "Indep_Weak_Power"]].mean().to_string())
    return out


def main():
    t0 = time.time()
    npz = np.load(BENCH_DATA / "real_1kg_ld_blocks.npz")
    R_blocks = npz["R"]
    maf_blocks = npz["maf"]
    L_blocks = np.stack([np.linalg.cholesky(R_blocks[i]) for i in range(len(R_blocks))], axis=0)
    print(f"[StressTests] Loaded {len(R_blocks)} real 1000G EUR LD blocks for 4 non-ideal stress tests.")

    df_a = run_stress_A_global_null(R_blocks, L_blocks, maf_blocks)
    df_b = run_stress_B_partial_causal(R_blocks, L_blocks, maf_blocks)
    df_c = run_stress_C_antagonistic(R_blocks, L_blocks, maf_blocks)
    df_d = run_stress_D_neql_gradient(R_blocks, L_blocks, maf_blocks)

    summary = {
        "elapsed_sec": round(time.time() - t0, 1),
        "stress_A_mean_fp_per_genome": df_a.groupby("method")["n_false_positives"].mean().round(2).to_dict(),
        "stress_A_mean_ascertained_FPR": df_a.groupby("method")["ascertained_FPR"].mean().round(4).to_dict(),
        "stress_B_partial_recall": df_b.groupby("method")["partial_causal_recall"].mean().round(4).to_dict(),
        "stress_B_bystander_FPR": df_b.groupby("method")["bystander_null_FPR"].mean().round(4).to_dict(),
        "stress_C_antagonistic_power": df_c.groupby("method")["antagonistic_power"].mean().round(4).to_dict(),
        "stress_C_concordant_power": df_c.groupby("method")["concordant_power"].mean().round(4).to_dict(),
    }
    (OUT_DIR / "stress_tests_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\n[StressTests] ALL 4 STRESS TESTS COMPLETE in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
