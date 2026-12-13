#!/usr/bin/env python3
"""Compute causally gated 4D Target Prioritization Score (TPS) across all 71 candidate genes
and the dual-confirmed glioma causal targets, with structured +/-20% weight perturbations
and 1,000-draw Dirichlet Monte Carlo rank-stability checks.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, kendalltau

import argparse
REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "data" / "glioma"
PRE_DIR = REPO_ROOT / "data" / "precomputed"
DEFAULT_OUT = REPO_ROOT / "outputs" / "glioma_application"


def zero_anchored_norm(s: pd.Series) -> pd.Series:
    """Scale non-negative values to [0, 1] preserving biological zero anchor (0 stays 0!)."""
    s = s.fillna(0.0).astype(float).clip(lower=0.0)
    mx = s.max()
    if mx <= 0.0:
        return pd.Series(np.zeros(len(s)), index=s.index)
    return s / mx


def run_sensitivity(df_tps: pd.DataFrame, base_w: dict, label: str):
    dim_cols = {
        "causal": "causal_norm",
        "expr": "expr_norm",
        "comm": "comm_norm",
        "drugg": "drugg_norm",
    }
    keys = list(base_w.keys())

    # 10 structured schemes (matching manuscript §4.6)
    schemes = [("base", dict(base_w))]
    for k in keys:
        for delta in (-0.2, 0.2):
            w = dict(base_w)
            w[k] = base_w[k] * (1.0 + delta)
            s = sum(w.values())
            w = {kk: vv / s for kk, vv in w.items()}
            schemes.append((f"{k}_{delta:+.0%}", w))
    schemes.append(("equal", {k: 0.25 for k in keys}))

    base_order = df_tps.sort_values("TPS", ascending=False)["gene"].tolist()
    top5_base = set(base_order[: min(5, len(base_order))])
    top10_base = set(base_order[: min(10, len(base_order))])
    base_ranks = {g: i + 1 for i, g in enumerate(base_order)}

    scheme_rows = []
    rank_matrix = pd.DataFrame({"gene": df_tps["gene"].values, "rank_base": [base_ranks[g] for g in df_tps["gene"]]})

    for sname, w in schemes:
        scores = sum(df_tps[dim_cols[k]].values * w[k] for k in keys)
        order = np.argsort(-scores)
        genes_ord = df_tps["gene"].values[order]
        ranks_map = {g: i + 1 for i, g in enumerate(genes_ord)}
        rank_matrix[f"rank_{sname}"] = [ranks_map[g] for g in df_tps["gene"]]
        rank_matrix[f"tps_{sname}"] = scores

        t5 = set(genes_ord[: min(5, len(genes_ord))])
        t10 = set(genes_ord[: min(10, len(genes_ord))])
        ov5 = 100.0 * len(t5 & top5_base) / max(len(top5_base), 1)
        ov10 = 100.0 * len(t10 & top10_base) / max(len(top10_base), 1)
        rho, _ = spearmanr(df_tps["TPS"].values, scores)
        tau, _ = kendalltau(df_tps["TPS"].values, scores)
        scheme_rows.append({
            "scheme": sname,
            "w_causal": round(w["causal"], 4),
            "w_expr": round(w["expr"], 4),
            "w_comm": round(w["comm"], 4),
            "w_drugg": round(w["drugg"], 4),
            "top5_overlap_pct": round(ov5, 1),
            "top10_overlap_pct": round(ov10, 1),
            "spearman_rho": round(float(rho), 4),
            "kendall_tau": round(float(tau), 4),
        })

    # Compute exact rank drift across the 10 structured perturbations
    rcols = [c for c in rank_matrix.columns if c.startswith("rank_") and c != "rank_base"]
    rank_matrix["rank_min"] = rank_matrix[rcols].min(axis=1)
    rank_matrix["rank_max"] = rank_matrix[rcols].max(axis=1)
    rank_matrix["rank_drift"] = rank_matrix["rank_max"] - rank_matrix["rank_min"]
    tcols = [c for c in rank_matrix.columns if c.startswith("tps_")]
    rank_matrix["tps_min"] = rank_matrix[tcols].min(axis=1)
    rank_matrix["tps_max"] = rank_matrix[tcols].max(axis=1)

    # 1,000 Dirichlet Monte Carlo weight draws (concentration = 20 around base_w)
    rng = np.random.default_rng(42)
    alpha_dir = np.array([base_w[k] for k in keys]) * 20.0
    W_mc = rng.dirichlet(alpha_dir, size=1000)
    X = np.column_stack([df_tps[dim_cols[k]].values for k in keys])  # (n_genes, 4)
    S_mc = X @ W_mc.T  # (n_genes, 1000)
    mc_ov5, mc_ov10, mc_rhos = [], [], []
    for j in range(1000):
        ord_j = np.argsort(-S_mc[:, j])
        g_j = df_tps["gene"].values[ord_j]
        mc_ov5.append(100.0 * len(set(g_j[: min(5, len(g_j))]) & top5_base) / max(len(top5_base), 1))
        mc_ov10.append(100.0 * len(set(g_j[: min(10, len(g_j))]) & top10_base) / max(len(top10_base), 1))
        mc_rhos.append(spearmanr(df_tps["TPS"].values, S_mc[:, j])[0])

    print(f"\n=== TPS Weight Sensitivity ({label}, n={len(df_tps)} genes) ===")
    df_sc = pd.DataFrame(scheme_rows)
    print(df_sc.to_string(index=False))
    print(
        f"  1,000 Dirichlet MC draws: Top5 overlap={np.mean(mc_ov5):.1f}% (SD {np.std(mc_ov5):.1f}%), "
        f"Top10 overlap={np.mean(mc_ov10):.1f}% (SD {np.std(mc_ov10):.1f}%), "
        f"mean Spearman rho={np.mean(mc_rhos):.4f}"
    )
    return df_sc, rank_matrix


def main():
    parser = argparse.ArgumentParser(description="Compute causally gated 4D TPS and sensitivity analyses.")
    parser.add_argument("--cjci-csv", type=Path, default=PRE_DIR / "glioma_cjci_all144_results.csv")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    cjci = pd.read_csv(args.cjci_csv)
    drugg_ot = pd.read_csv(DATA_DIR / "druggability_opentargets_all71.csv")
    ch_path = DATA_DIR / "druggability_chembl_mechanisms_all71.csv"
    drugg_ch = pd.read_csv(ch_path) if ch_path.exists() else None
    scrna = pd.read_csv(DATA_DIR / "scrna_all71_summary.csv")
    cc = pd.read_csv(DATA_DIR / "cellchat_centrality_all71.csv")

    cjci["gene_sym"] = cjci["gene"].str.split("_").str[0]

    # 1. Aggregate causal evidence per gene (all 71 genes)
    gene_rows = []
    for g, grp in cjci.groupby("gene_sym"):
        cons_hits = grp[grp["CPP_cons"] > 0.5]
        dual_hits = grp[(grp["CPP_cons"] > 0.5) & (grp["CPP_ext"] > 0.5)]
        n_cells_cons_causal = int(cons_hits["cell_type"].nunique())
        n_cells_dual_causal = int(dual_hits["cell_type"].nunique())
        n_cells_tested = int(grp["cell_type"].nunique())

        cpp_cons_max = float(grp["CPP_cons"].max())
        cpp_ext_max = float(grp["CPP_ext"].max())
        best_row = grp.sort_values("CPP_cons", ascending=False).iloc[0]

        # Joint causal score boosted only by cell types with confirmed causal support (CPP_cons > 0.5)
        cpp_joint = 0.5 * (cpp_cons_max + cpp_ext_max)
        causal_raw = cpp_joint * (1.0 + 0.1 * n_cells_cons_causal)

        gene_rows.append({
            "gene": g,
            "best_cell": best_row["cell_type"],
            "best_phenotype": best_row["phenotype"],
            "locus_id": best_row["locus_id"],
            "shared_lead_snp_flag": int(grp["shared_lead_snp_flag"].max()),
            "cpp_cons_max": cpp_cons_max,
            "cpp_ext_max": cpp_ext_max,
            "p_conf_h3_at_best": float(best_row["P_conf_H3"]),
            "n_cons_loci": int(len(cons_hits)),
            "n_dual_loci": int(len(dual_hits)),
            "n_cells_cons_causal": n_cells_cons_causal,
            "n_cells_dual_causal": n_cells_dual_causal,
            "n_cells_tested": n_cells_tested,
            "cons_confirmed": int(len(cons_hits) > 0),
            "dual_confirmed": int(len(dual_hits) > 0),
            "causal_raw": causal_raw,
        })
    df = pd.DataFrame(gene_rows)

    # 2. Merge Expression (all 71), Communication (all 71), Druggability (all 71)
    df = df.merge(
        scrna[[
            "gene", "n_datasets_detected", "n_datasets_target_sig_up",
            "max_target_fc", "mean_tau", "expr_score_raw_fc", "expr_score_tau_weighted",
            "best_cell_overall"
        ]],
        on="gene", how="left"
    )
    df = df.merge(
        cc[[
            "gene", "in_cellchat_db", "role", "n_sig_pairs", "n_pathways",
            "pathways", "total_prob", "comm_centrality_norm"
        ]],
        on="gene", how="left"
    )
    df = df.merge(
        drugg_ot[[
            "gene", "biotype", "target_class", "tract_approved", "tract_adv_clinical",
            "tract_sm_struct_ligand", "tract_sm_pocket", "tract_sm_family",
            "tract_ab_accessible", "clinical_drug_count", "top_drugs",
            "drugg_score_strict", "drugg_score_broad", "drugg_score_tiered"
        ]],
        on="gene", how="left"
    )
    if drugg_ch is not None:
        df = df.merge(
            drugg_ch[["gene", "chembl_target_id", "n_mechanisms", "n_unique_drugs"]],
            on="gene", how="left"
        )

    # Fill any missing values cleanly
    df["expr_score_tau_weighted"] = df["expr_score_tau_weighted"].fillna(0.0)
    df["expr_score_raw_fc"] = df["expr_score_raw_fc"].fillna(0.0)
    df["comm_centrality_norm"] = df["comm_centrality_norm"].fillna(0.0)
    df["drugg_score_strict"] = df["drugg_score_strict"].fillna(0.0)
    df["drugg_score_broad"] = df["drugg_score_broad"].fillna(0.0)
    df["drugg_score_tiered"] = df["drugg_score_tiered"].fillna(0.0)

    # Zero-anchored [0, 1] normalization across all 71 genes (preserves 0 = no evidence!)
    # Uses broad-spectrum tiered druggability (SM + AB + ligand structure, aligned with project design)
    df["causal_norm"] = zero_anchored_norm(df["causal_raw"])
    df["expr_norm"] = zero_anchored_norm(df["expr_score_tau_weighted"])
    df["comm_norm"] = zero_anchored_norm(df["comm_centrality_norm"])
    df["drugg_norm"] = df["drugg_score_tiered"]  # already in [0, 1]

    base_w = {"causal": 0.40, "expr": 0.25, "comm": 0.15, "drugg": 0.20}
    df["TPS"] = (
        base_w["causal"] * df["causal_norm"]
        + base_w["expr"] * df["expr_norm"]
        + base_w["comm"] * df["comm_norm"]
        + base_w["drugg"] * df["drugg_norm"]
    )
    # Sensitivity TPS columns for strict SM-only and broad binary druggability
    df["TPS_strict_drugg"] = (
        base_w["causal"] * df["causal_norm"]
        + base_w["expr"] * df["expr_norm"]
        + base_w["comm"] * df["comm_norm"]
        + base_w["drugg"] * df["drugg_score_strict"]
    )
    df["TPS_broad_drugg"] = (
        base_w["causal"] * df["causal_norm"]
        + base_w["expr"] * df["expr_norm"]
        + base_w["comm"] * df["comm_norm"]
        + base_w["drugg"] * df["drugg_score_broad"]
    )

    df = df.sort_values("TPS", ascending=False).reset_index(drop=True)
    df["rank_all71"] = np.arange(1, len(df) + 1)

    # Merge sparse-annotation baseline ranks for rank-shift comparison (Fig. 5b)
    base_path = DATA_DIR / "sparse_annotation_baseline_tps.csv"
    if base_path.exists():
        base_tps = pd.read_csv(base_path)
        df = df.merge(base_tps, on="gene", how="left")

    all71_csv = out_dir / "glioma_tps_all71_genes.csv"
    df.to_csv(all71_csv, index=False)
    print(f"[TPS] Saved all-71 TPS -> {all71_csv}")

    # Primary translational ranking: cJCI-confirmed causal genes ONLY (CPP_cons > 0.5)
    # Use zero-anchored normalization so a confirmed gene with CPP=0.65 retains ~0.60 causal score (never 0.00!)
    df_conf = df[df["cons_confirmed"] == 1].copy().reset_index(drop=True)
    df_conf["causal_norm"] = zero_anchored_norm(df_conf["causal_raw"])
    df_conf["expr_norm"] = zero_anchored_norm(df_conf["expr_score_tau_weighted"])
    df_conf["comm_norm"] = zero_anchored_norm(df_conf["comm_centrality_norm"])
    df_conf["drugg_norm"] = df_conf["drugg_score_tiered"]
    df_conf["TPS"] = (
        base_w["causal"] * df_conf["causal_norm"]
        + base_w["expr"] * df_conf["expr_norm"]
        + base_w["comm"] * df_conf["comm_norm"]
        + base_w["drugg"] * df_conf["drugg_norm"]
    )
    df_conf["TPS_strict_drugg"] = (
        base_w["causal"] * df_conf["causal_norm"]
        + base_w["expr"] * df_conf["expr_norm"]
        + base_w["comm"] * df_conf["comm_norm"]
        + base_w["drugg"] * df_conf["drugg_score_strict"]
    )
    df_conf = df_conf.sort_values("TPS", ascending=False).reset_index(drop=True)
    df_conf["rank_confirmed"] = np.arange(1, len(df_conf) + 1)
    conf_csv = out_dir / "glioma_tps_confirmed_targets.csv"
    df_conf.to_csv(conf_csv, index=False)
    print(f"[TPS] Saved confirmed-targets TPS ({len(df_conf)} genes) -> {conf_csv}")

    # Print tables
    print("\n================ TPS: cJCI-CONFIRMED CAUSAL TARGETS ================")
    show_cols = [
        "rank_confirmed", "gene", "best_cell", "locus_id", "shared_lead_snp_flag",
        "dual_confirmed", "causal_norm", "expr_norm", "comm_norm", "drugg_norm",
        "TPS", "rank_sparse_baseline", "clinical_drug_count", "n_sig_pairs", "mean_tau"
    ]
    print(df_conf[show_cols].round(3).to_string(index=False))

    print("\n================ TPS: TOP 20 OF ALL 71 GENES ================")
    show_all = [
        "rank_all71", "gene", "cons_confirmed", "dual_confirmed",
        "causal_norm", "expr_norm", "comm_norm", "drugg_norm",
        "TPS", "rank_sparse_baseline", "TPS_sparse_baseline", "clinical_drug_count", "n_sig_pairs"
    ]
    print(df.head(20)[show_all].round(3).to_string(index=False))

    print("\n================ MULTI-OMICS COVERAGE SUMMARY (71 GENES) ================")
    print(f"  Expression > 0:    {(df['expr_norm'] > 0).sum()}/71")
    print(f"  Communication > 0: {(df['comm_norm'] > 0).sum()}/71 (in CellChatDB: {df['in_cellchat_db'].sum()}/71)")
    print(f"  Druggability > 0:  strict={(df['drugg_score_strict'] > 0).sum()}/71, broad={(df['drugg_score_broad'] > 0).sum()}/71")

    # Run sensitivity analyses
    sc_conf, rk_conf = run_sensitivity(df_conf, base_w, "Confirmed Causal Targets")
    sc_conf.to_csv(out_dir / "glioma_tps_sensitivity_confirmed.csv", index=False)
    rk_conf.to_csv(out_dir / "glioma_tps_sensitivity_ranks_confirmed.csv", index=False)

    sc_all, rk_all = run_sensitivity(df, base_w, "All 71 Candidate Genes")
    sc_all.to_csv(out_dir / "glioma_tps_sensitivity_all71.csv", index=False)
    rk_all.to_csv(out_dir / "glioma_tps_sensitivity_ranks_all71.csv", index=False)
    print("\n[TPS] DONE.")


if __name__ == "__main__":
    main()
