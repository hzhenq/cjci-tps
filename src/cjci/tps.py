"""Zero-anchored four-dimensional Target Prioritization Score (TPS) and sensitivity analysis."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, kendalltau

DEFAULT_WEIGHTS = {"causal": 0.40, "expr": 0.25, "comm": 0.15, "drugg": 0.20}


def zero_anchored_norm(s: pd.Series) -> pd.Series:
    """Scale non-negative values to [0, 1] preserving the biological zero anchor."""
    s = s.fillna(0.0).astype(float).clip(lower=0.0)
    mx = float(s.max())
    return pd.Series(np.zeros(len(s)), index=s.index) if mx <= 0.0 else s / mx


def compute_tps(
    df: pd.DataFrame,
    causal_col: str = "causal_raw",
    expr_col: str = "expr_score_tau_weighted",
    comm_col: str = "comm_centrality_norm",
    drugg_col: str = "drugg_score_tiered",
    weights: dict[str, float] | None = None,
) -> pd.DataFrame:
    """Compute zero-anchored 4D TPS and rank candidate target genes."""
    w = dict(DEFAULT_WEIGHTS if weights is None else weights)
    out = df.copy()
    out["causal_norm"] = zero_anchored_norm(out[causal_col])
    out["expr_norm"] = zero_anchored_norm(out[expr_col])
    out["comm_norm"] = zero_anchored_norm(out[comm_col])
    out["drugg_norm"] = out[drugg_col].fillna(0.0).astype(float).clip(0.0, 1.0)
    out["TPS"] = (
        w["causal"] * out["causal_norm"]
        + w["expr"] * out["expr_norm"]
        + w["comm"] * out["comm_norm"]
        + w["drugg"] * out["drugg_norm"]
    )
    out = out.sort_values("TPS", ascending=False).reset_index(drop=True)
    out["rank"] = np.arange(1, len(out) + 1)
    return out


def run_weight_sensitivity(
    df_tps: pd.DataFrame,
    base_weights: dict[str, float] | None = None,
    n_dirichlet: int = 1000,
    concentration: float = 20.0,
    seed: int = 42,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
    """Run 10 structured +/-20% and equal-weight schemes plus Dirichlet Monte Carlo stability."""
    base_w = dict(DEFAULT_WEIGHTS if base_weights is None else base_weights)
    dim_cols = {"causal": "causal_norm", "expr": "expr_norm", "comm": "comm_norm", "drugg": "drugg_norm"}
    keys = list(base_w.keys())

    schemes = [("base", dict(base_w))]
    for k in keys:
        for delta in (-0.2, 0.2):
            w = dict(base_w)
            w[k] = base_w[k] * (1.0 + delta)
            s = sum(w.values())
            schemes.append((f"{k}_{delta:+.0%}", {kk: vv / s for kk, vv in w.items()}))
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
        ov5 = 100.0 * len(set(genes_ord[: min(5, len(genes_ord))]) & top5_base) / max(len(top5_base), 1)
        ov10 = 100.0 * len(set(genes_ord[: min(10, len(genes_ord))]) & top10_base) / max(len(top10_base), 1)
        rho, _ = spearmanr(df_tps["TPS"].values, scores)
        tau, _ = kendalltau(df_tps["TPS"].values, scores)
        scheme_rows.append({
            "scheme": sname,
            "top5_overlap_pct": round(ov5, 1),
            "top10_overlap_pct": round(ov10, 1),
            "spearman_rho": round(float(rho), 4),
            "kendall_tau": round(float(tau), 4),
        })

    rng = np.random.default_rng(seed)
    alpha_dir = np.array([base_w[k] for k in keys]) * concentration
    W_mc = rng.dirichlet(alpha_dir, size=n_dirichlet)
    X = np.column_stack([df_tps[dim_cols[k]].values for k in keys])
    S_mc = X @ W_mc.T
    mc_ov5, mc_ov10, mc_rhos = [], [], []
    for j in range(n_dirichlet):
        g_j = df_tps["gene"].values[np.argsort(-S_mc[:, j])]
        mc_ov5.append(100.0 * len(set(g_j[: min(5, len(g_j))]) & top5_base) / max(len(top5_base), 1))
        mc_ov10.append(100.0 * len(set(g_j[: min(10, len(g_j))]) & top10_base) / max(len(top10_base), 1))
        mc_rhos.append(float(spearmanr(df_tps["TPS"].values, S_mc[:, j])[0]))

    mc_stats = {
        "top5_overlap_mean": float(np.mean(mc_ov5)),
        "top5_overlap_sd": float(np.std(mc_ov5)),
        "top10_overlap_mean": float(np.mean(mc_ov10)),
        "top10_overlap_sd": float(np.std(mc_ov10)),
        "spearman_rho_mean": float(np.mean(mc_rhos)),
    }
    return pd.DataFrame(scheme_rows), rank_matrix, mc_stats
