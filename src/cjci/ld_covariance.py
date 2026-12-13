"""Shared-GWAS LD error covariance, Z-scale sufficient statistics, and exact coloc.abf helpers."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import special


def load_cell_background_stats(
    mr_all_csv: str | Path,
    selected_df: pd.DataFrame,
    phenotypes: list[str] | None = None,
) -> pd.DataFrame:
    """Compute exact per-cell-type full-genome MR testing counts and median SEs."""
    mr_all = pd.read_csv(mr_all_csv)
    if phenotypes is not None:
        mr_all = mr_all[mr_all["phenotype"].isin(phenotypes)]
    sel_counts = selected_df.groupby("cell_type").size().to_dict()
    rows = []
    for ct, grp in mr_all.groupby("cell_type"):
        n_test = int(len(grp))
        n_sel = int(sel_counts.get(ct, 0))
        rows.append({
            "cell_type": ct,
            "n_tested": n_test,
            "n_selected": n_sel,
            "n_unselected": max(n_test - n_sel, 0),
            "median_se": float(grp["se"].median()),
        })
    return pd.DataFrame(rows).sort_values("cell_type").reset_index(drop=True)


def load_ld_lookup(ld_csv: str | Path | None) -> dict[tuple[str, str], float]:
    """Load signed effect-allele-aligned pairwise LD r lookup {(snp_a, snp_b): r_signed}."""
    if ld_csv is None:
        return {}
    p = Path(ld_csv)
    if not p.exists():
        return {}
    ld = pd.read_csv(p)
    lookup: dict[tuple[str, str], float] = {}
    for _, r in ld.iterrows():
        val = float(r["r_signed"])
        lookup[(str(r["snp_a"]), str(r["snp_b"]))] = val
        lookup[(str(r["snp_b"]), str(r["snp_a"]))] = val
    return lookup


def build_block_sufficient_stats(
    df: pd.DataFrame,
    ld_lookup: dict[tuple[str, str], float] | None = None,
    same_snp_shrink: float = 0.97,
    min_eig_floor: float = 0.03,
) -> dict[str, np.ndarray | int]:
    """Build Z-scale LD-aware shared-GWAS error correlation matrices and sufficient statistics.

    For every (gene, phenotype) block:
      W_gp       = 1^T R_err_gp^{-1} 1  (effective independent GWAS test count W_eff)
      B_gp       = 1^T R_err_gp^{-1} z_gp
      z_tilde_gp = B_gp / sqrt(W_gp)    ~ N(eta_gp * sqrt(W_gp), 1)
      s_bar_gp   = exp(mean(log(mr_se)))
    """
    ld_lookup = ld_lookup or {}
    n = len(df)
    gp_cat = pd.Categorical(df["gene"].astype(str) + "||" + df["phenotype"].astype(str))
    gp_idx = gp_cat.codes.astype(int)
    n_gp = len(gp_cat.categories)

    W_gp = np.zeros(n_gp, dtype=float)
    B_gp = np.zeros(n_gp, dtype=float)
    z_tilde_gp = np.zeros(n_gp, dtype=float)
    s_bar_gp = np.zeros(n_gp, dtype=float)
    k_per_gp = np.zeros(n_gp, dtype=int)

    for g_id in range(n_gp):
        idxs = np.where(gp_idx == g_id)[0]
        k = len(idxs)
        k_per_gp[g_id] = k
        sub = df.iloc[idxs]
        ses = sub["mr_se"].values.astype(float)
        bs = sub["mr_b"].values.astype(float)
        zs = bs / ses
        s_bar_gp[g_id] = float(np.exp(np.mean(np.log(ses))))

        if k == 1:
            W_gp[g_id] = 1.0
            B_gp[g_id] = float(zs[0])
            z_tilde_gp[g_id] = float(zs[0])
            continue

        snps = sub["lead_snp"].values if "lead_snp" in sub.columns else [f"S{i}" for i in range(k)]
        if "beta_exposure" in sub.columns:
            e_signs = np.sign(sub["beta_exposure"].values.astype(float))
            e_signs[e_signs == 0] = 1.0
        else:
            e_signs = np.ones(k)
        f_vals = sub["F"].values.astype(float) if "F" in sub.columns else np.full(k, 50.0)

        R = np.eye(k)
        for a in range(k):
            for b_i in range(a + 1, k):
                atten = min(
                    same_snp_shrink,
                    max(0.85, 1.0 - 0.5 / max(f_vals[a], 10.0) - 0.5 / max(f_vals[b_i], 10.0)),
                )
                if snps[a] == snps[b_i]:
                    r_raw = 1.0 * e_signs[a] * e_signs[b_i]
                elif (str(snps[a]), str(snps[b_i])) in ld_lookup:
                    r_raw = ld_lookup[(str(snps[a]), str(snps[b_i]))] * e_signs[a] * e_signs[b_i]
                else:
                    mr_signs = np.sign(bs)
                    r_raw = 0.85 * mr_signs[a] * mr_signs[b_i]
                val = float(np.clip(atten * r_raw, -same_snp_shrink, same_snp_shrink))
                R[a, b_i] = val
                R[b_i, a] = val

        ev, evec = np.linalg.eigh(R)
        ev_pd = np.maximum(ev, min_eig_floor)
        R_pd = (evec * ev_pd) @ evec.T
        d_inv = 1.0 / np.sqrt(np.diag(R_pd))
        R_pd = 0.5 * (R_pd * np.outer(d_inv, d_inv) + (R_pd * np.outer(d_inv, d_inv)).T)

        R_inv = np.linalg.inv(R_pd)
        ones = np.ones(k)
        w_val = float(ones @ R_inv @ ones)
        b_val = float(ones @ R_inv @ zs)
        W_gp[g_id] = w_val
        B_gp[g_id] = b_val
        z_tilde_gp[g_id] = b_val / np.sqrt(w_val)

    M_gp = np.zeros((n_gp, n), dtype=float)
    M_gp[gp_idx, np.arange(n)] = 1.0
    w_arch_i = np.clip((W_gp / k_per_gp)[gp_idx], 0.0, 1.0)

    return {
        "gp_idx": gp_idx,
        "n_gp": n_gp,
        "W_gp": W_gp,
        "B_gp": B_gp,
        "z_tilde_gp": z_tilde_gp,
        "s_bar_gp": s_bar_gp,
        "k_per_gp": k_per_gp,
        "M_gp": M_gp,
        "w_arch_i": w_arch_i,
    }


def exact_coloc_abf(
    b1: np.ndarray,
    se1: np.ndarray,
    b2: np.ndarray,
    se2: np.ndarray,
    w1: float = 0.15**2,
    w2: float = 0.20**2,
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12: float = 1e-5,
) -> dict[str, float]:
    """Exact Wakefield/Wallace coloc.abf posterior probabilities and data-only log_BF_43."""
    b1, se1 = np.asarray(b1, float), np.asarray(se1, float)
    b2, se2 = np.asarray(b2, float), np.asarray(se2, float)
    v1, v2 = se1**2, se2**2
    r1, r2 = w1 / (v1 + w1), w2 / (v2 + w2)
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * (b1 / se1) ** 2)
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * (b2 / se2) ** 2)

    q = len(l1)
    lsum1 = float(special.logsumexp(l1))
    lsum2 = float(special.logsumexp(l2))
    lsum12 = float(special.logsumexp(l1 + l2))
    s12_tot = lsum1 + lsum2
    lsum_diff = s12_tot + np.log1p(-np.exp(lsum12 - s12_tot)) if s12_tot > lsum12 + 1e-12 else -50.0

    lh = np.array([
        0.0,
        np.log(p1) + lsum1,
        np.log(p2) + lsum2,
        np.log(p1) + np.log(p2) + lsum_diff,
        np.log(p12) + lsum12,
    ])
    pp = np.exp(lh - special.logsumexp(lh))
    log_bf_h4 = lsum12 - np.log(q)
    log_bf_h3 = lsum_diff - np.log(q * (q - 1.0))
    return {
        "PP.H0": float(pp[0]),
        "PP.H1": float(pp[1]),
        "PP.H2": float(pp[2]),
        "PP.H3": float(pp[3]),
        "PP.H4": float(pp[4]),
        "log_BF_43": float(np.clip(log_bf_h4 - log_bf_h3, -30.0, 30.0)),
    }
