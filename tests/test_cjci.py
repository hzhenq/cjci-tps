"""Unit and mathematical verification tests for cjci-tps v1.0.0."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

from cjci import (
    __version__,
    build_block_sufficient_stats,
    exact_coloc_abf,
    load_cell_background_stats,
    load_ld_lookup,
    zero_anchored_norm,
    compute_tps,
    run_weight_sensitivity,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_version():
    assert __version__ == "1.0.0"


def test_sufficient_stats_shared_snp_vs_independent():
    """Verify W_eff ~ 1.03 for 5 cells sharing identical SNP vs W_eff = 5.0 for 5 independent SNPs."""
    shared_df = pd.DataFrame({
        "gene": ["G1"] * 5,
        "phenotype": ["GBM"] * 5,
        "cell_type": [f"C{i}" for i in range(5)],
        "lead_snp": ["rs1"] * 5,
        "beta_exposure": [0.5, 0.6, 0.8, 0.9, 0.55],
        "F": [50.0] * 5,
        "mr_b": [-0.18, -0.15, -0.1125, -0.10, -0.1636],
        "mr_se": [0.05, 0.0417, 0.03125, 0.0278, 0.04545],  # all Z = -3.60
    })
    blk_shared = build_block_sufficient_stats(shared_df, ld_lookup={})
    assert 1.00 < blk_shared["W_gp"][0] < 1.06, f"Expected W_eff~1.03, got {blk_shared['W_gp'][0]}"
    assert abs(blk_shared["z_tilde_gp"][0] - (-3.60 * np.sqrt(blk_shared["W_gp"][0]))) < 0.05

    indep_df = shared_df.copy()
    indep_df["lead_snp"] = [f"rs{i}" for i in range(5)]
    zero_ld = {(f"rs{i}", f"rs{j}"): 0.0 for i in range(5) for j in range(5) if i != j}
    blk_indep = build_block_sufficient_stats(indep_df, ld_lookup=zero_ld)
    assert np.isclose(blk_indep["W_gp"][0], 5.0, atol=1e-6)
    assert np.isclose(blk_indep["z_tilde_gp"][0], -3.60 * np.sqrt(5.0), atol=0.05)


def test_exact_coloc_abf_h4_vs_h3():
    """Verify exact_coloc_abf distinguishes shared causal SNP (H4) from distinct SNPs (H3)."""
    m = 100
    se1 = np.full(m, 0.10)
    se2 = np.full(m, 0.03)
    b1 = np.zeros(m)
    b2_h4 = np.zeros(m)
    b2_h3 = np.zeros(m)
    b1[20] = 0.80      # Z1 = 8
    b2_h4[20] = 0.21   # Z2 = 7 at same SNP
    b2_h3[75] = 0.21   # Z2 = 7 at distinct SNP

    res_h4 = exact_coloc_abf(b1, se1, b2_h4, se2)
    res_h3 = exact_coloc_abf(b1, se1, b2_h3, se2)
    assert res_h4["PP.H4"] > 0.95 and res_h4["log_BF_43"] > 5.0
    assert res_h3["PP.H3"] > 0.95 and res_h3["log_BF_43"] < -5.0


def test_tps_zero_anchored_and_sensitivity():
    """Verify zero_anchored_norm preserves positive causal scores and TPS sensitivity runs cleanly."""
    df = pd.DataFrame({
        "gene": ["EGFR", "GALNT6", "SLC16A8", "JAK1", "PICK1", "HMBOX1"],
        "causal_raw": [1.10, 1.10, 1.09, 1.09, 1.06, 0.71],
        "expr_score_tau_weighted": [0.4, 3.0, 2.8, 0.15, 1.2, 0.25],
        "comm_centrality_norm": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        "drugg_score_tiered": [1.0, 0.3, 0.3, 1.0, 0.45, 0.0],
    })
    res = compute_tps(df)
    assert res.iloc[0]["gene"] == "EGFR"
    assert res.loc[res["gene"] == "HMBOX1", "causal_norm"].iloc[0] > 0.60
    sc, rk, mc = run_weight_sensitivity(res, n_dirichlet=200)
    assert len(sc) == 10
    assert len(rk) == len(df)
    assert mc["spearman_rho_mean"] > 0.85


def test_bundled_glioma_inputs_and_hsd17b13_compression():
    """Verify bundled glioma summary inputs load cleanly and compress the 5-cell HSD17B13 block."""
    in_csv = REPO_ROOT / "data" / "glioma" / "cjci_input_144.csv"
    mr_csv = REPO_ROOT / "data" / "glioma" / "mr_all_10924.csv"
    ld_csv = REPO_ROOT / "data" / "glioma" / "multicell_lead_snp_ld.csv"
    if not (in_csv.exists() and mr_csv.exists() and ld_csv.exists()):
        return

    df = pd.read_csv(in_csv)
    bg = load_cell_background_stats(mr_csv, df)
    ld = load_ld_lookup(ld_csv)

    assert len(df) == 144
    assert int(bg["n_tested"].sum()) == 10924
    assert len(bg) == 8
    assert len(ld) > 0

    blk = build_block_sufficient_stats(df, ld_lookup=ld)
    hsd_mask = df["gene"].str.startswith("HSD17B13") & (df["phenotype"] == "non_GBM")
    assert int(hsd_mask.sum()) == 5
    w_hsd = blk["W_gp"][blk["gp_idx"][hsd_mask.values][0]]
    assert 1.01 < w_hsd < 1.06, f"Expected HSD17B13 W_eff ~ 1.03, got {w_hsd:.4f}"


if __name__ == "__main__":
    test_version()
    test_sufficient_stats_shared_snp_vs_independent()
    test_exact_coloc_abf_h4_vs_h3()
    test_tps_zero_anchored_and_sensitivity()
    test_bundled_glioma_inputs_and_hsd17b13_compression()
    print("ALL cjci-tps v1.0.0 UNIT TESTS PASSED!")
