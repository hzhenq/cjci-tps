#!/usr/bin/env python3
"""Reproduce the glioma cell-type-resolved cJCI discovery and sensitivity analyses.

Runs:
  1. Synthetic LD-duplication and ascertainment sanity check (12 assertions)
  2. Full dual-model cJCI (Conservative & Extended, 4 chains x 2,000 draws) on 144 ascertained
     loci calibrated against all 10,924 genome-wide brain cis-eQTL MR tests
  3. Mutually exclusive subtype sensitivity analysis (GBM + non-GBM only)
  4. Slab prior scale sensitivity analysis (tau_slab in {0.30, 0.45, 1.00})
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

from cjci import (
    P_THRESH_DEFAULT,
    fit_cjci_conservative,
    fit_cjci_extended,
    load_cell_background_stats,
    load_ld_lookup,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "data" / "glioma"
DEFAULT_OUT = REPO_ROOT / "outputs" / "glioma_application"


def run_synthetic_sanity_checks() -> pd.DataFrame:
    """Verify Winner's Curse control, shared-SNP LD deduplication, H3 rejection, and weak multi-cell rescue."""
    rng = np.random.default_rng(2026)
    cells = [f"Cell{c}" for c in range(5)]
    rows = []
    ld_sim: dict[tuple[str, str], float] = {}

    # 1. Single-cell pure null (Winner's Curse test)
    for g in range(1500):
        c = cells[g % 5]
        se = 0.05
        b = rng.normal(0.0, se)
        p = 2.0 * stats.norm.sf(abs(b / se))
        rows.append({
            "gene": f"NULL1_{g}", "phenotype": "P", "cell_type": c, "lead_snp": f"rsN1_{g}",
            "beta_exposure": 0.5, "F": 40.0, "mr_b": b, "mr_se": se, "mr_p": p,
            "log_BF_43": rng.normal(0.0, 0.5), "regime": "null_winners_curse",
        })

    # 2. Multi-cell identical-SNP null (shared GWAS noise duplication trap)
    for g in range(300):
        z_gwas = rng.normal(0.0, 1.0)
        for k in range(4):
            se = 0.05
            b = z_gwas * se + rng.normal(0.0, 0.002)
            p = 2.0 * stats.norm.sf(abs(b / se))
            rows.append({
                "gene": f"NULLDUP_{g}", "phenotype": "P", "cell_type": cells[k], "lead_snp": f"rsDUP_{g}",
                "beta_exposure": 0.6, "F": 60.0, "mr_b": b, "mr_se": se, "mr_p": p,
                "log_BF_43": rng.normal(0.3, 0.4), "regime": "null_shared_snp_dup",
            })

    # 3. H3 LD-confounded pleiotropy
    for g in range(25):
        se = 0.05
        b = rng.normal(0.30, se)
        p = 2.0 * stats.norm.sf(abs(b / se))
        rows.append({
            "gene": f"H3_{g}", "phenotype": "P", "cell_type": cells[g % 5], "lead_snp": f"rsH3_{g}",
            "beta_exposure": 0.5, "F": 50.0, "mr_b": b, "mr_se": se, "mr_p": p,
            "log_BF_43": -8.0, "regime": "H3_confounded",
        })

    # 4. Single-cell strong H4 causal
    for g in range(15):
        se = 0.05
        b = rng.normal(0.35, se)
        p = 2.0 * stats.norm.sf(abs(b / se))
        rows.append({
            "gene": f"CAUS1_{g}", "phenotype": "P", "cell_type": cells[g % 5], "lead_snp": f"rsC1_{g}",
            "beta_exposure": 0.5, "F": 60.0, "mr_b": b, "mr_se": se, "mr_p": p,
            "log_BF_43": 5.0, "regime": "single_strong",
        })

    # 5. Multi-cell weak causal with independent cis-eQTLs (r = 0)
    for g in range(10):
        snps = [f"rsCI_{g}_{k}" for k in range(4)]
        for a in range(4):
            for b_i in range(a + 1, 4):
                ld_sim[(snps[a], snps[b_i])] = 0.0
                ld_sim[(snps[b_i], snps[a])] = 0.0
        for k in range(4):
            se = 0.05
            b = rng.normal(0.16, se)
            p = 2.0 * stats.norm.sf(abs(b / se))
            rows.append({
                "gene": f"CAUSIND_{g}", "phenotype": "P", "cell_type": cells[k], "lead_snp": snps[k],
                "beta_exposure": 0.5, "F": 50.0, "mr_b": b, "mr_se": se, "mr_p": p,
                "log_BF_43": 3.0, "regime": "shared_weak_indep",
            })

    full_df = pd.DataFrame(rows)
    sel_df = full_df[full_df["mr_p"] < P_THRESH_DEFAULT].copy().reset_index(drop=True)
    bg_rows = []
    for c in cells:
        nt = int((full_df["cell_type"] == c).sum())
        ns = int((sel_df["cell_type"] == c).sum())
        bg_rows.append({"cell_type": c, "n_tested": nt, "n_selected": ns, "n_unselected": nt - ns, "median_se": 0.05})
    bg_sim = pd.DataFrame(bg_rows)

    rc, _, mc = fit_cjci_conservative(sel_df, bg_df=bg_sim, ld_lookup=ld_sim, draws=800, tune=800, chains=2, seed=42)
    re_df, me = fit_cjci_extended(sel_df, bg_df=bg_sim, ld_lookup=ld_sim, draws=800, tune=800, chains=2, seed=42)
    rc["CPP_ext"] = re_df["CPP_ext"].values

    agg = rc.groupby("regime").agg(
        n=("CPP_cons", "size"),
        CPP_cons_mean=("CPP_cons", "mean"),
        CPP_cons_gt05=("CPP_cons", lambda s: int((s > 0.5).sum())),
        P_conf_mean=("P_conf_H3", "mean"),
        P_null_mean=("P_null", "mean"),
        CPP_ext_mean=("CPP_ext", "mean"),
        CPP_ext_gt05=("CPP_ext", lambda s: int((s > 0.5).sum())),
    ).round(4)
    print(agg.to_string())
    print(f"Conservative sanity: alpha_0={mc['alpha_0_mean']:.2f}, div={mc['divergences']}, t={mc['elapsed_s']:.1f}s")
    print(f"Extended     sanity: div={me['divergences']}, t={me['elapsed_s']:.1f}s")

    assert agg.loc["null_winners_curse", "CPP_cons_gt05"] <= 1
    assert agg.loc["null_winners_curse", "CPP_ext_gt05"] <= 2
    assert agg.loc["null_shared_snp_dup", "CPP_cons_mean"] < 0.15
    assert agg.loc["null_shared_snp_dup", "CPP_cons_gt05"] == 0
    assert agg.loc["null_shared_snp_dup", "CPP_ext_gt05"] == 0
    assert agg.loc["H3_confounded", "CPP_cons_mean"] < 0.05
    assert agg.loc["H3_confounded", "P_conf_mean"] > 0.80
    assert agg.loc["H3_confounded", "CPP_ext_mean"] < 0.05
    assert agg.loc["single_strong", "CPP_cons_mean"] > 0.90
    assert agg.loc["single_strong", "CPP_ext_mean"] > 0.85
    assert agg.loc["shared_weak_indep", "CPP_cons_mean"] > 0.90
    assert agg.loc["shared_weak_indep", "CPP_ext_mean"] > 0.85
    print("[Sanity Check PASSED all 12 assertions]\n")
    return agg


def main():
    parser = argparse.ArgumentParser(description="Reproduce glioma cJCI discovery and sensitivity analyses.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--skip-sanity", action="store_true")
    args = parser.parse_args()

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    if not args.skip_sanity:
        sanity_df = run_synthetic_sanity_checks()
        sanity_df.to_csv(out_dir / "glioma_sanity_check.csv")

    in_csv = DATA_DIR / "cjci_input_144.csv"
    mr_all_csv = DATA_DIR / "mr_all_10924.csv"
    ld_csv = DATA_DIR / "multicell_lead_snp_ld.csv"
    naive_csv = DATA_DIR / "uncalibrated_naive_baseline_cpp.csv"

    df = pd.read_csv(in_csv)
    bg_df = load_cell_background_stats(mr_all_csv, df)
    ld_lookup = load_ld_lookup(ld_csv)
    print(f"[cJCI] Loaded {len(df)} ascertained loci, {int(bg_df['n_tested'].sum())} genome-wide tests, {len(ld_lookup)} signed LD entries")

    res_cons, u_df, meta_cons = fit_cjci_conservative(
        df, bg_df=bg_df, ld_lookup=ld_lookup, slab_sd=0.45, draws=2000, tune=1500, chains=4, seed=42
    )
    print(f"[cJCI] Conservative: {meta_cons['elapsed_s']:.1f}s | div={meta_cons['divergences']} | rhat={meta_cons['rhat_max']}")

    res_ext, meta_ext = fit_cjci_extended(
        df, bg_df=bg_df, ld_lookup=ld_lookup, draws=2000, tune=1500, chains=4, seed=42
    )
    print(f"[cJCI] Extended:     {meta_ext['elapsed_s']:.1f}s | div={meta_ext['divergences']} | rhat={meta_ext['rhat_max']}")

    out = res_cons.copy()
    out["CPP_ext"] = res_ext["CPP_ext"].values
    out["w_eff_hs"] = res_ext["w_eff_hs"].values
    out["P_H4_cond_ext"] = res_ext["P_H4_cond_ext"].values
    out["eff_ext_mean"] = res_ext["eff_ext_mean"].values

    if naive_csv.exists():
        naive = pd.read_csv(naive_csv)
        out["CPP_uncalibrated_naive"] = out["key"].map(dict(zip(naive["key"], naive["CPP_uncalibrated_naive"])))

    out["seq_causal"] = ((out["fdr"] < 0.05) & (out["PP.H4"] > 0.75)).astype(int)
    out["cjci_cons_causal"] = (out["CPP_cons"] > 0.5).astype(int)
    out["cjci_ext_causal"] = (out["CPP_ext"] > 0.5).astype(int)
    out["dual_causal"] = ((out["CPP_cons"] > 0.5) & (out["CPP_ext"] > 0.5)).astype(int)

    out = out.sort_values("CPP_cons", ascending=False).reset_index(drop=True)
    out.to_csv(out_dir / "glioma_cjci_all144_results.csv", index=False)
    u_df.to_csv(out_dir / "glioma_cell_random_effect_u.csv", index=False)

    # Sensitivity 1: Mutually exclusive subtypes (GBM + non-GBM)
    df_sub = df[df["phenotype"].isin(["GBM", "non_GBM"])].copy().reset_index(drop=True)
    bg_sub = load_cell_background_stats(mr_all_csv, df_sub, phenotypes=["GBM", "non_GBM"])
    res_sub, u_sub, meta_sub = fit_cjci_conservative(
        df_sub, bg_df=bg_sub, ld_lookup=ld_lookup, slab_sd=0.45, draws=1500, tune=1000, chains=4, seed=42
    )
    res_sub = res_sub.merge(out[["key", "CPP_cons"]].rename(columns={"CPP_cons": "CPP_cons_all3"}), on="key", how="left")
    res_sub.to_csv(out_dir / "glioma_subtypes_only_sensitivity.csv", index=False)
    u_sub.to_csv(out_dir / "glioma_subtypes_only_u.csv", index=False)
    print(f"[Sensitivity 1] Subtypes-only r={res_sub['CPP_cons'].corr(res_sub['CPP_cons_all3']):.4f} | div={meta_sub['divergences']}")

    # Sensitivity 2: Slab prior scale (0.30, 0.45, 1.00)
    sens_prior = out[["key", "cell_type", "gene", "phenotype", "CPP_cons"]].rename(columns={"CPP_cons": "CPP_slab045"})
    for sd_val, tag in [(0.30, "CPP_slab030"), (1.00, "CPP_slab100")]:
        r_tmp, _, _ = fit_cjci_conservative(
            df, bg_df=bg_df, ld_lookup=ld_lookup, slab_sd=sd_val, draws=1000, tune=1000, chains=2, seed=42
        )
        sens_prior = sens_prior.merge(r_tmp[["key", "CPP_cons"]].rename(columns={"CPP_cons": tag}), on="key", how="left")
    sens_prior.to_csv(out_dir / "glioma_prior_sensitivity.csv", index=False)

    agree_dual = (out["cjci_cons_causal"] == out["cjci_ext_causal"]).mean()
    corr_dual = out["CPP_cons"].corr(out["CPP_ext"])
    print(
        f"[cJCI Summary] Dual-confirmed: {out['dual_causal'].sum()} loci "
        f"({out.loc[out['dual_causal'] == 1, 'gene'].nunique()} genes) | "
        f"agreement={agree_dual*100:.2f}% | r={corr_dual:.4f} -> {out_dir}"
    )


if __name__ == "__main__":
    main()
