"""Command-line interface `cjci-run` for reproducible cJCI execution."""
from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd

from . import __version__
from .ld_covariance import load_cell_background_stats, load_ld_lookup
from .model import fit_cjci_conservative, fit_cjci_extended


def main():
    parser = argparse.ArgumentParser(
        prog="cjci-run",
        description="Run LD-aware cell-type-resolved Joint Causal Inference (cJCI).",
    )
    parser.add_argument("--version", action="version", version=f"cjci-tps {__version__}")
    parser.add_argument(
        "--input",
        required=True,
        help="CSV with ascertained loci (cell_type, gene, phenotype, mr_b, mr_se, log_BF_43, lead_snp, beta_exposure, F).",
    )
    parser.add_argument(
        "--mr-all",
        default=None,
        help="Optional full-genome MR CSV for exact O(C) ascertainment calibration.",
    )
    parser.add_argument(
        "--ld",
        default=None,
        help="Optional effect-allele-aligned pairwise LD CSV (snp_a, snp_b, r_signed).",
    )
    parser.add_argument("--out-dir", required=True, help="Output directory for cJCI results.")
    parser.add_argument("--draws", type=int, default=2000)
    parser.add_argument("--tune", type=int, default=1500)
    parser.add_argument("--chains", type=int, default=4)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--skip-extended", action="store_true")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(args.input)
    bg_df = load_cell_background_stats(args.mr_all, df) if args.mr_all else None
    ld_lookup = load_ld_lookup(args.ld)

    res_cons, u_df, meta_cons = fit_cjci_conservative(
        df,
        bg_df=bg_df,
        ld_lookup=ld_lookup,
        draws=args.draws,
        tune=args.tune,
        chains=args.chains,
        seed=args.seed,
    )
    print(
        f"[cjci-run] Conservative done in {meta_cons['elapsed_s']:.1f}s | "
        f"div={meta_cons['divergences']} | max_rhat={max(meta_cons['rhat_max'].values()):.4f}"
    )

    if not args.skip_extended:
        res_ext, meta_ext = fit_cjci_extended(
            df,
            bg_df=bg_df,
            ld_lookup=ld_lookup,
            draws=args.draws,
            tune=args.tune,
            chains=args.chains,
            seed=args.seed,
        )
        print(
            f"[cjci-run] Extended     done in {meta_ext['elapsed_s']:.1f}s | "
            f"div={meta_ext['divergences']} | max_rhat={max(meta_ext['rhat_max'].values()):.4f}"
        )
        for col in ["CPP_ext", "w_eff_hs", "P_H4_cond_ext", "eff_ext_mean"]:
            res_cons[col] = res_ext[col].values

    res_cons.sort_values("CPP_cons", ascending=False).to_csv(out_dir / "cjci_results.csv", index=False)
    u_df.to_csv(out_dir / "cjci_cell_effects_u.csv", index=False)
    print(f"[cjci-run] Saved outputs -> {out_dir}")


if __name__ == "__main__":
    main()
