#!/usr/bin/env python3
"""Generate Main Figure 1: motivating HSD17B13 bias analysis and four-layer cJCI-TPS architecture."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch, Rectangle
from matplotlib.gridspec import GridSpec

REPO_ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = REPO_ROOT / "outputs" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
PRE_DIR = REPO_ROOT / "data" / "precomputed"

# Strict 2-hue + monochrome architectural palette
COL_ACCENT    = "#E64B35"   # Sole focal accent (Layer 2 outline/badge + Panel a2 LD collapse)
COL_ACCENT_DK = "#B33222"   # Darker coral for crisp stroke / callout legibility
COL_SLATE     = "#2C446E"   # Deep editorial slate navy (Panel a clean metrics)
COL_SLATE_DK  = "#1B2C49"
COL_GRAY_BAR  = "#B8C2CC"   # Neutral gray for baseline/unadjusted bars in Panel a
COL_GRAY_BAR2 = "#CBD5E1"   # Lighter neutral gray for naive baseline in Panel a2
COL_INK       = "#1A202C"   # Primary dark charcoal ink (titles, math, badges)
COL_BODY      = "#334155"   # Secondary body charcoal
COL_MUTED     = "#64748B"   # Subtle gray for axes / secondary labels
COL_BAND_BG   = "#FAFAFB"   # Whisper-light neutral band fill
COL_MATH_BG   = "#F8FAFC"   # Clean subtle math strip fill
COL_BORDER    = "#CBD5E1"   # Crisp hairline card & band border
COL_DIVIDER   = "#E2E8F0"   # Ultra-subtle horizontal divider inside cards

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "stixsans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "mathtext.default": "regular",
    "axes.edgecolor": "#475569",
    "axes.linewidth": 0.85,
})


def add_box(ax, x, y, w, h, facecolor, edgecolor, lw=0.9, radius=0.008, ls="-", zorder=2):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.0,rounding_size={radius}",
        facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, linestyle=ls, zorder=zorder
    )
    ax.add_patch(patch)
    return patch


def add_arrow(ax, x0, y0, x1, y1, color="#475569", lw=1.3, ms=10.5, zorder=4):
    arr = FancyArrowPatch(
        (x0, y0), (x1, y1),
        arrowstyle=f"-|>,head_length={ms*0.55},head_width={ms*0.32}",
        color=color, linewidth=lw, mutation_scale=1.0, zorder=zorder
    )
    ax.add_patch(arr)


def load_hsd17b13_data():
    df = pd.read_csv(PRE_DIR / "glioma_cjci_all144_results.csv")
    sub = df[(df["gene"].str.startswith("HSD17B13")) & (df["phenotype"] == "non_GBM")].copy()
    sub["abs_b"] = sub["mr_b"].abs()
    sub["abs_z"] = (sub["mr_b"] / sub["mr_se"]).abs()
    label_map = {
        "Excitatory.neurons": "ExcN",
        "Oligodendrocytes": "Oligo",
        "Inhibitory.neurons": "InhN",
        "Astrocytes": "Astro",
        "OPCs...COPs": "OPCs",
    }
    sub["cell_short"] = sub["cell_type"].map(lambda x: label_map.get(x, x))
    sub = sub.sort_values("abs_b", ascending=True).reset_index(drop=True)
    return sub


def build_fig1_v3():
    hsd = load_hsd17b13_data()

    fig = plt.figure(figsize=(13.6, 12.5), dpi=300)
    fig.patch.set_facecolor("white")

    gs_outer = GridSpec(
        2, 1, figure=fig,
        height_ratios=[0.278, 0.722],
        hspace=0.085, left=0.025, right=0.975, top=0.985, bottom=0.015
    )

    # =========================================================================
    # PANEL a: REAL-DATA MOTIVATING EXAMPLE (frameless on white, 2-hue palette)
    # =========================================================================
    ax_a_bg = fig.add_subplot(gs_outer[0])
    ax_a_bg.set_xlim(0, 1)
    ax_a_bg.set_ylim(0, 1)
    ax_a_bg.axis("off")

    ax_a_bg.text(
        0.008, 0.945, "a", ha="left", va="center",
        fontsize=13.5, fontweight="bold", color=COL_INK, zorder=3
    )
    ax_a_bg.text(
        0.029, 0.945,
        r"Motivating Real-Data Example ($\mathit{HSD17B13}$, Non-GBM, 5 Brain Cell Types): Scale-Invariant $Z$ and Signed-LD Covariance",
        ha="left", va="center", fontsize=9.6, fontweight="bold", color=COL_INK, zorder=3
    )
    # Subtle full-width editorial rule separating Panel a and Panel b cleanly
    ax_a_bg.plot([0.004, 0.996], [0.002, 0.002], color=COL_DIVIDER, linewidth=0.9, zorder=2)

    a_bbox = ax_a_bg.get_position()
    y_bot = a_bbox.y0 + a_bbox.height * 0.160
    h_sub = a_bbox.height * 0.655

    # --- Panel a1: Neutral gray (distorted raw b) vs Deep slate navy (invariant Z) ---
    ax_a1 = fig.add_axes([
        a_bbox.x0 + a_bbox.width * 0.062,
        y_bot,
        a_bbox.width * 0.372,
        h_sub,
    ])
    ax_a1.set_facecolor("white")

    x_idx = np.arange(len(hsd))
    bar_w = 0.32
    offset = 0.205

    bars_b = ax_a1.bar(
        x_idx - offset, hsd["abs_b"].values, width=bar_w,
        color=COL_GRAY_BAR, edgecolor="#64748B", linewidth=0.75,
        label=r"Raw Wald $|\hat{b}_c|$ (+64% INT dropout spread)", zorder=3
    )
    ax_a1.set_ylabel(r"Raw Wald $|\hat{b}_c|$", color="#475569", fontsize=8.5, fontweight="bold")
    ax_a1.tick_params(axis="y", labelcolor="#475569", labelsize=8.0)
    ax_a1.set_ylim(0, 0.295)
    ax_a1.set_xlim(-0.55, 4.55)
    ax_a1.set_xticks(x_idx)
    ax_a1.set_xticklabels(hsd["cell_short"].values, fontsize=8.4, fontweight="bold", color=COL_INK)
    ax_a1.spines["top"].set_visible(False)
    ax_a1.grid(axis="y", linestyle=":", alpha=0.40, color="#CBD5E1", zorder=0)

    ax_a1_r = ax_a1.twinx()
    bars_z = ax_a1_r.bar(
        x_idx + offset, hsd["abs_z"].values, width=bar_w,
        color=COL_SLATE, edgecolor=COL_SLATE_DK, linewidth=0.75,
        label=r"Scale-invariant $|Z_c| = |\hat{b}_c/s_c|$ (1.1% spread)", zorder=3
    )
    ax_a1_r.set_ylabel(r"Scale-Invariant $|Z_c|$", color=COL_SLATE, fontsize=8.5, fontweight="bold")
    ax_a1_r.tick_params(axis="y", labelcolor=COL_SLATE, labelsize=8.0)
    ax_a1_r.set_ylim(0, 5.90)
    ax_a1_r.spines["top"].set_visible(False)

    for rect, val in zip(bars_b, hsd["abs_b"].values):
        ax_a1.text(rect.get_x() + rect.get_width() / 2 - 0.02, val + 0.006, f"{val:.3f}",
                   ha="center", va="bottom", fontsize=6.5, color="#475569", fontweight="bold", zorder=6)
    for rect, val in zip(bars_z, hsd["abs_z"].values):
        ax_a1_r.text(rect.get_x() + rect.get_width() / 2 + 0.02, val + 0.12, f"{val:.2f}",
                     ha="center", va="bottom", fontsize=6.5, color=COL_SLATE, fontweight="bold", zorder=6)

    ax_a1.set_title(
        r"1. INT Dropout Distorts $|\hat{b}_c|$ (+64%), Whereas $|Z_c|$ Is Invariant",
        fontsize=8.5, fontweight="bold", color=COL_INK, pad=6
    )
    h1, l1 = ax_a1.get_legend_handles_labels()
    h2, l2 = ax_a1_r.get_legend_handles_labels()
    ax_a1.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=6.8, frameon=True,
                 facecolor="white", edgecolor=COL_DIVIDER, borderpad=0.35)

    # --- Panel a2: Neutral gray (naive) vs Coral (high-LD collapse) & Deep slate (indep. borrowing) ---
    ax_a2 = fig.add_axes([
        a_bbox.x0 + a_bbox.width * 0.592,
        y_bot,
        a_bbox.width * 0.390,
        h_sub,
    ])
    ax_a2.set_facecolor("white")

    cats = [
        "High-LD Shared\n" + r"($\mathit{HSD17B13}$, $K=5$" + "\n" + r"mean $r^2=0.984$)",
        "Independent\ncis-eQTLs\n" + r"($K=5$, $r^2 < 0.10$)",
    ]
    y_pos = np.arange(len(cats))
    h_bar = 0.27

    ax_a2.barh(y_pos + h_bar / 2, [5.00, 5.00], height=h_bar, color=COL_GRAY_BAR2, edgecolor="#64748B",
               linewidth=0.75, zorder=3)
    ax_a2.barh(y_pos - h_bar / 2, [1.03, 5.00], height=h_bar, color=[COL_ACCENT, COL_SLATE],
               edgecolor=[COL_ACCENT_DK, COL_SLATE_DK], linewidth=0.85, zorder=3)

    ax_a2.set_yticks(y_pos)
    ax_a2.set_yticklabels(cats, fontsize=7.8, fontweight="bold", color=COL_INK)
    ax_a2.set_ylim(1.88, -0.52)
    ax_a2.set_xlim(0, 11.4)
    ax_a2.set_xticks([0, 1, 2, 3, 4, 5])
    ax_a2.set_xlabel(r"Effective Independent GWAS Tests ($W_{\mathrm{eff}}$)",
                     fontsize=8.3, fontweight="bold", color=COL_INK, labelpad=3)
    ax_a2.tick_params(axis="x", labelsize=8.0, colors=COL_INK)
    ax_a2.spines["top"].set_visible(False)
    ax_a2.spines["right"].set_visible(False)
    ax_a2.grid(axis="x", linestyle=":", alpha=0.40, color="#CBD5E1", zorder=0)

    ax_a2.text(1.20, 0 - h_bar / 2, r"$W_{\mathrm{eff}}=1.03 \rightarrow$ 1.3% FPR (68$\times$ $\downarrow$; CPP 0.235)",
               va="center", ha="left", fontsize=7.0, color=COL_ACCENT_DK, fontweight="bold")
    ax_a2.text(5.18, 0 + h_bar / 2, r"$W_{\mathrm{eff}}=5.00 \rightarrow$ 88.2% Shared-SNP FPR",
               va="center", ha="left", fontsize=7.0, color="#475569", fontweight="bold")
    ax_a2.text(5.18, 1 - h_bar / 2, r"$W_{\mathrm{eff}}=5.00 \rightarrow$ +22.1% power vs Seq.",
               va="center", ha="left", fontsize=7.0, color=COL_SLATE, fontweight="bold")
    ax_a2.text(5.18, 1 + h_bar / 2, r"$W_{\mathrm{eff}}=5.00$ (no LD penalty)",
               va="center", ha="left", fontsize=7.0, color="#475569")

    ax_a2.set_title(
        "2. LD Covariance Collapses Shared Noise Yet Keeps True Borrowing",
        fontsize=8.5, fontweight="bold", color=COL_INK, pad=6
    )

    leg_handles = [
        Patch(facecolor=COL_GRAY_BAR2, edgecolor="#64748B", linewidth=0.75,
              label=r"Naive independence ($\mathbf{R}_{\mathrm{err}}=\mathbf{I}_K$: $W_{\mathrm{eff}}=K$)"),
        Patch(facecolor=COL_ACCENT, edgecolor=COL_ACCENT_DK, linewidth=0.75,
              label=r"LD-aware cJCI: high-LD collapse ($W_{\mathrm{eff}} \approx 1$)"),
        Patch(facecolor=COL_SLATE, edgecolor=COL_SLATE_DK, linewidth=0.75,
              label=r"LD-aware cJCI: indep. borrowing ($W_{\mathrm{eff}} = K$)"),
    ]
    ax_a2.legend(handles=leg_handles, loc="lower right", fontsize=6.4, frameon=True,
                 facecolor="white", edgecolor=COL_DIVIDER, borderpad=0.30, labelspacing=0.25)

    # =========================================================================
    # PANEL b: ULTRA-MINIMALIST EDITORIAL 4-LAYER PROTOCOL ARCHITECTURE
    #   Monochrome charcoal/white/slate + ONE restrained coral outline on Layer 2
    # =========================================================================
    ax = fig.add_subplot(gs_outer[1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.008, 0.986, "b", ha="left", va="center", fontsize=13.5, fontweight="bold", color=COL_INK, zorder=3)
    ax.text(0.029, 0.986, "Four-Layer cJCI–TPS Protocol Architecture",
            ha="left", va="center", fontsize=9.8, fontweight="bold", color=COL_INK, zorder=3)

    # -------------------------------------------------------------------------
    # LAYER 1: Whisper-light monochrome band + pure white cards
    # -------------------------------------------------------------------------
    add_box(ax, 0.004, 0.775, 0.992, 0.181, COL_BAND_BG, COL_BORDER, lw=0.9, ls="-", radius=0.008, zorder=1)
    add_box(ax, 0.018, 0.929, 0.068, 0.020, COL_INK, COL_INK, lw=0, radius=0.0035, zorder=2)
    ax.text(0.052, 0.939, "LAYER 1", ha="center", va="center", fontsize=7.4, fontweight="bold", color="white", zorder=3)
    ax.text(0.096, 0.939, "Harmonized Single-Cell Genetic Evidence and Reference LD",
            ha="left", va="center", fontsize=9.1, fontweight="bold", color=COL_INK, zorder=3)

    cards1 = [
        (0.018, 0.308,
         "Single-Cell cis-eQTL & Glioma GWAS",
         "• Bryois 2022 snRNA-seq: 8 brain cell types\n  ($N = 192$ EUR donors, INT $\\mathrm{sdY} = 1$)\n• Melin 2017 GWAS (cc): All / GBM / Non-GBM\n  ($N = 30{,}657$ / $24{,}352$ / $23{,}989$)\n• 10,924 tests $\\rightarrow$ 144 loci ($P_{\\mathrm{MR}} < 0.005$)"),
        (0.346, 0.308,
         "1000G EUR Signed-LD Covariance",
         "• Direct PLINK .bed decoding aligned strictly\n  to effect allele (0/38 sign flips vs GWAS)\n• Scale-invariant Wald Z-scores:\n  $z_c = \\hat{b}_c / s_c$ (cancels dropout scaling)\n• Finite-sample signed matrix $\\mathbf{R}_{\\mathrm{err},gp}$"),
        (0.674, 0.308,
         "Data-Only Colocalization Bayes Factor",
         "• Full cis-window coloc.abf (allele-matched,\n  EUR MAF, exact case–control $N$ and $s$)\n• Data-only marginal log Bayes factor:\n  $\\log\\,\\mathrm{BF}_{43} = \\log\\,\\mathrm{BF}_{H_4} - \\log\\,\\mathrm{BF}_{H_3}$\n• Multi-signal coloc.susie verification"),
    ]
    for cx, cw, title, body in cards1:
        add_box(ax, cx, 0.788, cw, 0.132, "white", COL_BORDER, lw=0.85, radius=0.006, zorder=2)
        ax.text(cx + cw / 2, 0.904, title, ha="center", va="center",
                fontsize=8.8, fontweight="bold", color=COL_INK, zorder=3)
        ax.plot([cx + 0.014, cx + cw - 0.014], [0.889, 0.889], color=COL_DIVIDER, linewidth=0.75, zorder=3)
        ax.text(cx + 0.012, 0.837, body, ha="left", va="center",
                fontsize=7.6, color=COL_BODY, linespacing=1.28, zorder=3)

    for xarr in (0.172, 0.500, 0.828):
        add_arrow(ax, xarr, 0.774, xarr, 0.736)

    # -------------------------------------------------------------------------
    # LAYER 2: SOLE FOCAL HIGHLIGHT — clean white band + restrained coral dashed outline & badge
    # -------------------------------------------------------------------------
    add_box(ax, 0.004, 0.469, 0.992, 0.266, "#FFFFFF", COL_ACCENT, lw=1.25, ls="--", radius=0.008, zorder=1)
    add_box(ax, 0.018, 0.707, 0.068, 0.020, COL_ACCENT, COL_ACCENT, lw=0, radius=0.0035, zorder=2)
    ax.text(0.052, 0.717, "LAYER 2", ha="center", va="center", fontsize=7.4, fontweight="bold", color="white", zorder=3)
    ax.text(0.096, 0.717, "cJCI Core Engine (Sufficient Statistics + Three-State Orthogonal Likelihood + Full-Genome Calibration)",
            ha="left", va="center", fontsize=9.1, fontweight="bold", color=COL_INK, zorder=3)

    # Card 2.1
    add_box(ax, 0.018, 0.484, 0.309, 0.213, "white", COL_BORDER, lw=0.9, radius=0.006, zorder=2)
    ax.text(0.1725, 0.679, "1. Exact Z-Scale Sufficient Statistic", ha="center", va="center",
            fontsize=8.8, fontweight="bold", color=COL_INK, zorder=3)
    ax.plot([0.032, 0.313], [0.664, 0.664], color=COL_DIVIDER, linewidth=0.75, zorder=3)
    add_box(ax, 0.028, 0.581, 0.289, 0.074, COL_MATH_BG, COL_DIVIDER, lw=0.75, radius=0.004, zorder=2.5)
    ax.text(0.1725, 0.636,
            r"$W_{gp} = \mathbf{1}^\top \mathbf{R}_{\mathrm{err},gp}^{-1}\mathbf{1},\quad B_{gp} = \mathbf{1}^\top \mathbf{R}_{\mathrm{err},gp}^{-1}\mathbf{z}_{gp}$",
            ha="center", va="center", fontsize=8.2, color=COL_INK, zorder=3)
    ax.text(0.1725, 0.599,
            r"$\tilde{Z}_{gp} = B_{gp}/\sqrt{W_{gp}} \sim \mathcal{N}(\eta_{gp}\sqrt{W_{gp}},\, 1)$",
            ha="center", va="center", fontsize=8.4, fontweight="bold", color=COL_INK, zorder=3)
    ax.text(0.030, 0.530,
            "• High-LD shared SNP ($r^2 \\approx 0.98$): $W_{gp} \\approx 1.03$\n"
            "  $\\rightarrow$ 68$\\times$ fewer shared-SNP false positives\n"
            "• Independent cis-eQTLs ($r^2 < 0.1$): $W_{gp} = K$\n"
            "  $\\rightarrow$ Full cross-cell borrowing (+22.1% power)",
            ha="left", va="center", fontsize=7.55, color=COL_BODY, linespacing=1.30, zorder=3)

    # Card 2.2
    add_box(ax, 0.3455, 0.484, 0.309, 0.213, "white", COL_BORDER, lw=0.9, radius=0.006, zorder=2)
    ax.text(0.500, 0.679, "2. Zero-Double-Counting 3-State Model", ha="center", va="center",
            fontsize=8.8, fontweight="bold", color=COL_INK, zorder=3)
    ax.plot([0.3595, 0.6405], [0.664, 0.664], color=COL_DIVIDER, linewidth=0.75, zorder=3)
    add_box(ax, 0.3555, 0.581, 0.289, 0.074, COL_MATH_BG, COL_DIVIDER, lw=0.75, radius=0.004, zorder=2.5)
    ax.text(0.500, 0.636,
            r"$H_0\ \mathrm{(Null)} \quad \mathrm{vs} \quad H_3\ \mathrm{(LD\text{-}Conf)} \quad \mathrm{vs} \quad H_4\ \mathrm{(Causal)}$",
            ha="center", va="center", fontsize=8.0, fontweight="bold", color=COL_INK, zorder=3)
    ax.text(0.500, 0.599,
            r"$\mathrm{CPP}_i = P(\mathrm{Active}_{gp}\mid \tilde{Z}_{gp})\cdot P(H_4\mid \mathrm{Active}, \log\,\mathrm{BF}_{43,i})$",
            ha="center", va="center", fontsize=7.85, fontweight="bold", color=COL_INK, zorder=3)
    ax.text(0.3575, 0.530,
            "• MR alone governs Active ($H_3 \\cup H_4$) vs $H_0$\n"
            "• $\\log\\,\\mathrm{BF}_{43}$ + uniform $H_0$ ref (0.5) separates\n"
            "  $H_4$ vs $H_3$ with zero GWAS double-counting\n"
            "• Weighted by $W_{gp}/K_{gp}$ for unbiased $u_c$",
            ha="left", va="center", fontsize=7.55, color=COL_BODY, linespacing=1.30, zorder=3)

    # Card 2.3
    add_box(ax, 0.673, 0.484, 0.309, 0.213, "white", COL_BORDER, lw=0.9, radius=0.006, zorder=2)
    ax.text(0.8275, 0.679, "3. Full-Genome Calibration (10,924 Tests)", ha="center", va="center",
            fontsize=8.8, fontweight="bold", color=COL_INK, zorder=3)
    ax.plot([0.687, 0.968], [0.664, 0.664], color=COL_DIVIDER, linewidth=0.75, zorder=3)
    add_box(ax, 0.683, 0.593, 0.289, 0.062, COL_MATH_BG, COL_DIVIDER, lw=0.75, radius=0.004, zorder=2.5)
    ax.text(0.8275, 0.624,
            r"$\log L_{\mathrm{full}} = \sum_{\mathrm{sel}}\,\log p(\tilde{Z}_{gp}) + \sum_{c=1}^{C}\,N_{\mathrm{unsel},c}\,\log P(|Z| \leq z_\alpha)$",
            ha="center", va="center", fontsize=7.65, color=COL_INK, zorder=3)
    ax.text(0.685, 0.536,
            "• $\\mathcal{O}(C)$ exact unselected likelihood across all\n"
            "  10,780 background tests (incl. Pericytes 0/54)\n"
            "• Anchors global prior $\\alpha_0 = -6.03$ and\n"
            "  removes Winner's Curse ascertainment bias\n"
            "• Estimates power-adjusted cell propensity $u_c$",
            ha="left", va="center", fontsize=7.55, color=COL_BODY, linespacing=1.28, zorder=3)

    add_arrow(ax, 0.30, 0.468, 0.30, 0.428)
    add_arrow(ax, 0.70, 0.468, 0.70, 0.428)

    # -------------------------------------------------------------------------
    # LAYER 3: Pure monochrome white cards + hairline verification strip
    # -------------------------------------------------------------------------
    add_box(ax, 0.004, 0.230, 0.992, 0.197, COL_BAND_BG, COL_BORDER, lw=0.9, ls="-", radius=0.008, zorder=1)
    add_box(ax, 0.018, 0.400, 0.068, 0.020, COL_INK, COL_INK, lw=0, radius=0.0035, zorder=2)
    ax.text(0.052, 0.410, "LAYER 3", ha="center", va="center", fontsize=7.4, fontweight="bold", color="white", zorder=3)
    ax.text(0.096, 0.410, "Dual-Model Structural Robustness and Multi-Signal Fine-Mapping (PyMC v5 NUTS, 0 Divergences)",
            ha="left", va="center", fontsize=9.1, fontweight="bold", color=COL_INK, zorder=3)

    # Conservative card — pure monochrome
    add_box(ax, 0.018, 0.278, 0.467, 0.114, "white", COL_BORDER, lw=0.85, radius=0.006, zorder=2)
    ax.text(0.032, 0.375, "Conservative cJCI (Primary Confirmation Model)", ha="left", va="center",
            fontsize=8.8, fontweight="bold", color=COL_INK, zorder=3)
    ax.plot([0.032, 0.471], [0.361, 0.361], color=COL_DIVIDER, linewidth=0.75, zorder=3)
    ax.text(0.032, 0.318,
            "• Rao–Blackwellized discrete Spike-and-Slab ($\\tau_{\\mathrm{slab}} = 0.45$)\n"
            "• Weakly regularized cell intercepts: $u_c \\sim \\mathcal{N}(0, \\sigma_{\\mathrm{cell}}^2)$\n"
            "• 4 chains $\\times$ 2,000 draws: 0 divergences, max $\\hat{R} = 1.0013$ (8.8 s)",
            ha="left", va="center", fontsize=7.7, color=COL_BODY, linespacing=1.30, zorder=3)

    # Extended card — pure monochrome
    add_box(ax, 0.515, 0.278, 0.467, 0.114, "white", COL_BORDER, lw=0.85, radius=0.006, zorder=2)
    ax.text(0.529, 0.375, "Extended cJCI (Adaptive Prior + Lineage Covariance)", ha="left", va="center",
            fontsize=8.8, fontweight="bold", color=COL_INK, zorder=3)
    ax.plot([0.529, 0.968], [0.361, 0.361], color=COL_DIVIDER, linewidth=0.75, zorder=3)
    ax.text(0.529, 0.318,
            "• 61-pt quantile-quadrature Regularized Horseshoe ($\\tau_0 = 0.45, c = 1.5, \\lambda_g \\sim t_3^+$)\n"
            "• LKJ($\\eta = 2$) Cholesky-correlated cell covariance: $\\mathbf{u} = \\mathbf{L}\\mathbf{u}_z$\n"
            "• 4 chains $\\times$ 2,000 draws: 0 divergences, max $\\hat{R} = 1.0087$ (117.5 s)",
            ha="left", va="center", fontsize=7.7, color=COL_BODY, linespacing=1.30, zorder=3)

    # Minimalist neutral verification bar
    add_box(ax, 0.050, 0.240, 0.900, 0.027, "#FFFFFF", COL_BORDER, lw=0.8, radius=0.005, zorder=2)
    ax.text(0.500, 0.2535,
            "Dual-Model Agreement: 99.3% (143/144, r = 0.9971)   |   Subtypes-Only: 100% (r = 0.9996)   |   coloc.susie: r = 0.9953 (15 dual-CS loci)",
            ha="center", va="center", fontsize=7.95, fontweight="bold", color=COL_INK, zorder=3)

    add_arrow(ax, 0.500, 0.229, 0.500, 0.191, lw=1.45)

    # -------------------------------------------------------------------------
    # LAYER 4: Pure monochrome cards + restrained architectural Top-5 output table
    # -------------------------------------------------------------------------
    add_box(ax, 0.004, 0.009, 0.992, 0.181, COL_BAND_BG, COL_BORDER, lw=0.9, ls="-", radius=0.008, zorder=1)
    add_box(ax, 0.018, 0.163, 0.068, 0.020, COL_INK, COL_INK, lw=0, radius=0.0035, zorder=2)
    ax.text(0.052, 0.173, "LAYER 4", ha="center", va="center", fontsize=7.4, fontweight="bold", color="white", zorder=3)
    ax.text(0.096, 0.173, "Causally Gated, Zero-Anchored Four-Dimensional Target Prioritization Score (TPS) — 13 Confirmed Genes / 7 Loci",
            ha="left", va="center", fontsize=9.1, fontweight="bold", color=COL_INK, zorder=3)

    dims = [
        (0.018, 0.181, "Causal (0.40)",       "Dual-model CPP +\nmulti-cell causal count"),
        (0.211, 0.188, "Expression (0.25)",   "4 scRNA-seq cohorts\n$\\log_2(\\mathrm{FC}) \\times \\bar{\\tau}_g$"),
        (0.411, 0.181, "Comm. (0.15)",        "Full GBM CellChat\n(93 pathways, 2,555 pairs)"),
        (0.604, 0.181, "Druggability (0.20)", "OpenTargets v4 tiered\nSM + AB tractability"),
    ]
    for dx, dw, dt, db in dims:
        add_box(ax, dx, 0.024, dw, 0.128, "white", COL_BORDER, lw=0.85, radius=0.006, zorder=2)
        ax.text(dx + dw / 2, 0.127, dt, ha="center", va="center",
                fontsize=8.6, fontweight="bold", color=COL_INK, zorder=3)
        ax.plot([dx + 0.014, dx + dw - 0.014], [0.109, 0.109], color=COL_DIVIDER, linewidth=0.75, zorder=3)
        ax.text(dx + dw / 2, 0.066, db, ha="center", va="center",
                fontsize=7.55, color=COL_BODY, linespacing=1.32, zorder=3)

    add_arrow(ax, 0.789, 0.088, 0.812, 0.088, color=COL_INK, lw=1.45)

    # Restrained editorial Top-5 Targets card: white body + crisp dark charcoal border & header strip
    add_box(ax, 0.816, 0.024, 0.166, 0.128, "white", COL_INK, lw=1.15, radius=0.006, zorder=2)
    # Compact dark header bar neatly tucked inside top of card
    add_box(ax, 0.817, 0.124, 0.164, 0.027, COL_INK, COL_INK, lw=0, radius=0.004, zorder=2.5)
    ax.add_patch(Rectangle((0.817, 0.124), 0.164, 0.007, facecolor=COL_INK, edgecolor="none", zorder=2.6))
    ax.text(0.899, 0.1375, "Top-5 Targets (TPS)", ha="center", va="center",
            fontsize=8.2, fontweight="bold", color="white", zorder=3)

    top5_lines = [
        ("1.", "EGFR",    "0.783"),
        ("2.", "GALNT6",  "0.710"),
        ("3.", "SLC16A8", "0.691"),
        ("4.", "JAK1",    "0.609"),
        ("5.", "PICK1",   "0.579"),
    ]
    for idx_t, (rk, gn, sc) in enumerate(top5_lines):
        yt = 0.110 - idx_t * 0.0185
        ax.text(0.831, yt, rk, ha="left", va="center", fontsize=7.4, fontweight="bold", color=COL_MUTED, zorder=3)
        ax.text(0.850, yt, gn, ha="left", va="center", fontsize=7.6, fontweight="bold", style="italic", color=COL_INK, zorder=3)
        ax.text(0.967, yt, sc, ha="right", va="center", fontsize=7.4, fontweight="bold", color=COL_BODY, zorder=3)

    for ext in ("pdf", "svg", "png"):
        out_p = FIG_DIR / f"Figure_1_cjci_schematic.{ext}"
        fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Fig 1] Exported Figure 1 -> {FIG_DIR}/Figure_1_cjci_schematic.{{pdf,svg,png}}")


if __name__ == "__main__":
    build_fig1_v3()
