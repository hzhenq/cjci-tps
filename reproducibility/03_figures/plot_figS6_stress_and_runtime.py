#!/usr/bin/env python3
"""Generate Supplementary Figure S6: non-ideal stress tests (A-D) and O(C) runtime scaling."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = REPO_ROOT / "data" / "precomputed"
FIG_DIR = REPO_ROOT / "outputs" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Global locked 6-method palette (100% synced with Fig 2 and Fig S1!)
METHOD_ORDER = [
    "cJCI_Conservative",
    "cJCI_Extended",
    "INTACT",
    "coloc_PPH4_075",
    "Sequential_MR_coloc",
    "Naive_Indep_cJCI",
]
METHOD_LABELS = {
    "cJCI_Conservative": "cJCI (Cons)",
    "cJCI_Extended": "cJCI (Ext)",
    "INTACT": "INTACT (2023)",
    "coloc_PPH4_075": "coloc.abf",
    "Sequential_MR_coloc": "Seq. MR+coloc",
    "Naive_Indep_cJCI": "Naive-Indep",
}
METHOD_COLORS = {
    "cJCI_Conservative": "#E64B35",
    "cJCI_Extended": "#F28E2B",
    "INTACT": "#3C5488",
    "coloc_PPH4_075": "#8491B4",
    "Sequential_MR_coloc": "#4DBBD5",
    "Naive_Indep_cJCI": "#9E6B99",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "stixsans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "mathtext.default": "regular",
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
})


def style_ax(ax, panel_letter: str, title: str):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.45, zorder=0)
    ax.set_title(title, fontsize=9.6, fontweight="bold", color="#1A202C", pad=8, loc="left")
    ax.text(-0.13, 1.09, panel_letter, transform=ax.transAxes,
            fontsize=13.5, fontweight="bold", color="#1A202C", va="top", ha="left")


def main():
    df_a = pd.read_csv(OUT_DIR / "stress_A_global_null.csv")
    df_b = pd.read_csv(OUT_DIR / "stress_B_partial_causal.csv")
    df_c = pd.read_csv(OUT_DIR / "stress_C_antagonistic.csv")
    df_d = pd.read_csv(OUT_DIR / "stress_D_neql_gradient.csv")
    sc_df = pd.read_csv(OUT_DIR / "scaling_benchmark.csv")

    fig, axes = plt.subplots(2, 3, figsize=(15.4, 9.2), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.055, right=0.985, top=0.945, bottom=0.095, wspace=0.28, hspace=0.40)

    x = np.arange(len(METHOD_ORDER))
    short_xticks = [METHOD_LABELS[m] for m in METHOD_ORDER]

    # =========================================================================
    # PANEL a: Stress Test A — Global Pure Null
    # =========================================================================
    ax = axes[0, 0]
    style_ax(ax, "a", "Stress A: Global Pure Null (0 Causal / 7,506 Tests)")
    g_a = df_a.groupby("method").agg(
        fp_m=("n_false_positives", "mean"),
        fp_s=("n_false_positives", "std"),
        sh_m=("shared_snp_FPR", "mean"),
    ).reindex(METHOD_ORDER)

    colors = [METHOD_COLORS[m] for m in METHOD_ORDER]
    yerr_a_lo = np.minimum(g_a["fp_m"].values, g_a["fp_s"].fillna(0).values)
    yerr_a_hi = g_a["fp_s"].fillna(0).values
    bars = ax.bar(x, g_a["fp_m"].values, yerr=[yerr_a_lo, yerr_a_hi], capsize=3.5,
                  color=colors, edgecolor="#2D3748", linewidth=0.7, alpha=0.93, zorder=3)
    ymax_a = max(float((g_a["fp_m"] + g_a["fp_s"].fillna(0)).max()) * 1.24, 5.0)
    ax.set_ylim(0, ymax_a)
    for rect, m_val, s_val, sh_val in zip(bars, g_a["fp_m"].values, yerr_a_hi, g_a["sh_m"].values):
        ax.text(rect.get_x() + rect.get_width() / 2, m_val + s_val + ymax_a * 0.02,
                f"{m_val:.1f}\n({sh_val*100:.1f}%)" if sh_val > 0 else f"{m_val:.1f}\n(0%)",
                ha="center", va="bottom", fontsize=6.9, color="#1A202C", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(short_xticks, rotation=26, ha="right", fontsize=8.0)
    ax.set_ylabel("Mean False Positives / Genome\n(label: Shared-SNP Null FPR)", fontsize=8.5, fontweight="bold")

    # =========================================================================
    # PANEL b: Stress Test B — Partial-Causal (1-of-4) Recall vs Bystander FPR
    # =========================================================================
    ax = axes[0, 1]
    style_ax(ax, "b", "Stress B: Partial-Causal 1-of-4 Blocks (Indep. LD)")
    g_b = df_b.groupby("method").agg(
        rec_m=("partial_causal_recall", "mean"),
        rec_s=("partial_causal_recall", "std"),
        byst_m=("bystander_null_FPR", "mean"),
        byst_s=("bystander_null_FPR", "std"),
    ).reindex(METHOD_ORDER)

    w = 0.37
    rec_hi = np.minimum(100.0 - g_b["rec_m"].values * 100, g_b["rec_s"].fillna(0).values * 100)
    rec_lo = np.minimum(g_b["rec_m"].values * 100, g_b["rec_s"].fillna(0).values * 100)
    b1 = ax.bar(x - w / 2, g_b["rec_m"].values * 100, yerr=[rec_lo, rec_hi],
                width=w, capsize=2.8, color="#3C5488", edgecolor="#1E2F54", linewidth=0.7,
                label="True Causal-Cell Recall (%)", zorder=3)
    b2 = ax.bar(x + w / 2, g_b["byst_m"].values * 100, yerr=g_b["byst_s"].fillna(0).values * 100,
                width=w, capsize=2.8, color="#E64B35", edgecolor="#8F2617", linewidth=0.7,
                label="Bystander Null-Cell FPR (%)", zorder=3)
    ax.set_ylim(0, 122)
    for rect, mv, sv in zip(b1, g_b["rec_m"].values * 100, rec_hi):
        ax.text(rect.get_x() + rect.get_width() / 2, mv + sv + 2.0, f"{mv:.1f}",
                ha="center", va="bottom", fontsize=6.5, color="#1E2F54", fontweight="bold")
    for rect, mv, sv in zip(b2, g_b["byst_m"].values * 100, g_b["byst_s"].fillna(0).values * 100):
        ax.text(rect.get_x() + rect.get_width() / 2, mv + sv + 2.0, f"{mv:.1f}",
                ha="center", va="bottom", fontsize=6.5, color="#8F2617", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(short_xticks, rotation=26, ha="right", fontsize=8.0)
    ax.set_ylabel("Rate (%)", fontsize=8.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.3, frameon=True, facecolor="white", edgecolor="#CBD5E0")

    # =========================================================================
    # PANEL c: Stress Test C — Antagonistic (2+/2-) vs Concordant (4+) Power
    # =========================================================================
    ax = axes[0, 2]
    style_ax(ax, "c", "Stress C: Antagonistic (2+/2−) vs Concordant (4+)")
    g_c = df_c.groupby("method").agg(
        conc_m=("concordant_power", "mean"),
        conc_s=("concordant_power", "std"),
        ant_m=("antagonistic_power", "mean"),
        ant_s=("antagonistic_power", "std"),
    ).reindex(METHOD_ORDER)

    c_lo = np.minimum(g_c["conc_m"].values * 100, g_c["conc_s"].fillna(0).values * 100)
    c_hi = g_c["conc_s"].fillna(0).values * 100
    a_lo = np.minimum(g_c["ant_m"].values * 100, g_c["ant_s"].fillna(0).values * 100)
    a_hi = g_c["ant_s"].fillna(0).values * 100

    b1 = ax.bar(x - w / 2, g_c["conc_m"].values * 100, yerr=[c_lo, c_hi],
                width=w, capsize=2.8, color="#3C5488", edgecolor="#1E2F54", linewidth=0.7,
                label="Concordant 4-Cell Power (%)", zorder=3)
    b2 = ax.bar(x + w / 2, g_c["ant_m"].values * 100, yerr=[a_lo, a_hi],
                width=w, capsize=2.8, color="#F28E2B", edgecolor="#9C560E", linewidth=0.7,
                label="Antagonistic 2+/2− Power (%)", zorder=3)
    ax.set_ylim(0, 118)
    for rect, mv, sv in zip(b1, g_c["conc_m"].values * 100, c_hi):
        ax.text(rect.get_x() + rect.get_width() / 2, mv + sv + 2.0, f"{mv:.1f}",
                ha="center", va="bottom", fontsize=6.4, color="#1E2F54", fontweight="bold")
    for rect, mv, sv in zip(b2, g_c["ant_m"].values * 100, a_hi):
        ax.text(rect.get_x() + rect.get_width() / 2, mv + sv + 2.0, f"{mv:.1f}",
                ha="center", va="bottom", fontsize=6.4, color="#9C560E", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(short_xticks, rotation=26, ha="right", fontsize=8.0)
    ax.set_ylabel("Causal Power (%)", fontsize=8.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.3, frameon=True, facecolor="white", edgecolor="#CBD5E0")

    # =========================================================================
    # PANEL d: Stress Test D — N_eQTL Gradient (dodged error bars + weak-power callout!)
    # =========================================================================
    ax = axes[1, 0]
    style_ax(ax, "d", r"Stress D: $N_{\mathrm{eQTL}}$ Gradient (100, 192, 500)")
    g_d = df_d.groupby(["N_eQTL", "method"]).agg(
        auc_m=("AUROC", "mean"),
        auc_s=("AUROC", "std"),
        med_f=("median_F", "mean"),
    ).reset_index()

    ns = [100, 192, 500]
    x_pos = np.arange(len(ns), dtype=float)
    dodges = {
        "cJCI_Conservative": -0.075,
        "cJCI_Extended":     -0.045,
        "INTACT":            -0.015,
        "coloc_PPH4_075":    +0.015,
        "Sequential_MR_coloc": +0.045,
        "Naive_Indep_cJCI":  +0.075,
    }
    markers = {
        "cJCI_Conservative": "o",
        "cJCI_Extended": "s",
        "INTACT": "^",
        "coloc_PPH4_075": "D",
        "Sequential_MR_coloc": "v",
        "Naive_Indep_cJCI": "X",
    }
    d_leg_labels = {
        "cJCI_Conservative": "cJCI (Cons): 0–5% FPR",
        "cJCI_Extended": "cJCI (Ext): 0–5% FPR",
        "INTACT": "INTACT (2023)",
        "coloc_PPH4_075": "coloc.abf",
        "Sequential_MR_coloc": "Seq. MR+coloc",
        "Naive_Indep_cJCI": "Naive-Indep (uncal.: 60–84% FPR)",
    }

    for m in METHOD_ORDER:
        sub = g_d[g_d["method"] == m].set_index("N_eQTL").reindex(ns)
        if m.startswith("cJCI"):
            ls, lw, alp, zo = "-", 2.1, 0.96, 5
        elif m == "Naive_Indep_cJCI":
            ls, lw, alp, zo = ":", 1.5, 0.68, 2
        else:
            ls, lw, alp, zo = "--", 1.4, 0.88, 3
        ax.errorbar(
            x_pos + dodges[m], sub["auc_m"].values, yerr=sub["auc_s"].fillna(0).values,
            marker=markers[m], color=METHOD_COLORS[m], linestyle=ls, linewidth=lw,
            alpha=alp, markersize=5.8, capsize=2.6, label=d_leg_labels[m], zorder=zo
        )

    f_labels = []
    for n_val in ns:
        mf = g_d[g_d["N_eQTL"] == n_val]["med_f"].mean()
        f_labels.append(f"N = {n_val}\n(median F = {mf:.0f})")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(f_labels, fontsize=8.0, fontweight="bold")
    ax.set_ylabel("AUROC (Mean ± SD)", fontsize=8.5, fontweight="bold")
    ax.set_ylim(0.49, 1.07)
    ax.set_xlim(-0.28, 2.30)

    # Decisive N=100 weak-instrument power highlight box
    ax.text(
        2.22, 0.515,
        "At N = 100 (weak IV):\ncJCI weak power: 91.0–91.8%\nSeq. / coloc.abf: 4.4%",
        ha="right", va="bottom", fontsize=6.9, fontweight="bold", color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF7F6", edgecolor="#E64B35", linewidth=0.9),
        zorder=6
    )
    ax.legend(loc="upper left", ncol=2, fontsize=6.2, frameon=True,
              facecolor="white", edgecolor="#CBD5E0", columnspacing=0.9, handlelength=2.0)

    # =========================================================================
    # PANEL e: Runtime Scaling vs Ascertained Loci (locked Cons/Ext palette!)
    # =========================================================================
    ax = axes[1, 1]
    style_ax(ax, "e", r"Runtime Scaling vs Ascertained Loci ($N_{\mathrm{sel}}$)")
    sc_sel = sc_df[sc_df["mode"] == "Vary_N_sel"].groupby(["n_sel_target", "model"]).agg(
        t_m=("wall_sec", "mean"),
        t_s=("wall_sec", "std"),
    ).reset_index()

    ymax_e = float((sc_sel["t_m"] + sc_sel["t_s"].fillna(0)).max()) * 1.25
    for m_key, lbl, col, mk in [
        ("cJCI_Conservative", "cJCI Conservative (4 chains)", "#E64B35", "o"),
        ("cJCI_Extended", "cJCI Extended 61-pt + LKJ (4 chains)", "#F28E2B", "s"),
    ]:
        sub = sc_sel[sc_sel["model"] == m_key].sort_values("n_sel_target")
        ax.errorbar(
            sub["n_sel_target"].values, sub["t_m"].values, yerr=sub["t_s"].fillna(0).values,
            marker=mk, color=col, linewidth=2.2, markersize=6.5, capsize=3.5, label=lbl, zorder=4
        )
        for xv, yv, sv in zip(sub["n_sel_target"].values, sub["t_m"].values, sub["t_s"].fillna(0).values):
            ax.text(xv, yv + sv + ymax_e * 0.025, f"{yv:.1f} s",
                    ha="center", va="bottom", fontsize=7.3, color=col, fontweight="bold")

    ax.set_xticks([50, 150, 300, 600])
    ax.set_xlim(10, 650)
    ax.set_xlabel(r"Ascertained Loci ($N_{\mathrm{sel}}$, $N_{\mathrm{tested}} = 10{,}000$)", fontsize=8.5, fontweight="bold")
    ax.set_ylabel("Wall-Clock Runtime (s)", fontsize=8.5, fontweight="bold")
    ax.set_ylim(0, ymax_e)
    ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", edgecolor="#CBD5E0")

    # =========================================================================
    # PANEL f: Exact O(C) Background Invariance vs N_tested
    # =========================================================================
    ax = axes[1, 2]
    style_ax(ax, "f", r"Exact $\mathcal{O}(C)$ Invariance vs Genome Size ($N_{\mathrm{tested}}$)")
    sc_bg = sc_df[sc_df["mode"] == "Vary_N_tested_O_C"].groupby(["n_tested", "model"]).agg(
        t_m=("wall_sec", "mean"),
        t_s=("wall_sec", "std"),
    ).reset_index()

    x_bg = np.arange(3)
    bg_vals = [10000, 50000, 200000]
    ymax_f = float((sc_bg["t_m"] + sc_bg["t_s"].fillna(0)).max()) * 1.32
    for m_key, lbl, col, mk in [
        ("cJCI_Conservative", r"cJCI Conservative (flat $\mathcal{O}(C)$)", "#E64B35", "o"),
        ("cJCI_Extended", r"cJCI Extended (flat $\mathcal{O}(C)$)", "#F28E2B", "s"),
    ]:
        sub = sc_bg[sc_bg["model"] == m_key].set_index("n_tested").reindex(bg_vals)
        ax.errorbar(
            x_bg, sub["t_m"].values, yerr=sub["t_s"].fillna(0).values,
            marker=mk, color=col, linewidth=2.2, markersize=6.5, capsize=3.5, label=lbl, zorder=4
        )
        for xv, yv, sv in zip(x_bg, sub["t_m"].values, sub["t_s"].fillna(0).values):
            ax.text(xv, yv + sv + ymax_f * 0.025, f"{yv:.1f} s",
                    ha="center", va="bottom", fontsize=7.3, color=col, fontweight="bold")

    ax.set_xticks(x_bg)
    ax.set_xticklabels(["10,000", "50,000", "200,000"], fontsize=8.4, fontweight="bold")
    ax.set_xlim(-0.25, 2.25)
    ax.set_xlabel(r"Total Genome-Wide MR Tests ($N_{\mathrm{tested}}$, $N_{\mathrm{sel}} = 150$)", fontsize=8.5, fontweight="bold")
    ax.set_ylabel("Wall-Clock Runtime (s)", fontsize=8.5, fontweight="bold")
    ax.set_ylim(0, ymax_f)
    ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", edgecolor="#CBD5E0")

    for ext in ("pdf", "svg", "png"):
        out_p = FIG_DIR / f"Supplementary_Figure_S6_stress_tests_and_runtime.{ext}"
        fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Fig S6] Exported Supplementary Figure S6 -> {FIG_DIR}/Supplementary_Figure_S6_stress_tests_and_runtime.{{pdf,svg,png}}")


if __name__ == "__main__":
    main()
