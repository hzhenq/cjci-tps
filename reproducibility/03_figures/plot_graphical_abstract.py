#!/usr/bin/env python3
"""Generate the 5:2 publication Graphical Abstract (PDF, 300 dpi PNG, lossless LZW 300 dpi TIF)."""
from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = REPO_ROOT / "outputs" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

COL_OURS     = "#E64B35"   # Causal / cJCI Conservative
COL_OURS_BG  = "#FFF7F6"
COL_NAVY     = "#3C5488"   # Expression / Academic Navy
COL_NAVY_DK  = "#243B6B"   # Header Navy
COL_NAVY_BG  = "#EEF2F8"
COL_CYAN     = "#4DBBD5"   # Communication / CellChat
COL_GOLD     = "#E69F00"   # Druggability (Okabe-Ito Gold)
COL_TEAL     = "#008B74"   # Benchmark positive highlight
COL_TEAL_BG  = "#EAF6F3"
COL_PLUM     = "#9E6B99"   # Naive-Indep / Shared-LD Trap
COL_PLUM_DK  = "#7B4676"
COL_PLUM_BG  = "#F7F0F6"
COL_DARK     = "#1A202C"
COL_MUTED    = "#4A5568"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "stixsans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "mathtext.default": "regular",
    "axes.edgecolor": "none",
})


def add_box(ax, x, y, w, h, facecolor, edgecolor, lw=1.6, radius=0.016, zorder=2):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.0,rounding_size={radius}",
        facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, zorder=zorder
    )
    ax.add_patch(patch)
    return patch


def add_arrow(ax, x0, y0, x1, y1, color=COL_OURS, lw=2.8, ms=16, zorder=5):
    arr = FancyArrowPatch(
        (x0, y0), (x1, y1),
        arrowstyle=f"-|>,head_length={ms*0.56},head_width={ms*0.35}",
        color=color, linewidth=lw, mutation_scale=1.0, zorder=zorder
    )
    ax.add_patch(arr)


def build_ga():
    fig = plt.figure(figsize=(12.5, 5.0), dpi=300)
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    fig.patch.set_facecolor("white")

    # PANEL 1 (Left, x = 0.016 .. 0.306): Single-Cell MR & Shared-GWAS LD Trap
    add_box(ax, 0.016, 0.042, 0.290, 0.916, COL_NAVY_BG, COL_NAVY_DK, lw=2.0, radius=0.020, zorder=1)
    add_box(ax, 0.030, 0.830, 0.262, 0.102, COL_NAVY_DK, COL_NAVY_DK, lw=0.0, radius=0.014, zorder=2)
    ax.text(0.161, 0.881, "1. Single-Cell MR LD Trap", ha="center", va="center",
            fontsize=14.6, fontweight="bold", color="white", zorder=3)

    add_box(ax, 0.030, 0.568, 0.262, 0.232, "white", COL_NAVY, lw=1.2, radius=0.014, zorder=2)
    ax.text(0.161, 0.758, "8 Brain Cell Types \u2192 Glioma", ha="center", va="center",
            fontsize=12.4, fontweight="bold", color=COL_NAVY_DK, zorder=3)
    ax.text(0.161, 0.648, "10,924 cis-MR tests  |  144 loci\n1000G EUR signed LD (71 genes)",
            ha="center", va="center", fontsize=11.2, color=COL_DARK, linespacing=1.42, zorder=3)

    # Mechanism mini-diagram card
    add_box(ax, 0.030, 0.072, 0.262, 0.468, COL_PLUM_BG, COL_PLUM_DK, lw=1.5, radius=0.014, zorder=2)
    ax.text(0.161, 0.502, "Shared-GWAS Noise Duplication", ha="center", va="center",
            fontsize=11.8, fontweight="bold", color=COL_PLUM_DK, zorder=3)

    cell_specs = [
        ("Astro", 0.422, "#4C72B0"),
        ("Oligo", 0.352, "#3C5488"),
        ("ExcN",  0.282, "#5E81AC"),
        ("InhN",  0.212, "#7C93B8"),
    ]
    snp_x, snp_y = 0.146, 0.317
    for cname, cy, ccol in cell_specs:
        add_box(ax, 0.042, cy - 0.024, 0.056, 0.048, ccol, "none", lw=0, radius=0.008, zorder=3)
        ax.text(0.070, cy, cname, ha="center", va="center",
                fontsize=9.4, fontweight="bold", color="white", zorder=4)
        add_arrow(ax, 0.099, cy, snp_x - 0.025, snp_y + (cy - snp_y) * 0.25,
                  color=COL_PLUM_DK, lw=1.35, ms=9, zorder=4)

    add_box(ax, snp_x - 0.024, snp_y - 0.072, 0.058, 0.144, "white", COL_PLUM_DK, lw=1.6, radius=0.010, zorder=4)
    ax.text(snp_x + 0.005, snp_y + 0.024, "1 LD\nBlock", ha="center", va="center",
            fontsize=9.6, fontweight="bold", color=COL_PLUM_DK, linespacing=1.08, zorder=5)
    ax.text(snp_x + 0.005, snp_y - 0.042, r"$r^2 > 0.8$", ha="center", va="center",
            fontsize=9.0, fontweight="bold", color=COL_DARK, zorder=5)

    add_arrow(ax, snp_x + 0.036, snp_y, 0.209, snp_y, color=COL_PLUM_DK, lw=2.0, ms=12, zorder=4)

    add_box(ax, 0.211, 0.222, 0.069, 0.190, COL_PLUM_DK, COL_PLUM_DK, lw=0, radius=0.011, zorder=4)
    ax.text(0.2455, 0.352, "1 GWAS", ha="center", va="center",
            fontsize=10.2, fontweight="bold", color="white", zorder=5)
    ax.text(0.2455, 0.280, "Noise\ncounted\n4\u00d7", ha="center", va="center",
            fontsize=9.5, fontweight="bold", color="#FCE7F3", linespacing=1.12, zorder=5)

    ax.text(0.161, 0.120, r"21/23 multi-cell blocks share LD" + "\n" + r"($r^2 = 0.81\mathrm{-}0.99;\ W_{\mathrm{eff}} \approx 1.03$)",
            ha="center", va="center", fontsize=10.2, fontweight="bold", color=COL_DARK, linespacing=1.28, zorder=4)

    add_arrow(ax, 0.309, 0.500, 0.340, 0.500, color=COL_OURS, lw=3.0, ms=16)

    # PANEL 2 (Center, x = 0.343 .. 0.659): cJCI Bayesian Core + Benchmark
    add_box(ax, 0.343, 0.042, 0.316, 0.916, COL_OURS_BG, COL_OURS, lw=2.2, radius=0.020, zorder=1)
    add_box(ax, 0.357, 0.830, 0.288, 0.102, COL_OURS, COL_OURS, lw=0.0, radius=0.014, zorder=2)
    ax.text(0.501, 0.881, "2. cJCI Bayesian Core", ha="center", va="center",
            fontsize=14.6, fontweight="bold", color="white", zorder=3)

    add_box(ax, 0.357, 0.516, 0.288, 0.284, "white", COL_OURS, lw=1.25, radius=0.014, zorder=2)
    ax.text(0.501, 0.736, r"$\tilde{Z}_{gp} = \mathbf{1}^{\top}\mathbf{R}_{\mathrm{err}}^{-1}\mathbf{z}_{gp}\,/\,\sqrt{W_{gp}}$",
            ha="center", va="center", fontsize=13.2, fontweight="bold", color=COL_DARK, zorder=3)
    ax.text(0.501, 0.600, "Zero-double-count $H_0$ / $H_3$ / $H_4$\nExact $\\mathcal{O}(C)$ full-genome calibration",
            ha="center", va="center", fontsize=11.6, color=COL_DARK, linespacing=1.45, zorder=3)

    add_box(ax, 0.357, 0.072, 0.288, 0.416, COL_TEAL_BG, COL_TEAL, lw=1.5, radius=0.014, zorder=2)
    ax.text(0.501, 0.442, "75,020 Real-LD Benchmark", ha="center", va="center",
            fontsize=13.0, fontweight="bold", color=COL_TEAL, zorder=3)

    ax.text(0.369, 0.360, "Naive FPR", ha="left", va="center", fontsize=11.4, fontweight="bold", color=COL_MUTED, zorder=3)
    ax.add_patch(Rectangle((0.464, 0.336), 0.120, 0.048, facecolor=COL_PLUM, edgecolor=COL_PLUM_DK, linewidth=0.6, zorder=3))
    ax.text(0.590, 0.360, "88.2%", ha="left", va="center", fontsize=11.6, fontweight="bold", color=COL_PLUM_DK, zorder=3)

    ax.text(0.369, 0.280, "cJCI FPR", ha="left", va="center", fontsize=11.4, fontweight="bold", color=COL_OURS, zorder=3)
    ax.add_patch(Rectangle((0.464, 0.256), 0.007, 0.048, facecolor=COL_OURS, edgecolor="#A82E1E", linewidth=0.6, zorder=3))
    ax.text(0.478, 0.280, r"1.3%  (68$\times$ $\downarrow$)", ha="left", va="center", fontsize=11.8, fontweight="bold", color=COL_OURS, zorder=3)

    ax.plot([0.375, 0.627], [0.226, 0.226], color="#B2DFDB", linewidth=1.0, zorder=3)
    ax.text(0.501, 0.184, "AUROC 0.924  |  AUPRC 0.943", ha="center", va="center",
            fontsize=11.6, fontweight="bold", color=COL_DARK, zorder=3)
    ax.text(0.501, 0.116, "+22.1% independent multi-cell power", ha="center", va="center",
            fontsize=11.4, fontweight="bold", color=COL_TEAL, zorder=3)

    add_arrow(ax, 0.662, 0.500, 0.693, 0.500, color=COL_OURS, lw=3.0, ms=16)

    # PANEL 3 (Right, x = 0.696 .. 0.984): Glioma TPS Top 5 (4D Stacked Mini-Bars!)
    add_box(ax, 0.696, 0.042, 0.288, 0.916, COL_NAVY_BG, COL_NAVY_DK, lw=2.0, radius=0.020, zorder=1)
    add_box(ax, 0.710, 0.830, 0.260, 0.102, COL_NAVY_DK, COL_NAVY_DK, lw=0.0, radius=0.014, zorder=2)
    ax.text(0.840, 0.881, "3. Glioma TPS Top 5", ha="center", va="center",
            fontsize=14.6, fontweight="bold", color="white", zorder=3)

    add_box(ax, 0.710, 0.652, 0.260, 0.148, "white", COL_NAVY, lw=1.2, radius=0.014, zorder=2)
    ax.text(0.840, 0.752, "13 Dual-Confirmed Genes", ha="center", va="center",
            fontsize=12.6, fontweight="bold", color=COL_NAVY_DK, zorder=3)
    ax.text(0.840, 0.688, "coloc.susie r = 0.995  |  2.1 min", ha="center", va="center",
            fontsize=11.2, fontweight="bold", color=COL_TEAL, zorder=3)

    add_box(ax, 0.710, 0.072, 0.260, 0.552, "white", COL_OURS, lw=1.5, radius=0.014, zorder=2)

    top5 = [
        ("EGFR",    "Astro", 0.400, 0.033, 0.150, 0.200, 0.783),
        ("GALNT6",  "Oligo", 0.399, 0.250, 0.000, 0.060, 0.710),
        ("SLC16A8", "Oligo", 0.396, 0.235, 0.000, 0.060, 0.691),
        ("JAK1",    "ExcN",  0.395, 0.013, 0.000, 0.200, 0.609),
        ("PICK1",   "Oligo", 0.386, 0.103, 0.000, 0.090, 0.579),
    ]
    dim_colors = [COL_OURS, COL_NAVY, COL_CYAN, COL_GOLD]
    y_positions = [0.562, 0.482, 0.402, 0.322, 0.242]
    bar_x0 = 0.822
    bar_scale = 0.104 / 0.80

    for (gene, cell, c_v, e_v, m_v, d_v, tot), yp in zip(top5, y_positions):
        ax.text(0.815, yp + 0.010, gene, ha="right", va="center",
                fontsize=11.4, fontweight="bold", fontstyle="italic", color=COL_DARK, zorder=3)
        ax.text(0.815, yp - 0.019, f"({cell})", ha="right", va="center",
                fontsize=8.6, color=COL_MUTED, zorder=3)

        cur_x = bar_x0
        for seg_v, scol in zip((c_v, e_v, m_v, d_v), dim_colors):
            if seg_v > 0:
                sw = seg_v * bar_scale
                ax.add_patch(Rectangle((cur_x, yp - 0.022), sw, 0.044,
                                       facecolor=scol, edgecolor="white", linewidth=0.45, zorder=3))
                cur_x += sw
        ax.add_patch(Rectangle((bar_x0, yp - 0.022), cur_x - bar_x0, 0.044,
                               facecolor="none", edgecolor="#2D3748", linewidth=0.55, zorder=4))
        ax.text(cur_x + 0.005, yp, f"{tot:.2f}", ha="left", va="center",
                fontsize=10.8, fontweight="bold", color=COL_DARK, zorder=4)

    leg_items = [
        ("Causal", COL_OURS, 0.720),
        ("Expr",   COL_NAVY, 0.786),
        ("Comm",   COL_CYAN, 0.842),
        ("Drugg",  COL_GOLD, 0.904),
    ]
    for lname, lcol, lx in leg_items:
        ax.add_patch(Rectangle((lx, 0.156), 0.011, 0.026, facecolor=lcol, edgecolor="#2D3748", linewidth=0.4, zorder=3))
        ax.text(lx + 0.015, 0.169, lname, ha="left", va="center",
                fontsize=9.3, fontweight="bold", color=COL_DARK, zorder=3)

    ax.text(0.840, 0.104, "cjci-tps v1.0.0  |  96.7% Top-5 stability", ha="center", va="center",
            fontsize=10.4, fontweight="bold", color=COL_MUTED, zorder=3)

    out_pdf = FIG_DIR / "graphical_abstract.pdf"
    out_png = FIG_DIR / "graphical_abstract.png"
    out_tif = FIG_DIR / "graphical_abstract.tif"

    fig.savefig(out_pdf, dpi=300, facecolor="white")
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)

    img = Image.open(out_png).convert("RGB")
    img.save(out_tif, format="TIFF", compression="tiff_lzw", dpi=(300, 300))

    w, h = img.size
    print(f"[GA] Exported Graphical Abstract -> {w}x{h} px (ratio {w/h:.4f}:1, 300 dpi)")


if __name__ == "__main__":
    build_ga()
