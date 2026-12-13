#!/usr/bin/env python3
"""Extract 20 real 200-SNP European cis-LD correlation blocks from 1000 Genomes Phase 3 EUR
PLINK .bed/.bim/.fam files into data/benchmark/real_1kg_ld_blocks.npz.
Set CJCI_EXTERNAL_DATA_DIR to the directory containing data/1kg_eur_rsid/.
"""
from pathlib import Path
import numpy as np

import os
REPO_ROOT = Path(__file__).resolve().parents[2]
EXT_ROOT = Path(os.environ.get("CJCI_EXTERNAL_DATA_DIR", str(REPO_ROOT)))
BED_DIR = EXT_ROOT / "data" / "1kg_eur_rsid"
OUT_DIR = REPO_ROOT / "outputs" / "benchmarks"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# 8 intact chromosomes verified 100% consistent (.bed bytes == 3 + n_snp * ceil(503/4))
CHROMS = [1, 4, 7, 8, 11, 12, 15, 22]
# Target 20 real LD blocks (M=200 SNPs each) spanning diverse recombination landscapes
BLOCKS_PER_CHR = {1: 3, 4: 3, 7: 3, 8: 2, 11: 3, 12: 2, 15: 2, 22: 2}
M_SNPS = 200
WINDOW_RAW = 25000  # ~500-700 kb cis-eQTL window in full 1000G WGS (~90% rare -> >1500 common SNPs)


def decode_bed_slice(bed_path: Path, start_idx: int, count: int, n_ind: int) -> np.ndarray:
    """Decode `count` consecutive SNPs from PLINK SNP-major .bed into (count, n_ind) float array."""
    bps = (n_ind + 3) // 4
    with open(bed_path, "rb") as f:
        magic = f.read(3)
        assert magic == b"\x6c\x1b\x01", f"Invalid PLINK bed magic in {bed_path}"
        f.seek(3 + start_idx * bps)
        raw = np.frombuffer(f.read(count * bps), dtype=np.uint8).reshape(count, bps)

    # Unpack 4 genotypes per byte (LSB first)
    codes = np.empty((count, bps * 4), dtype=np.uint8)
    codes[:, 0::4] = raw & 3
    codes[:, 1::4] = (raw >> 2) & 3
    codes[:, 2::4] = (raw >> 4) & 3
    codes[:, 3::4] = (raw >> 6) & 3
    codes = codes[:, :n_ind]

    # PLINK map: 0 -> 2.0, 1 -> NaN (missing), 2 -> 1.0, 3 -> 0.0
    lut = np.array([2.0, np.nan, 1.0, 0.0], dtype=np.float64)
    return lut[codes]


def main():
    rng = np.random.default_rng(2026)
    R_list = []
    maf_list = []
    meta_list = []

    for ch in CHROMS:
        prefix = BED_DIR / f"1kg_eur_chr{ch}"
        with open(f"{prefix}.fam") as f:
            n_ind = sum(1 for _ in f)
        bim_lines = open(f"{prefix}.bim").read().splitlines()
        n_snp = len(bim_lines)

        n_blocks = BLOCKS_PER_CHR[ch]
        # Pick well-separated regions in the middle 70% of chromosome (avoid telomeres/centromeres)
        anchors = np.linspace(int(0.15 * n_snp), int(0.85 * n_snp), n_blocks + 2, dtype=int)[1:-1]

        for bi, start in enumerate(anchors):
            G = decode_bed_slice(Path(f"{prefix}.bed"), int(start), min(WINDOW_RAW, n_snp - int(start)), n_ind)
            # Impute rare missing genotypes by SNP mean
            means = np.nanmean(G, axis=1, keepdims=True)
            mafs = np.minimum(means[:, 0] / 2.0, 1.0 - means[:, 0] / 2.0)
            nan_mask = np.isnan(G)
            if nan_mask.any():
                G = np.where(nan_mask, means, G)
            stds = G.std(axis=1)

            keep = np.where((mafs >= 0.05) & (stds > 1e-6))[0]
            G_k = (G[keep] - means[keep]) / stds[keep, None]
            maf_k = mafs[keep]

            # Greedy light pruning r^2 < 0.995 to avoid exact collinear duplicates while keeping realistic LD blocks
            R_all = (G_k @ G_k.T) / n_ind
            chosen = []
            for idx in range(len(keep)):
                if not chosen:
                    chosen.append(idx)
                else:
                    if np.max(np.abs(R_all[idx, chosen])) < 0.995:
                        chosen.append(idx)
                if len(chosen) == M_SNPS:
                    break
            assert len(chosen) == M_SNPS, f"chr{ch} block {bi} had only {len(chosen)} SNPs!"

            R_b = R_all[np.ix_(chosen, chosen)]
            # Ensure exact symmetry & strict PSD with 1% shrinkage (standard RSS LD regularization)
            R_b = 0.5 * (R_b + R_b.T)
            R_b = 0.99 * R_b + 0.01 * np.eye(M_SNPS)
            d_inv = 1.0 / np.sqrt(np.diag(R_b))
            R_b = R_b * np.outer(d_inv, d_inv)
            R_b = 0.5 * (R_b + R_b.T)

            maf_b = maf_k[chosen]
            pos0 = int(bim_lines[start + keep[chosen[0]]].split()[3])
            pos1 = int(bim_lines[start + keep[chosen[-1]]].split()[3])

            # Check realistic LD properties: count high-LD pairs (r^2>0.8) & independent pairs (r^2<0.1)
            tri = np.triu_indices(M_SNPS, k=1)
            r2_off = R_b[tri] ** 2
            R_list.append(R_b)
            maf_list.append(maf_b)
            meta_list.append(f"chr{ch}:{pos0}-{pos1}")
            print(
                f"  Block {len(R_list):2d}: chr{ch:2d}:{pos0:>9d}-{pos1:>9d} ({(pos1-pos0)/1e3:5.1f} kb) | "
                f"mean_r2={r2_off.mean():.3f} | frac(r2>0.8)={(r2_off>0.8).mean()*100:4.1f}% | "
                f"frac(r2<0.1)={(r2_off<0.1).mean()*100:4.1f}% | min_eig={np.linalg.eigvalsh(R_b).min():.4f}"
            )

    R_stack = np.stack(R_list, axis=0)      # (20, 200, 200)
    maf_stack = np.stack(maf_list, axis=0)  # (20, 200)
    out_f = OUT_DIR / "real_1kg_ld_blocks.npz"
    np.savez_compressed(out_f, R=R_stack, maf=maf_stack, meta=np.array(meta_list))
    print(f"\n[1KG-LD] Saved {len(R_list)} real 1000G EUR LD blocks ({M_SNPS} SNPs each) -> {out_f}")


if __name__ == "__main__":
    main()
