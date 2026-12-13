#!/usr/bin/env python3
"""Compute exact Table 1 mean (SD) and 11 paired two-sided t-tests (df = 9)
across the 10 matched 1000G EUR SNP-level simulation benchmark replicates.
Uses Python standard library only.
"""
import csv
import math
from collections import defaultdict
from pathlib import Path

import argparse
REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_IN = REPO_ROOT / "data" / "precomputed" / "benchmark_snp_level_by_rep.csv"
DEFAULT_OUT = REPO_ROOT / "outputs" / "benchmarks"

METHOD_ORDER = [
    ("cJCI_Conservative", "cJCI (Conservative)"),
    ("cJCI_Extended", "cJCI (Extended)"),
    ("INTACT", "INTACT"),
    ("coloc_PPH4_075", "coloc.abf (PP.H4 > 0.75)"),
    ("Sequential_MR_coloc", "Sequential MR+coloc"),
    ("Naive_Indep_cJCI", "Naive-Indep-cJCI (Ablation)"),
]

METRICS = [
    ("AUROC", False, 3),
    ("AUPRC", False, 3),
    ("F1", False, 3),
    ("Precision", False, 3),
    ("Recall", False, 3),
    ("Overall_FPR", False, 3),
    ("Brier", False, 3),
    ("ECE", False, 3),
    ("rate_null_single", True, 1),
    ("rate_null_shared_snp", True, 1),
    ("rate_H3_confounded", True, 1),
    ("rate_causal_single_strong", True, 1),
    ("rate_causal_shared_snp", True, 1),
    ("rate_causal_indep_weak", True, 1),
]


def mean_sd(vals):
    n = len(vals)
    mu = sum(vals) / n
    var = sum((x - mu) ** 2 for x in vals) / (n - 1) if n > 1 else 0.0
    sd = math.sqrt(var)
    se = sd / math.sqrt(n)
    return mu, sd, se


def paired_t_two_sided_p(x, y):
    """Exact paired t-statistic and two-sided p-value for df = n - 1 = 9 via numerical integration of Student-t PDF."""
    diffs = [a - b for a, b in zip(x, y)]
    n = len(diffs)
    mu, sd, se = mean_sd(diffs)
    if se == 0.0:
        return (0.0, 1.0) if mu == 0.0 else (math.copysign(float("inf"), mu), 0.0)
    t_stat = mu / se
    df = n - 1
    # Exact two-sided Student-t survival via Simpson integration of t PDF from 0 to |t|
    at = abs(t_stat)
    c = math.gamma((df + 1) / 2.0) / (math.sqrt(df * math.pi) * math.gamma(df / 2.0))

    def pdf(u):
        return c * (1.0 + (u * u) / df) ** (-(df + 1) / 2.0)

    steps = 4000
    h = at / steps
    acc = pdf(0.0) + pdf(at)
    for k in range(1, steps):
        acc += (4.0 if k % 2 == 1 else 2.0) * pdf(k * h)
    cdf_half = acc * h / 3.0
    pval = max(0.0, min(1.0, 1.0 - 2.0 * cdf_half))
    return t_stat, pval


def main():
    parser = argparse.ArgumentParser(description="Compute Table 1 mean (SD) and paired t-tests.")
    parser.add_argument("--input", type=Path, default=DEFAULT_IN)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    by_method = defaultdict(lambda: defaultdict(list))
    with args.input.open() as f:
        rows = list(csv.DictReader(f))
    rows.sort(key=lambda r: int(r["rep"]))
    for r in rows:
        m = r["method"]
        for col, _, _ in METRICS:
            by_method[m][col].append(float(r[col]))

    # Write detailed CSV
    out_csv = out_dir / "table1_mean_sd.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.writer(f)
        header = ["Method"]
        for col, _, _ in METRICS:
            header += [f"{col}_mean", f"{col}_sd", f"{col}_fmt"]
        w.writerow(header)

        md_rows = []
        for raw_m, disp_m in METHOD_ORDER:
            row_csv = [disp_m]
            row_md = [disp_m]
            for col, is_pct, dec in METRICS:
                mu, sd, _ = mean_sd(by_method[raw_m][col])
                if is_pct:
                    fmt = f"{mu*100:.{dec}f}% ({sd*100:.{dec}f}%)"
                else:
                    fmt = f"{mu:.{dec}f} ({sd:.{dec}f})"
                row_csv += [f"{mu:.6f}", f"{sd:.6f}", fmt]
                row_md.append(fmt)
            w.writerow(row_csv)
            md_rows.append(row_md)

    # Write clean Markdown Table 1 with mean (SD)
    md_cols = [
        "Method", "AUROC", "AUPRC", "F1", "Precision", "Recall",
        "Overall FPR", "Brier", "ECE", "FPR 1-Cell Null",
        "FPR Shared-SNP Dup", "FPR H3 Conf", "Power 1-Cell Strong",
        "Power Shared-SNP Mod", "Power Indep-eQTL Weak"
    ]
    md_lines = [
        "# Table 1: Mean (SD) Across 10 Matched 1000G EUR Replicates",
        "",
        "| " + " | ".join(md_cols) + " |",
        "| :--- | " + " | ".join(["---:"] * (len(md_cols) - 1)) + " |",
    ]
    for r in md_rows:
        md_lines.append("| " + " | ".join(r) + " |")

    # Paired comparisons: Conservative cJCI & Extended cJCI vs key comparators
    md_lines += ["", "## Paired Two-Sided t-Tests Across 10 Matched Replicates (df = 9)", ""]
    md_lines += ["| Comparison | Metric | Mean Diff | t-stat | Two-Sided P |", "| :--- | :--- | ---: | ---: | ---: |"]
    key_pairs = [
        ("cJCI_Conservative", "INTACT", "AUROC"),
        ("cJCI_Conservative", "INTACT", "AUPRC"),
        ("cJCI_Conservative", "INTACT", "Overall_FPR"),
        ("cJCI_Conservative", "INTACT", "rate_H3_confounded"),
        ("cJCI_Conservative", "Naive_Indep_cJCI", "rate_null_shared_snp"),
        ("cJCI_Conservative", "Naive_Indep_cJCI", "Overall_FPR"),
        ("cJCI_Conservative", "Sequential_MR_coloc", "AUROC"),
        ("cJCI_Conservative", "Sequential_MR_coloc", "rate_causal_indep_weak"),
        ("cJCI_Extended", "Sequential_MR_coloc", "rate_causal_indep_weak"),
        ("cJCI_Extended", "INTACT", "Brier"),
        ("cJCI_Extended", "coloc_PPH4_075", "Brier"),
    ]
    out_p = out_dir / "table1_paired_tests.csv"
    with out_p.open("w", newline="") as f:
        pw = csv.writer(f)
        pw.writerow(["method_a", "method_b", "metric", "mean_a", "mean_b", "mean_diff", "t_stat", "p_two_sided"])
        for ma, mb, met in key_pairs:
            xa, xb = by_method[ma][met], by_method[mb][met]
            t_st, pv = paired_t_two_sided_p(xa, xb)
            mu_a, _, _ = mean_sd(xa)
            mu_b, _, _ = mean_sd(xb)
            diff = mu_a - mu_b
            pw.writerow([ma, mb, met, f"{mu_a:.6f}", f"{mu_b:.6f}", f"{diff:.6f}", f"{t_st:.4f}", f"{pv:.6e}"])
            md_lines.append(f"| {ma} vs {mb} | {met} | {diff:+.4f} | {t_st:+.2f} | {pv:.2e} |")

    out_md = out_dir / "table1_mean_sd.md"
    out_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print(f"[Table 1] Saved Table 1 mean (SD) + paired tests -> {out_md}")
    print("\n".join(md_lines))


if __name__ == "__main__":
    main()
