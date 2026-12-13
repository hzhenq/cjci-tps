#!/usr/bin/env python3
"""Isolated-process wall-clock runtime, peak RSS memory, and O(C) scaling benchmarks for cJCI-TPS."""
import argparse
import importlib.util
import json
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

REPO_ROOT = Path(__file__).resolve().parents[2]
GLIOMA_DATA = REPO_ROOT / "data" / "glioma"
PRE_DIR = REPO_ROOT / "data" / "precomputed"
OUT_DIR = REPO_ROOT / "outputs" / "benchmarks"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_modules():
    import cjci as cjci_mod
    spec_b = importlib.util.spec_from_file_location("bench_mod", Path(__file__).resolve().parent / "run_snp_level_benchmark.py")
    bench_mod = importlib.util.module_from_spec(spec_b)
    spec_b.loader.exec_module(bench_mod)
    return cjci_mod, bench_mod


def get_hardware_and_versions():
    import pymc as pm
    import arviz as az
    import pytensor

    cpu_brand = platform.processor()
    try:
        out = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
        if out:
            cpu_brand = out
    except Exception:
        pass
    mem_gb = None
    try:
        mem_bytes = int(subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip())
        mem_gb = round(mem_bytes / (1024 ** 3), 1)
    except Exception:
        pass
    r_ver = "unknown"
    rscript_bin = "/usr/local/bin/Rscript" if Path("/usr/local/bin/Rscript").exists() else "Rscript"
    try:
        r_out = subprocess.check_output(
            [rscript_bin, "-e", "cat(R.version.string, '| coloc:', as.character(packageVersion('coloc')), '| susieR:', as.character(packageVersion('susieR')))"],
            text=True, stderr=subprocess.DEVNULL
        ).strip()
        if r_out:
            r_ver = r_out
    except Exception:
        pass
    return {
        "os": platform.platform(),
        "machine": platform.machine(),
        "cpu_brand": cpu_brand,
        "cpu_logical_cores": os.cpu_count(),
        "total_ram_gb": mem_gb,
        "python": platform.python_version(),
        "pymc": pm.__version__,
        "pytensor": pytensor.__version__,
        "arviz": az.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "r_and_packages": r_ver,
        "cjci_tps_release": "1.0.0",
    }


def make_synthetic_scaling_df(n_sel: int, n_tested: int, seed: int = 123):
    rng = np.random.default_rng(seed)
    cells = [f"Cell_{c}" for c in range(8)]
    n_genes = max(1, int(n_sel * 0.72))
    rows = []
    ld_lookup = {}
    idx = 0
    for g in range(n_genes):
        k = 1 if idx + 3 > n_sel else (int(rng.choice([1, 1, 1, 2, 3])) if idx < n_sel - 2 else 1)
        k = min(k, n_sel - idx)
        if k <= 0:
            break
        chosen_cells = list(rng.choice(cells, size=k, replace=False))
        is_sig = (rng.random() < 0.15)
        snps = []
        for ci, ct in enumerate(chosen_cells):
            z = float(rng.normal(5.2 if is_sig else 3.1, 0.7)) * (1.0 if rng.random() < 0.5 else -1.0)
            se = float(rng.uniform(0.04, 0.12))
            b = z * se
            lbf = float(rng.normal(5.0 if is_sig else -2.0, 2.0))
            sn = f"S_{g}_{ci}"
            snps.append(sn)
            rows.append({
                "gene": f"G_{g}",
                "cell_type": ct,
                "phenotype": "GBM",
                "lead_snp": sn,
                "beta_exposure": float(rng.uniform(0.25, 0.65)),
                "F": float(rng.uniform(25.0, 90.0)),
                "mr_b": b,
                "mr_se": se,
                "mr_p": float(2.0 * scipy.stats.norm.sf(abs(z))),
                "PP.H4": float(scipy.special.expit(lbf)),
                "log_BF_43": lbf,
            })
            idx += 1
        for a in range(len(snps)):
            for b_i in range(a + 1, len(snps)):
                r_val = float(rng.choice([0.05, 0.96]))
                ld_lookup[(snps[a], snps[b_i])] = r_val
                ld_lookup[(snps[b_i], snps[a])] = r_val
    df = pd.DataFrame(rows)
    sel_cnt = df.groupby("cell_type").size().to_dict()
    bg_rows = []
    per_cell = n_tested // len(cells)
    for c in cells:
        ns = int(sel_cnt.get(c, 0))
        bg_rows.append({
            "cell_type": c,
            "n_tested": max(per_cell, ns + 10),
            "n_selected": ns,
            "n_unselected": max(per_cell - ns, 10),
            "median_se": 0.08,
        })
    return df, pd.DataFrame(bg_rows), ld_lookup


def run_worker_task(task: str, rep: int, n_sel: int, n_tested: int):
    cjci_mod, bench_mod = load_modules()

    real_df = pd.read_csv(PRE_DIR / "glioma_cjci_all144_results.csv")
    mr_all_csv = GLIOMA_DATA / "mr_all_10924.csv"
    bg_real = cjci_mod.load_cell_background_stats(mr_all_csv, real_df)
    ld_real = cjci_mod.load_ld_lookup(GLIOMA_DATA / "multicell_lead_snp_ld.csv")
    tps_71 = pd.read_csv(PRE_DIR / "glioma_tps_all71_genes.csv")

    t0 = time.perf_counter()
    extra = {}
    if task == "LD_sufficient_stats":
        cjci_mod.build_block_sufficient_stats(real_df, ld_real)
    elif task == "INTACT_EM":
        bench_mod.fit_intact_exact(real_df, 10924)
    elif task == "cJCI_Conservative":
        _, _, meta = cjci_mod.fit_cjci_conservative(
            real_df, bg_df=bg_real, ld_lookup=ld_real, slab_sd=0.45,
            draws=2000, tune=1500, chains=4, seed=42 + rep
        )
        extra["divergences"] = int(meta["divergences"])
        extra["mcmc_only_sec"] = float(meta["elapsed_s"])
    elif task == "cJCI_Extended":
        _, meta = cjci_mod.fit_cjci_extended(
            real_df, bg_df=bg_real, ld_lookup=ld_real,
            draws=2000, tune=1500, chains=4, seed=42 + rep
        )
        extra["divergences"] = int(meta["divergences"])
        extra["mcmc_only_sec"] = float(meta["elapsed_s"])
    elif task == "TPS_Dirichlet_MC":
        rng_mc = np.random.default_rng(42 + rep)
        conf = tps_71[tps_71["cons_confirmed"] == 1].copy()
        mat = conf[["causal_norm", "expr_norm", "comm_norm", "drugg_norm"]].values
        w_draws = rng_mc.dirichlet(20.0 * np.array([0.40, 0.25, 0.15, 0.20]), size=1000)
        _ = (mat @ w_draws.T).argsort(axis=0)
    elif task == "scale_cons":
        sdf, sbg, sld = make_synthetic_scaling_df(n_sel, n_tested, seed=700 + n_sel + n_tested % 97)
        t0 = time.perf_counter()
        _, _, meta = cjci_mod.fit_cjci_conservative(
            sdf, bg_df=sbg, ld_lookup=sld, slab_sd=0.45,
            draws=1000, tune=1000, chains=4, seed=200 + rep
        )
        extra["n_sel_actual"] = len(sdf)
        extra["divergences"] = int(meta["divergences"])
    elif task == "scale_ext":
        sdf, sbg, sld = make_synthetic_scaling_df(n_sel, n_tested, seed=700 + n_sel + n_tested % 97)
        t0 = time.perf_counter()
        _, meta = cjci_mod.fit_cjci_extended(
            sdf, bg_df=sbg, ld_lookup=sld,
            draws=1000, tune=1000, chains=4, seed=200 + rep
        )
        extra["n_sel_actual"] = len(sdf)
        extra["divergences"] = int(meta["divergences"])
    else:
        raise ValueError(f"Unknown task: {task}")

    wall_sec = time.perf_counter() - t0
    self_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2)
    child_rss_mb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / (1024.0 ** 2)
    peak_rss_mb = max(self_rss_mb, child_rss_mb)
    out = {
        "wall_sec": round(wall_sec, 4),
        "self_rss_mb": round(self_rss_mb, 2),
        "child_rss_mb": round(child_rss_mb, 2),
        "peak_rss_mb": round(peak_rss_mb, 2),
        **extra,
    }
    print("BENCH_RESULT:" + json.dumps(out), flush=True)


def invoke_worker(task: str, rep: int, n_sel: int = 144, n_tested: int = 10924) -> dict:
    cmd = [
        sys.executable, str(Path(__file__).resolve()),
        "--worker", task, "--rep", str(rep), "--n-sel", str(n_sel), "--n-tested", str(n_tested)
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines()[::-1]:
        if line.startswith("BENCH_RESULT:"):
            return json.loads(line.split("BENCH_RESULT:", 1)[1])
    raise RuntimeError(f"Missing BENCH_RESULT for {task}: stdout={proc.stdout[-500:]}, stderr={proc.stderr[-500:]}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker", type=str, default=None)
    ap.add_argument("--rep", type=int, default=0)
    ap.add_argument("--n-sel", type=int, default=144)
    ap.add_argument("--n-tested", type=int, default=10924)
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    if args.worker is not None:
        run_worker_task(args.worker, args.rep, args.n_sel, args.n_tested)
        return

    meta = get_hardware_and_versions()
    print("[Runtime] Hardware & Software Manifest:", flush=True)
    print(json.dumps(meta, indent=2), flush=True)
    (OUT_DIR / "software_versions_manifest.json").write_text(json.dumps(meta, indent=2))

    # 1. Real Glioma Discovery Runtime & Peak Memory (3 clean isolated replicates each)
    rt_tasks = [
        ("LD_sufficient_stats", "LD sufficient statistics (144 loci)", 144, 10924),
        ("INTACT_EM", "INTACT exact EM (10,924 tests)", 144, 10924),
        ("cJCI_Conservative", "cJCI Conservative (4x2,000 NUTS)", 144, 10924),
        ("cJCI_Extended", "cJCI Extended 61-pt + LKJ (4x2,000 NUTS)", 144, 10924),
        ("TPS_Dirichlet_MC", "TPS + 1,000 Dirichlet MC (71 genes)", 71, 10924),
    ]
    rt_csv = OUT_DIR / "runtime_memory_benchmark.csv"
    rt_rows = pd.read_csv(rt_csv).to_dict("records") if (args.resume and rt_csv.exists()) else []
    done_rt = {(r["task_key"], int(r["rep"])) for r in rt_rows}

    for key, label, ns, nt in rt_tasks:
        for rep in range(3):
            if (key, rep) in done_rt:
                continue
            res = invoke_worker(key, rep, ns, nt)
            rt_rows.append({
                "task_key": key,
                "task": label,
                "n_sel": ns,
                "n_tested": nt,
                "rep": rep,
                "wall_sec": res["wall_sec"],
                "mcmc_only_sec": res.get("mcmc_only_sec", np.nan),
                "self_rss_mb": res["self_rss_mb"],
                "child_rss_mb": res["child_rss_mb"],
                "peak_rss_mb": res["peak_rss_mb"],
                "divergences": res.get("divergences", 0),
            })
            print(f"  [Real {label}] rep {rep+1}/3: wall={res['wall_sec']:.3f}s | peak_rss={res['peak_rss_mb']:.1f} MB | div={res.get('divergences', 0)}", flush=True)
            pd.DataFrame(rt_rows).to_csv(rt_csv, index=False)

    rt_df = pd.DataFrame(rt_rows)
    rt_df.to_csv(rt_csv, index=False)

    # 2. Scaling & Exact O(C) Background Invariance Benchmark (2 isolated replicates each)
    sc_configs = [
        ("Vary_N_sel", 50, 10000),
        ("Vary_N_sel", 150, 10000),
        ("Vary_N_sel", 300, 10000),
        ("Vary_N_sel", 600, 10000),
        ("Vary_N_tested_O_C", 150, 10000),
        ("Vary_N_tested_O_C", 150, 50000),
        ("Vary_N_tested_O_C", 150, 200000),
    ]
    sc_csv = OUT_DIR / "scaling_benchmark.csv"
    sc_rows = pd.read_csv(sc_csv).to_dict("records") if (args.resume and sc_csv.exists()) else []
    done_sc = {(r["mode"], int(r["n_sel_target"]), int(r["n_tested"]), r["model"], int(r["rep"])) for r in sc_rows}

    for mode, n_sel, n_tst in sc_configs:
        for model_key, model_label in [("scale_cons", "cJCI_Conservative"), ("scale_ext", "cJCI_Extended")]:
            for rep in range(2):
                if (mode, n_sel, n_tst, model_label, rep) in done_sc:
                    continue
                res = invoke_worker(model_key, rep, n_sel, n_tst)
                sc_rows.append({
                    "mode": mode,
                    "n_sel_target": n_sel,
                    "n_sel": res.get("n_sel_actual", n_sel),
                    "n_tested": n_tst,
                    "model": model_label,
                    "rep": rep,
                    "wall_sec": res["wall_sec"],
                    "peak_rss_mb": res["peak_rss_mb"],
                    "divergences": res.get("divergences", 0),
                })
                pd.DataFrame(sc_rows).to_csv(sc_csv, index=False)
                print(f"    -> [{mode}] N_sel={n_sel}, N_tested={n_tst}, {model_label} rep {rep+1}/2: wall={res['wall_sec']:.2f}s | peak_rss={res['peak_rss_mb']:.1f} MB | div={res.get('divergences', 0)}", flush=True)
        c_mean = np.mean([r["wall_sec"] for r in sc_rows if r["mode"] == mode and r["n_sel_target"] == n_sel and r["n_tested"] == n_tst and r["model"] == "cJCI_Conservative"])
        e_mean = np.mean([r["wall_sec"] for r in sc_rows if r["mode"] == mode and r["n_sel_target"] == n_sel and r["n_tested"] == n_tst and r["model"] == "cJCI_Extended"])
        print(f"  [Scaling {mode}] N_sel={n_sel}, N_tested={n_tst}: Cons={c_mean:.2f}s | Ext={e_mean:.2f}s", flush=True)

    sc_df = pd.DataFrame(sc_rows)
    sc_df.to_csv(sc_csv, index=False)

    print("\n=== SUMMARY: REAL GLIOMA RUNTIME & PEAK RSS (Mean +- SD across 3 reps) ===", flush=True)
    print(rt_df.groupby("task")[["wall_sec", "peak_rss_mb"]].agg(["mean", "std"]).to_string(), flush=True)
    print("\n=== SUMMARY: SCALING & O(C) INVARIANCE ===", flush=True)
    print(sc_df.groupby(["mode", "n_sel_target", "n_tested", "model"])[["wall_sec", "peak_rss_mb"]].agg(["mean", "std"]).to_string(), flush=True)


if __name__ == "__main__":
    main()
