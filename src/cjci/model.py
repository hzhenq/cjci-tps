"""Core cJCI hierarchical Bayesian models (Conservative & Extended)."""
from __future__ import annotations

import time
import numpy as np
import pandas as pd
import pymc as pm
import pytensor.tensor as pt
import arviz as az
from scipy import stats, special

from .ld_covariance import build_block_sufficient_stats

P_THRESH_DEFAULT = 0.005
Z_THRESH_DEFAULT = float(stats.norm.isf(P_THRESH_DEFAULT / 2.0))


def fit_cjci_conservative(
    df: pd.DataFrame,
    bg_df: pd.DataFrame | None = None,
    ld_lookup: dict[tuple[str, str], float] | None = None,
    p_thresh: float = P_THRESH_DEFAULT,
    slab_sd: float = 0.45,
    spike_sd: float = 0.005,
    draws: int = 2000,
    tune: int = 1500,
    chains: int = 4,
    target_accept: float = 0.98,
    seed: int = 42,
):
    """Fit the Conservative cJCI hierarchical Bayesian model.

    Combines Z-scale LD-aware shared-GWAS sufficient statistics, a calibrated
    three-state model (H0 null, H3 LD-confounded, H4 causal), O(C) full-genome
    ascertainment calibration, and weakly regularized cell-type random effects u_c.
    """
    d = df.copy().reset_index(drop=True)
    ld_lookup = ld_lookup or {}
    z_thresh = float(stats.norm.isf(p_thresh / 2.0)) if p_thresh is not None else None

    if bg_df is not None:
        all_cells = list(bg_df["cell_type"].values)
        n_unsel = bg_df["n_unselected"].values.astype(float)
        med_se = bg_df["median_se"].values.astype(float)
    else:
        all_cells = sorted(d["cell_type"].unique())
        n_unsel = None
        med_se = None

    cell_to_idx = {c: i for i, c in enumerate(all_cells)}
    cell_idx = d["cell_type"].map(cell_to_idx).values.astype(int)
    n_cells = len(all_cells)

    lbf43 = np.clip(d["log_BF_43"].values.astype(float), -30.0, 30.0)
    log_2a4 = np.log(2.0) - np.logaddexp(0.0, -lbf43)
    log_2a3 = np.log(2.0) - np.logaddexp(0.0, lbf43)

    blk = build_block_sufficient_stats(d, ld_lookup)
    gp_idx = blk["gp_idx"]
    M_gp = blk["M_gp"]
    W_gp = blk["W_gp"]
    z_tilde_gp = blk["z_tilde_gp"]
    s_bar_gp = blk["s_bar_gp"]
    k_per_gp = blk["k_per_gp"].astype(float)
    w_arch_i = blk["w_arch_i"]

    v_null_gp = 1.0 + ((spike_sd / s_bar_gp) ** 2) * W_gp
    v_act_gp = 1.0 + ((slab_sd / s_bar_gp) ** 2) * W_gp
    ll_mr_null_gp = -0.5 * (np.log(2.0 * np.pi) + np.log(v_null_gp) + (z_tilde_gp**2) / v_null_gp)
    ll_mr_act_gp = -0.5 * (np.log(2.0 * np.pi) + np.log(v_act_gp) + (z_tilde_gp**2) / v_act_gp)

    a0_prior_mu = -5.8 if bg_df is not None else -2.5
    g0_prior_mu = -5.8 if bg_df is not None else -2.5

    with pm.Model():
        alpha_0 = pm.Normal("alpha_0", mu=a0_prior_mu, sigma=1.5)
        gamma_0 = pm.Normal("gamma_0", mu=g0_prior_mu, sigma=1.5)
        q_conf = pm.Deterministic("q_conf", pm.math.sigmoid(gamma_0))

        sigma_cell = pm.HalfNormal("sigma_cell", sigma=0.50)
        u_raw = pm.Normal("u_raw", mu=0.0, sigma=1.0, shape=n_cells)
        u = pm.Deterministic("u", sigma_cell * u_raw)

        p_cell = pm.Deterministic("p_cell", pm.math.sigmoid(alpha_0 + u))
        w_caus_c = p_cell
        w_conf_c = (1.0 - p_cell) * q_conf
        w_null_c = (1.0 - p_cell) * (1.0 - q_conf)
        w_act_c = w_caus_c + w_conf_c
        r_h4_c = w_caus_c / pt.clip(w_act_c, 1e-12, 1.0)

        log_r_h4 = pt.log(pt.clip(r_h4_c[cell_idx], 1e-12, 1.0))
        log_r_h3 = pt.log(pt.clip(1.0 - r_h4_c[cell_idx], 1e-12, 1.0))
        ll_h4_arch = log_r_h4 + log_2a4
        ll_h3_arch = log_r_h3 + log_2a3
        ll_arch_i = pm.math.logaddexp(ll_h3_arch, ll_h4_arch)
        p_h4_given_act = pt.exp(ll_h4_arch - ll_arch_i)
        p_h3_given_act = pt.exp(ll_h3_arch - ll_arch_i)

        pi_blk_act = pt.clip(pt.dot(M_gp, w_act_c[cell_idx]) / k_per_gp, 1e-12, 1.0 - 1e-12)
        ll_blk_null = pt.log(1.0 - pi_blk_act) + ll_mr_null_gp
        ll_blk_act = pt.log(pi_blk_act) + ll_mr_act_gp + pt.dot(M_gp, w_arch_i * ll_arch_i)
        ll_blk_tot = pm.math.logaddexp(ll_blk_null, ll_blk_act)
        pm.Potential("selected_blocks_lik", pt.sum(ll_blk_tot))

        if bg_df is not None and z_thresh is not None:
            p_unsel_null = 1.0 - p_thresh
            sd_tot_c = np.sqrt(med_se**2 + slab_sd**2)
            p_unsel_act = pt.erf((z_thresh * med_se) / (np.sqrt(2.0) * sd_tot_c))
            p_unsel_c = pt.clip(w_null_c * p_unsel_null + w_act_c * p_unsel_act, 1e-12, 1.0)
            pm.Potential("unselected_bg_lik", pt.sum(n_unsel * pt.log(p_unsel_c)))

        w_post_act_gp = pt.exp(ll_blk_act - ll_blk_tot)
        w_post_act_i = w_post_act_gp[gp_idx]
        pm.Deterministic("post_prob_caus", w_post_act_i * p_h4_given_act)
        pm.Deterministic("post_prob_conf", w_post_act_i * p_h3_given_act)
        pm.Deterministic("post_prob_null", 1.0 - w_post_act_i)

        t0 = time.time()
        trace = pm.sample(
            draws=draws,
            tune=tune,
            chains=chains,
            cores=chains,
            target_accept=target_accept,
            progressbar=False,
            random_seed=seed,
            return_inferencedata=True,
        )
        elapsed = time.time() - t0

    post = trace.posterior
    u_vals = post["u"].values
    u_df = pd.DataFrame({
        "cell_type": all_cells,
        "u_mean": u_vals.mean(axis=(0, 1)),
        "u_sd": u_vals.std(axis=(0, 1)),
        "u_lo95": np.percentile(u_vals, 2.5, axis=(0, 1)),
        "u_hi95": np.percentile(u_vals, 97.5, axis=(0, 1)),
    })
    if bg_df is not None:
        u_df = u_df.merge(bg_df[["cell_type", "n_tested", "n_selected"]], on="cell_type", how="left")
    u_df = u_df.sort_values("u_mean", ascending=False).reset_index(drop=True)

    rhat = az.rhat(trace)
    rhat_summary = {p: float(np.nanmax(rhat[p].to_numpy())) for p in ["alpha_0", "gamma_0", "u", "sigma_cell"]}

    d["W_eff_block"] = W_gp[gp_idx]
    d["z_tilde_block"] = z_tilde_gp[gp_idx]
    d["log_BF_MR_block"] = (ll_mr_act_gp - ll_mr_null_gp)[gp_idx]
    d["CPP_cons"] = post["post_prob_caus"].mean(dim=["chain", "draw"]).values
    d["CPP_cons_lo95"] = np.percentile(post["post_prob_caus"].values, 2.5, axis=(0, 1))
    d["CPP_cons_hi95"] = np.percentile(post["post_prob_caus"].values, 97.5, axis=(0, 1))
    d["P_conf_H3"] = post["post_prob_conf"].mean(dim=["chain", "draw"]).values
    d["P_null"] = post["post_prob_null"].mean(dim=["chain", "draw"]).values

    meta = {
        "elapsed_s": elapsed,
        "divergences": int(trace.sample_stats["diverging"].values.sum()),
        "rhat_max": rhat_summary,
        "alpha_0_mean": float(post["alpha_0"].mean()),
        "gamma_0_mean": float(post["gamma_0"].mean()),
        "sigma_cell_mean": float(post["sigma_cell"].mean()),
    }
    return d, u_df, meta


def fit_cjci_extended(
    df: pd.DataFrame,
    bg_df: pd.DataFrame | None = None,
    ld_lookup: dict[tuple[str, str], float] | None = None,
    p_thresh: float = P_THRESH_DEFAULT,
    tau_0: float = 0.45,
    c_slab: float = 1.5,
    spike_sd: float = 0.005,
    n_quad: int = 61,
    draws: int = 2000,
    tune: int = 1500,
    chains: int = 4,
    target_accept: float = 0.98,
    seed: int = 42,
):
    """Fit the Extended cJCI hierarchical Bayesian model.

    Uses a 61-point quantile-quadrature-marginalized Regularized Horseshoe active
    effect prior paired with an LKJ(eta=2) Cholesky-correlated cell-type covariance
    matrix and LD-aware shared-GWAS error covariance.
    """
    d = df.copy().reset_index(drop=True)
    ld_lookup = ld_lookup or {}
    z_thresh = float(stats.norm.isf(p_thresh / 2.0)) if p_thresh is not None else None

    if bg_df is not None:
        all_cells = list(bg_df["cell_type"].values)
        n_unsel = bg_df["n_unselected"].values.astype(float)
        med_se = bg_df["median_se"].values.astype(float)
    else:
        all_cells = sorted(d["cell_type"].unique())
        n_unsel = None
        med_se = None

    cell_to_idx = {c: i for i, c in enumerate(all_cells)}
    cell_idx = d["cell_type"].map(cell_to_idx).values.astype(int)
    n_cells = len(all_cells)

    lbf43 = np.clip(d["log_BF_43"].values.astype(float), -30.0, 30.0)
    log_2a4 = np.log(2.0) - np.logaddexp(0.0, -lbf43)
    log_2a3 = np.log(2.0) - np.logaddexp(0.0, lbf43)

    blk = build_block_sufficient_stats(d, ld_lookup)
    gp_idx = blk["gp_idx"]
    M_gp = blk["M_gp"]
    W_gp = blk["W_gp"]
    sqrt_W_gp = np.sqrt(W_gp)
    z_tilde_gp = blk["z_tilde_gp"]
    s_bar_gp = blk["s_bar_gp"]
    k_per_gp = blk["k_per_gp"].astype(float)
    w_arch_i = blk["w_arch_i"]

    v_null_gp = 1.0 + ((spike_sd / s_bar_gp) ** 2) * W_gp
    ll_mr_null_gp = -0.5 * (np.log(2.0 * np.pi) + np.log(v_null_gp) + (z_tilde_gp**2) / v_null_gp)

    c_slab2 = c_slab**2
    q_grid = np.linspace(0.005, 0.995, n_quad)
    lam_grid = stats.t.ppf(0.5 + 0.5 * q_grid, df=3)
    sig_grid = tau_0 * np.sqrt((c_slab2 * lam_grid**2) / (c_slab2 + (tau_0 * lam_grid) ** 2))

    h2_W_grid = ((sig_grid[None, :] / s_bar_gp[:, None]) ** 2) * W_gp[:, None]
    v_act_grid = 1.0 + h2_W_grid
    ll_grid = -0.5 * (np.log(2.0 * np.pi) + np.log(v_act_grid) + (z_tilde_gp[:, None] ** 2) / v_act_grid)
    ll_mr_act_gp = special.logsumexp(ll_grid, axis=1) - np.log(n_quad)
    post_w_grid = np.exp(ll_grid - ll_mr_act_gp[:, None] - np.log(n_quad))
    w_hs_given_act_gp = np.sum(post_w_grid * (h2_W_grid / v_act_grid), axis=1)

    p_unsel_act_exact = None
    if bg_df is not None and z_thresh is not None:
        sd_tot_grid = np.sqrt(med_se[:, None] ** 2 + sig_grid[None, :] ** 2)
        p_unsel_act_exact = np.mean(
            stats.norm.cdf(z_thresh * med_se[:, None] / sd_tot_grid)
            - stats.norm.cdf(-z_thresh * med_se[:, None] / sd_tot_grid),
            axis=1,
        )

    a0_prior_mu = -5.8 if bg_df is not None else -2.5
    g0_prior_mu = -5.8 if bg_df is not None else -2.5

    with pm.Model():
        chol, _, _ = pm.LKJCholeskyCov(
            "chol", n=n_cells, eta=2.0, sd_dist=pm.HalfNormal.dist(sigma=0.50), compute_corr=True
        )
        u_z = pm.Normal("u_z", mu=0.0, sigma=1.0, shape=n_cells)
        u = pm.Deterministic("u", pt.dot(chol, u_z))

        alpha_0 = pm.Normal("alpha_0", mu=a0_prior_mu, sigma=1.5)
        gamma_0 = pm.Normal("gamma_0", mu=g0_prior_mu, sigma=1.5)
        q_conf = pm.Deterministic("q_conf", pm.math.sigmoid(gamma_0))

        p_cell = pm.Deterministic("p_cell", pm.math.sigmoid(alpha_0 + u))
        w_caus_c = p_cell
        w_conf_c = (1.0 - p_cell) * q_conf
        w_null_c = (1.0 - p_cell) * (1.0 - q_conf)
        w_act_c = w_caus_c + w_conf_c
        r_h4_c = w_caus_c / pt.clip(w_act_c, 1e-12, 1.0)

        log_r_h4 = pt.log(pt.clip(r_h4_c[cell_idx], 1e-12, 1.0))
        log_r_h3 = pt.log(pt.clip(1.0 - r_h4_c[cell_idx], 1e-12, 1.0))
        ll_h4_arch = log_r_h4 + log_2a4
        ll_h3_arch = log_r_h3 + log_2a3
        ll_arch_i = pm.math.logaddexp(ll_h3_arch, ll_h4_arch)
        p_h4_given_act = pm.Deterministic("p_h4_post", pt.exp(ll_h4_arch - ll_arch_i))

        pi_blk_act = pt.clip(pt.dot(M_gp, w_act_c[cell_idx]) / k_per_gp, 1e-12, 1.0 - 1e-12)
        ll_blk_null = pt.log(1.0 - pi_blk_act) + ll_mr_null_gp
        ll_blk_act = pt.log(pi_blk_act) + ll_mr_act_gp + pt.dot(M_gp, w_arch_i * ll_arch_i)
        ll_blk_tot = pm.math.logaddexp(ll_blk_null, ll_blk_act)
        pm.Potential("selected_blocks_lik", pt.sum(ll_blk_tot))

        if bg_df is not None and z_thresh is not None:
            p_unsel_c = pt.clip(w_null_c * (1.0 - p_thresh) + w_act_c * p_unsel_act_exact, 1e-12, 1.0)
            pm.Potential("unselected_bg_lik", pt.sum(n_unsel * pt.log(p_unsel_c)))

        w_post_act_gp = pt.exp(ll_blk_act - ll_blk_tot)
        pm.Deterministic("w_eff_gp", w_post_act_gp * w_hs_given_act_gp)
        pm.Deterministic("mu_gp", w_post_act_gp * w_hs_given_act_gp * (z_tilde_gp / sqrt_W_gp) * s_bar_gp)
        pm.Deterministic("cpp_ext_draw", w_post_act_gp[gp_idx] * p_h4_given_act)

        t0 = time.time()
        trace = pm.sample(
            draws=draws,
            tune=tune,
            chains=chains,
            cores=chains,
            target_accept=target_accept,
            progressbar=False,
            random_seed=seed,
            return_inferencedata=True,
        )
        elapsed = time.time() - t0

    post = trace.posterior
    rhat = az.rhat(trace)
    rhat_summary = {p: float(np.nanmax(rhat[p].to_numpy())) for p in ["alpha_0", "gamma_0", "u"]}

    d["CPP_ext"] = post["cpp_ext_draw"].mean(dim=["chain", "draw"]).values
    d["w_eff_hs"] = post["w_eff_gp"].mean(dim=["chain", "draw"]).values[gp_idx]
    d["P_H4_cond_ext"] = post["p_h4_post"].mean(dim=["chain", "draw"]).values
    d["eff_ext_mean"] = post["mu_gp"].mean(dim=["chain", "draw"]).values[gp_idx]

    meta = {
        "elapsed_s": elapsed,
        "divergences": int(trace.sample_stats["diverging"].values.sum()),
        "rhat_max": rhat_summary,
        "alpha_0_mean": float(post["alpha_0"].mean()),
        "gamma_0_mean": float(post["gamma_0"].mean()),
    }
    return d, meta
