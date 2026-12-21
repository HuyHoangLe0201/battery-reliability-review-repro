"""Standalone reproduction of Figure 6 & Table A.3 (Parts A-B).

Reads ../data/harris2017_lifetimes_24.csv and ../data/arc_cohorts_8.csv.
Writes ../outputs/figure6_reproduced.pdf/.png and ../outputs/figure6_metrics.json.
"""
from itertools import combinations
import csv
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import gamma as gfn
from scipy.stats import beta as beta_dist, binom, gamma as gamma_dist, linregress, mannwhitneyu, norm, spearmanr, ttest_ind

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

T_AMB = 25.0
P0_FRESH = 0.03
SIGMA_LN = 0.30
CV_MATCHED = float(np.sqrt(np.exp(SIGMA_LN ** 2) - 1.0))
EFC_PER_YEAR = 50.0


def load_harris():
    fail, cens = [], []
    with (DATA / "harris2017_lifetimes_24.csv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            (fail if int(r["event_observed"]) == 1 else cens).append(float(r["cycles"]))
    return np.array(fail), np.array(cens)


def load_arc():
    rows = []
    with (DATA / "arc_cohorts_8.csv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({
                "study_id": r["study_id"],
                "label": r["label"],
                "t2_f": float(r["t2_fresh_C"]),
                "t2_a": float(r["t2_aged_C"]),
                "dt2": float(r["delta_t2_C"]),
                "tier": int(r["tier"]),
                "qual_zero": r["qualitative_zero"].lower() == "true",
            })
    return rows


def fit_weibull_mle(fail, cens):
    def nll(th):
        b, e = np.exp(th[0]), np.exp(th[1])
        lf = np.log(b) - np.log(e) + (b - 1.0) * (np.log(fail) - np.log(e)) - (fail / e) ** b
        lc = -((cens / e) ** b) if len(cens) else 0.0
        return -(np.sum(lf) + np.sum(lc))
    res = minimize(nll, [np.log(4.0), np.log(500.0)], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-10})
    return float(np.exp(res.x[0])), float(np.exp(res.x[1]))


def profile_b10_lower_95(fail, cens, b_hat, e_hat):
    def nll_b10(b10, log_b):
        b = np.exp(log_b)
        e = b10 / ((-np.log(0.9)) ** (1.0 / b))
        lf = np.log(b) - np.log(e) + (b - 1.0) * (np.log(fail) - np.log(e)) - (fail / e) ** b
        lc = -((cens / e) ** b) if len(cens) else 0.0
        return -(np.sum(lf) + np.sum(lc))
    nll_min = nll_b10(e_hat * (-np.log(0.9)) ** (1.0 / b_hat), np.log(b_hat))
    crit = 0.5 * (norm.ppf(0.95) ** 2)
    b10_hat = e_hat * (-np.log(0.9)) ** (1.0 / b_hat)
    def diff(x):
        opt = minimize(lambda lb: nll_b10(x, lb[0]), [np.log(b_hat)], method="Nelder-Mead")
        return opt.fun - nll_min - crit
    return float(brentq(diff, 120.0, b10_hat - 1.0))


def m_lognorm(tf, ta, sigma=SIGMA_LN, p0=P0_FRESH, tamb=T_AMB):
    z0 = norm.ppf(1.0 - p0)
    mu = np.log(tf - tamb) - z0 * sigma
    return float((1.0 - norm.cdf((np.log(max(ta - tamb, 10.0)) - mu) / sigma)) / p0)


def m_gamma(tf, ta, cv=CV_MATCHED, p0=P0_FRESH, tamb=T_AMB):
    k = 1.0 / cv ** 2
    theta = (tf - tamb) / gamma_dist.ppf(1.0 - p0, a=k)
    return float((1.0 - gamma_dist.cdf(max(ta - tamb, 10.0), a=k, scale=theta)) / p0)


def m_weibull(tf, ta, cv=CV_MATCHED, p0=P0_FRESH, tamb=T_AMB):
    c = brentq(lambda s: np.sqrt(gfn(1 + 2 / s) / gfn(1 + 1 / s) ** 2 - 1) - cv, 0.5, 20.0)
    lam = (tf - tamb) / ((-np.log(p0)) ** (1.0 / c))
    return float(np.exp(-((max(ta - tamb, 10.0) / lam) ** c)) / p0)


def exact_perm_p(g1, g2):
    all_v = list(g1) + list(g2)
    obs = abs(np.mean(g1) - np.mean(g2))
    cnt = tot = 0
    for idx in combinations(range(len(all_v)), len(g1)):
        s = [all_v[i] for i in idx]
        p = [all_v[i] for i in range(len(all_v)) if i not in idx]
        tot += 1
        if abs(np.mean(s) - np.mean(p)) >= obs - 1e-12:
            cnt += 1
    return cnt / tot, cnt, tot


def run_pack_policy(beta_yr, eta_yr, m_val, retire=False, replace=False, d=1.0,
                    alpha=1.5, h0=3.4e-7, n_cells=288, t_max=15.0, dt=0.005):
    t = np.arange(0.0, t_max + dt, dt)
    a01 = (beta_yr / eta_yr) * (t / eta_yr) ** (beta_yr - 1.0)
    a02 = h0 * (1.0 + alpha * (t / eta_yr) ** 2)
    if replace:
        S0 = np.exp(-(t / eta_yr) ** beta_yr)
        fS = a01 * S0
        H0 = np.concatenate([[0.0], np.cumsum((S0 * a02)[:-1] * dt)])
        r = np.zeros_like(t)
        for k in range(1, len(t)):
            r[k] = fS[k] + np.dot(r[1:k], fS[k - 1:0:-1]) * dt
        Hp = np.zeros_like(t)
        for k in range(1, len(t)):
            Hp[k] = H0[k] + np.dot(r[:k + 1], H0[k::-1]) * dt
        return t, 1.0 - np.exp(-n_cells * Hp)
    a12 = np.zeros_like(t) if retire else m_val * d * a02
    P0 = np.exp(-np.concatenate([[0.0], np.cumsum((a01 + a02)[:-1] * dt)]))
    P1 = np.zeros_like(t)
    for k in range(1, len(t)):
        P1[k] = 0.0 if retire else P1[k - 1] + (a01[k - 1] * P0[k - 1] - a12[k - 1] * P1[k - 1]) * dt
    cum = np.concatenate([[0.0], np.cumsum((a02 * P0 + a12 * P1)[:-1] * dt)])
    return t, 1.0 - (1.0 - cum) ** n_cells


def fit_lognormal_mle(fail, cens):
    lf_data, lc_data = np.log(fail), np.log(cens)
    def nll(th):
        mu, s = th[0], np.exp(th[1])
        lf = -np.log(fail) - np.log(s) + norm.logpdf((lf_data - mu) / s)
        lc = norm.logsf((lc_data - mu) / s) if len(cens) else 0.0
        return -(np.sum(lf) + np.sum(lc))
    res = minimize(nll, [np.mean(lf_data), np.log(np.std(lf_data))], method="Nelder-Mead",
                   options={"xatol": 1e-10, "fatol": 1e-10})
    return float(res.x[0]), float(np.exp(res.x[1]))


def profile_lognormal_b10_lo95(fail, cens, mu_hat, s_hat):
    lf_data, lc_data = np.log(fail), np.log(cens)
    z10 = norm.ppf(0.10)
    def nll_b10(b10, log_s):
        s = np.exp(log_s)
        mu = np.log(b10) - z10 * s
        lf = -np.log(fail) - np.log(s) + norm.logpdf((lf_data - mu) / s)
        lc = norm.logsf((lc_data - mu) / s) if len(cens) else 0.0
        return -(np.sum(lf) + np.sum(lc))
    b10_hat = float(np.exp(mu_hat + z10 * s_hat))
    nll_min = nll_b10(b10_hat, np.log(s_hat))
    crit = 0.5 * (norm.ppf(0.95) ** 2)
    def diff(x):
        opt = minimize(lambda ls: nll_b10(x, ls[0]), [np.log(s_hat)], method="Nelder-Mead")
        return opt.fun - nll_min - crit
    return b10_hat, float(brentq(diff, 150.0, b10_hat - 0.5))


def fit_normal_mle(fail, cens):
    def nll(th):
        mu, s = th[0], np.exp(th[1])
        lf = -np.log(s) + norm.logpdf((fail - mu) / s)
        lc = norm.logsf((cens - mu) / s) if len(cens) else 0.0
        return -(np.sum(lf) + np.sum(lc))
    res = minimize(nll, [np.mean(fail), np.log(np.std(fail))], method="Nelder-Mead",
                   options={"xatol": 1e-10, "fatol": 1e-10})
    return float(res.x[0]), float(np.exp(res.x[1]))


def profile_normal_b10_lo95(fail, cens, mu_hat, s_hat):
    z10 = norm.ppf(0.10)
    def nll_b10(b10, log_s):
        s = np.exp(log_s)
        mu = b10 - z10 * s
        lf = -np.log(s) + norm.logpdf((fail - mu) / s)
        lc = norm.logsf((cens - mu) / s) if len(cens) else 0.0
        return -(np.sum(lf) + np.sum(lc))
    b10_hat = float(mu_hat + z10 * s_hat)
    nll_min = nll_b10(b10_hat, np.log(s_hat))
    crit = 0.5 * (norm.ppf(0.95) ** 2)
    def diff(x):
        opt = minimize(lambda ls: nll_b10(x, ls[0]), [np.log(s_hat)], method="Nelder-Mead")
        return opt.fun - nll_min - crit
    return b10_hat, float(brentq(diff, 150.0, b10_hat - 0.5))


def compute_all():
    fail, cens = load_harris()
    b_hat, e_hat = fit_weibull_mle(fail, cens)
    b10 = e_hat * (-np.log(0.9)) ** (1.0 / b_hat)
    b10_lo95 = profile_b10_lower_95(fail, cens, b_hat, e_hat)
    eta_yr = e_hat / EFC_PER_YEAR
    # Idealized independent first-cell proxy across 288 cells
    b10_first_cell = b10 * (288.0 ** (-1.0 / b_hat))

    # Full 6-fit Harris qualification check (3 distributions x 2 censoring times: 593, 560)
    harris_qual = {}
    for ctime in (593.0, 560.0):
        c_arr = np.full(len(cens), ctime)
        wb, we = fit_weibull_mle(fail, c_arr)
        wb_b10 = we * (-np.log(0.9)) ** (1.0 / wb)
        wb_lo = profile_b10_lower_95(fail, c_arr, wb, we)
        lmu, ls = fit_lognormal_mle(fail, c_arr)
        ln_b10, ln_lo = profile_lognormal_b10_lo95(fail, c_arr, lmu, ls)
        nmu, ns = fit_normal_mle(fail, c_arr)
        nr_b10, nr_lo = profile_normal_b10_lo95(fail, c_arr, nmu, ns)
        tag = f"cens_{int(ctime)}"
        harris_qual[tag] = {
            "weibull": {"b10": round(wb_b10, 3), "lo95": round(wb_lo, 3)},
            "lognormal": {"b10": round(ln_b10, 3), "lo95": round(ln_lo, 3)},
            "normal": {"b10": round(nr_b10, 3), "lo95": round(nr_lo, 3)},
        }
    all_b10 = [v["b10"] for d in harris_qual.values() for v in d.values()]
    all_lo = [v["lo95"] for d in harris_qual.values() for v in d.values()]
    n_surv_280 = int(np.sum(fail > 280.0) + np.sum(cens >= 280.0))
    cp_lo95_280 = float(beta_dist.ppf(0.05, n_surv_280, len(fail) + len(cens) - n_surv_280 + 1))
    disagreement = {
        "fits": harris_qual,
        "min_b10_point": round(min(all_b10), 3),
        "max_lower_95_bound": round(max(all_lo), 3),
        "integer_horizon_min": int(np.floor(max(all_lo)) + 1),
        "integer_horizon_max": int(np.floor(min(all_b10))),
        "nonparametric_280": {
            "survivors": n_surv_280,
            "total": int(len(fail) + len(cens)),
            "observed_survival_pct": round(100.0 * n_surv_280 / (len(fail) + len(cens)), 2),
            "clopper_pearson_1sided_lo95_pct": round(100.0 * cp_lo95_280, 2),
        },
    }

    arc = load_arc()
    sei = [r["dt2"] for r in arc if r["tier"] == 0]
    plat = [r["dt2"] for r in arc if r["tier"] > 0]
    lr = linregress([r["tier"] for r in arc], [r["dt2"] for r in arc])
    sp = spearmanr([r["tier"] for r in arc], [r["dt2"] for r in arc])
    tw = ttest_ind(sei, plat, equal_var=False)
    mw = mannwhitneyu(sei, plat, alternative="two-sided")
    perm8, _, _ = exact_perm_p(sei, plat)

    # Study-arm aggregation (3 SEI arms, 4 plating arms)
    arms_sei, arms_plat = {}, {}
    for r in arc:
        (arms_sei if r["tier"] == 0 else arms_plat).setdefault(r["study_id"], []).append(r["dt2"])
    as_vals = [float(np.mean(v)) for v in arms_sei.values()]
    ap_vals = [float(np.mean(v)) for v in arms_plat.values()]
    perm_arm, p_cnt, p_tot = exact_perm_p(as_vals, ap_vals)

    # Deterministic pooled multipliers at mean T2 (Tier 1: 214.4 -> 180.8; Tier 2: 213.9 -> 109.7)
    m_mod_det = m_lognorm(214.4, 180.8)
    m_sev_det = m_lognorm(213.9, 109.7)
    m_sev_gam = m_gamma(213.9, 109.7)
    m_sev_wb = m_weibull(213.9, 109.7)

    # 15-yr trajectories (deterministic central curves)
    _, p_ret = run_pack_policy(b_hat, eta_yr, 0.0, retire=True)
    _, p_rep = run_pack_policy(b_hat, eta_yr, 0.0, retire=True, replace=True)
    _, p_ret_fc = run_pack_policy(b_hat, eta_yr * (288.0 ** (-1.0 / b_hat)), 0.0, retire=True)
    _, p_sei = run_pack_policy(b_hat, eta_yr, 1.0)
    _, p_mod = run_pack_policy(b_hat, eta_yr, m_mod_det)
    _, p_sev = run_pack_policy(b_hat, eta_yr, m_sev_det)
    _, p_cap = run_pack_policy(b_hat, eta_yr, m_sev_det, d=0.35)

    # Exact binomial reliability demonstration power plans (R0=0.90, alpha=0.05, R_true=0.98)
    demo_plans = []
    for c_allow in range(5):
        n_min = c_allow + 1
        while float(binom.cdf(c_allow, n_min, 0.10)) > 0.05:
            n_min += 1
        demo_plans.append({
            "max_failures_c": c_allow,
            "min_cells_n": n_min,
            "p_pass_r90_pct": round(100.0 * float(binom.cdf(c_allow, n_min, 0.10)), 2),
            "p_pass_r98_pct": round(100.0 * float(binom.cdf(c_allow, n_min, 0.02)), 2),
        })

    metrics = {
        "harris_beta": round(b_hat, 3),
        "harris_eta_cycles": round(e_hat, 1),
        "harris_b10_cycles": round(b10, 1),
        "harris_b10_lower95_1sided": round(b10_lo95, 1),
        "harris_qualification_6fits": disagreement,
        "demonstration_power_plans": demo_plans,
        "first_cell_288_b10_cycles": round(b10_first_cell, 1),
        "arc_sei_mean_C": round(float(np.mean(sei)), 2),
        "arc_plat_mean_C": round(float(np.mean(plat)), 2),
        "arc_ols_slope": round(float(lr.slope), 2),
        "arc_r2": round(float(lr.rvalue ** 2), 3),
        "arc_spearman_rho": round(float(sp.statistic), 3),
        "arc_welch_p_n8": round(float(tw.pvalue), 4),
        "arc_mw_p_n8": round(float(mw.pvalue), 4),
        "arc_exact_perm_p_n8": round(perm8, 5),
        "arc_exact_perm_p_study_arm": round(perm_arm, 5),
        "arc_exact_perm_frac_study_arm": f"{p_cnt}/{p_tot}",
        "m_mod_det_lognorm": round(m_mod_det, 2),
        "m_sev_det_lognorm": round(m_sev_det, 2),
        "m_sev_det_gamma": round(m_sev_gam, 2),
        "m_sev_det_weibull": round(m_sev_wb, 2),
        "risk15_retired_pct": round(100 * float(p_ret[-1]), 3),
        "risk15_retired_first_cell_pct": round(100 * float(p_ret_fc[-1]), 3),
        "risk15_replaced_pct": round(100 * float(p_rep[-1]), 3),
        "risk15_sei_pct": round(100 * float(p_sei[-1]), 3),
        "risk15_mod_pct": round(100 * float(p_mod[-1]), 3),
        "risk15_sev_pct": round(100 * float(p_sev[-1]), 3),
        "risk15_sev_cap_pct": round(100 * float(p_cap[-1]), 3),
    }
    (OUT / "figure6_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    # Compact 2x2 diagnostic plot
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.0), dpi=200)
    y = np.arange(len(arc))
    cols = ["#1a8f6a" if r["tier"] == 0 else ("#2b6cb0" if r["tier"] == 1 else "#c8651b") for r in arc]
    axes[0].axvline(0, color="#333333", lw=0.8)
    axes[0].barh(y, [r["dt2"] for r in arc], color=cols, height=0.6)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([r["label"] for r in arc], fontsize=8)
    axes[0].invert_yaxis()
    axes[0].set_xlabel(r"Observed $\Delta T_2$ (°C)")
    axes[0].set_title("(a) Paired ARC shifts (n=8)")

    t = np.arange(0.0, 15.005, 0.005)
    for arr, lab, c in [(p_sev, "Severe", "#c8651b"), (p_cap, "Severe (d=0.35)", "#123f7a"),
                        (p_mod, "Moderate", "#2b6cb0"), (p_sei, "SEI-only", "#1a8f6a"),
                        (p_rep, "Retired+replaced", "#6b46c1"), (p_ret, "Retired", "#222222")]:
        axes[1].plot(t, 100 * arr, label=f"{lab}: {100*arr[-1]:.2f}%", color=c, lw=1.6)
    axes[1].set_xlabel("Service age (years)")
    axes[1].set_ylabel("Cell-level TR probability, 288 cells (%)")
    axes[1].set_title("(b) 15-yr illustrative scenarios")
    axes[1].legend(fontsize=7.5, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "figure6_reproduced.pdf")
    fig.savefig(OUT / "figure6_reproduced.png")
    plt.close(fig)
    print("Figure 6 metrics:", json.dumps(metrics, indent=2))
    return metrics


if __name__ == "__main__":
    compute_all()
