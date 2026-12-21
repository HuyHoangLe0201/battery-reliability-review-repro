"""Standalone reproduction of 2x2 4-panel Figure 12 & Table A.3 (Part C).

Implements 60-point (and 120-point convergence check) Gauss-Hermite quadrature for
nested pack unintercepted-propagation models M0-M3 at matched unconditional component means,
exact 4-term moment decomposition of A_H, 20x hazard domain check, and 60-vs-100 node
3D Gauss-Hermite fixed-marginal partial dependence across rho in [0, 1].
Writes ../outputs/figure12_reproduced.pdf/.png and ../outputs/figure12_metrics.json.
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import brentq

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

N_CELLS = 288
H_CELL_0 = 1.5 * 3.4e-7 * 15.0  # 7.65e-6
MU_P = 0.25
MU_B = 0.15


def gh_rule(n):
    x, w = hermgauss(n)
    return np.sqrt(2.0) * x, w / np.sqrt(np.pi)


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -35.0, 35.0)))


def solve_logit_intercept(beta, target, z, w):
    if abs(beta) < 1e-12:
        return float(np.log(target / (1.0 - target)))
    return float(brentq(lambda a0: float(np.dot(w, sigmoid(a0 + beta * z))) - target, -25.0, 25.0))


def matched_logit(beta, target, z, w):
    if abs(beta) < 1e-12:
        return np.full_like(z, target)
    a = solve_logit_intercept(beta, target, z, w)
    return sigmoid(a + beta * z)


def eval_models(sw, bp, bb=None, h_cell=H_CELL_0, n_gh=60):
    if bb is None:
        bb = bp
    z, w = gh_rule(n_gh)
    W = np.exp(sw * z - 0.5 * sw ** 2) if sw > 0 else np.ones_like(z)
    p0 = float(1.0 - np.exp(-N_CELLS * h_cell * MU_P * MU_B))
    p1 = float(np.dot(w, 1.0 - np.exp(-N_CELLS * h_cell * W * MU_P * MU_B)))
    qp = matched_logit(bp, MU_P, z, w)
    qb = matched_logit(bb, MU_B, z, w)
    p2 = float(np.dot(w, 1.0 - np.exp(-N_CELLS * h_cell * W * qp * MU_B)))
    p3 = float(np.dot(w, 1.0 - np.exp(-N_CELLS * h_cell * W * qp * qb)))
    pb_init = float(np.dot(w, W * qb) / np.dot(w, W))
    t_wp = float(np.dot(w, (W - 1.0) * (qp - MU_P)) / MU_P)
    t_wb = float(np.dot(w, (W - 1.0) * (qb - MU_B)) / MU_B)
    t_pb = float(np.dot(w, (qp - MU_P) * (qb - MU_B)) / (MU_P * MU_B))
    t_wpb = float(np.dot(w, (W - 1.0) * (qp - MU_P) * (qb - MU_B)) / (MU_P * MU_B))
    a_h = 1.0 + t_wp + t_wb + t_pb + t_wpb
    return dict(p_m0=p0, m1=p1 / p0, m2=p2 / p0, m3=p3 / p0, p_bc_given_h=pb_init,
                decomp=dict(t_wp=t_wp, t_wb=t_wb, t_pb=t_pb, t_wpb=t_wpb, sum=a_h))


def eval_partial_dependence(rho, sw=1.2, bp=2.2, bb=2.2, n_gh=60, h_mult=1.0):
    z, w = gh_rule(n_gh)
    a_p = solve_logit_intercept(bp, MU_P, z, w)
    a_b = solve_logit_intercept(bb, MU_B, z, w)
    W = np.exp(sw * z - 0.5 * sw ** 2)
    s = np.sqrt(max(0.0, 1.0 - rho ** 2))
    c = N_CELLS * H_CELL_0 * h_mult
    p0 = float(1.0 - np.exp(-c * MU_P * MU_B))
    p_up = 0.0
    pb_num = 0.0
    ah_num = 0.0
    t_wp = 0.0
    t_wb = 0.0
    t_pb = 0.0
    t_wpb = 0.0
    for iz, (zv, wz) in enumerate(zip(z, w)):
        qp_v = sigmoid(a_p + bp * (rho * zv + s * z))
        qb_v = sigmoid(a_b + bb * (rho * zv + s * z))
        eqp = float(np.dot(w, qp_v))
        eqb = float(np.dot(w, qb_v))
        d_w = W[iz] - 1.0
        d_p = eqp - MU_P
        d_b = eqb - MU_B
        pb_num += wz * W[iz] * eqb
        ah_num += wz * W[iz] * eqp * eqb
        t_wp += wz * d_w * d_p / MU_P
        t_wb += wz * d_w * d_b / MU_B
        t_pb += wz * d_p * d_b / (MU_P * MU_B)
        t_wpb += wz * d_w * d_p * d_b / (MU_P * MU_B)
        mat = 1.0 - np.exp(-c * W[iz] * np.outer(qp_v, qb_v))
        p_up += wz * float(w @ mat @ w)
    a_h = ah_num / (MU_P * MU_B)
    third_order_share = (100.0 * t_wpb / (a_h - 1.0)) if abs(a_h - 1.0) > 1e-12 else 0.0
    return dict(rho=rho, p_up=p_up, a_risk=p_up / p0, a_h=a_h, p_bc_given_h=pb_num,
                decomp=dict(t_wp=t_wp, t_wb=t_wb, t_pb=t_pb, t_wpb=t_wpb, sum=a_h),
                third_order_excess_share_pct=third_order_share)


def eval_first_initiation_exit(sw=1.2, bp=2.2, bb=2.2, h_mult=1.0, n_gh=60):
    """Alternative competing-exit sensitivity: pack exposure stops at first cell runaway."""
    z, w = gh_rule(n_gh)
    W = np.exp(sw * z - 0.5 * sw ** 2)
    qp = matched_logit(bp, MU_P, z, w)
    qb = matched_logit(bb, MU_B, z, w)
    c = N_CELLS * H_CELL_0 * h_mult
    p0_cont = float(1.0 - np.exp(-c * MU_P * MU_B))
    p3_cont = float(np.dot(w, 1.0 - np.exp(-c * W * qp * qb)))
    a_cont = p3_cont / p0_cont
    p0_first = float(MU_P * MU_B * (1.0 - np.exp(-c)))
    p3_first = float(np.dot(w, qp * qb * (1.0 - np.exp(-c * W))))
    a_first = p3_first / p0_first
    rel_diff_pct = 100.0 * (a_first - a_cont) / a_cont
    return dict(
        a_cont=round(a_cont, 4),
        a_first=round(a_first, 4),
        a_cont_exact=a_cont,
        a_first_exact=a_first,
        p_first_pct=round(100.0 * p3_first, 5),
        rel_diff_pct=round(rel_diff_pct, 3),
    )


def compute_all():
    sym_table = []
    max_diff = 0.0
    for sw in (0.8, 1.2):
        for bc in (-0.8, 0.8, 1.5, 2.2):
            r60 = eval_models(sw, bc, n_gh=60)
            r120 = eval_models(sw, bc, n_gh=120)
            max_diff = max(max_diff, abs(r60["m2"] - r120["m2"]), abs(r60["m3"] - r120["m3"]))
            sym_table.append({"sigma_w": sw, "beta_cc": bc, "m2": round(r60["m2"], 4), "m3": round(r60["m3"], 4),
                              "p_bc_given_h_pct": round(100 * r60["p_bc_given_h"], 2),
                              "decomp": {k: round(v, 3) for k, v in r60["decomp"].items()}})
    mixed = {}
    for bp, bb in [(-0.8, -0.8), (-0.8, 0.8), (-0.8, 1.5), (-0.8, 2.2), (0.0, 2.2), (0.8, 2.2), (1.5, 2.2), (2.2, 2.2), (2.2, -0.8)]:
        mixed[f"{bp:+.1f},{bb:+.1f}"] = round(eval_models(1.2, bp, bb)["m3"], 4)

    pd_table = []
    max_pd_diff = 0.0
    for rho in (0.0, 0.25, 0.50, 0.75, 0.90, 1.00):
        r60 = eval_partial_dependence(rho, n_gh=60)
        r100 = eval_partial_dependence(rho, n_gh=100)
        max_pd_diff = max(max_pd_diff, abs(r60["a_risk"] - r100["a_risk"]))
        pd_table.append({
            "rho": rho,
            "p_up_pct": round(100 * r60["p_up"], 5),
            "a_risk": round(r60["a_risk"], 4),
            "a_h": round(r60["a_h"], 4),
            "p_bc_given_h_pct": round(100 * r60["p_bc_given_h"], 2),
            "q_b_init_pct": round(100 * r60["p_bc_given_h"], 2),
            "decomp": {k: round(v, 4) for k, v in r60["decomp"].items()},
            "third_order_excess_share_pct": round(r60["third_order_excess_share_pct"], 2) if rho > 0 else None,
        })
    r20x = eval_partial_dependence(1.0, n_gh=60, h_mult=20.0)
    peak_d = eval_models(1.2, 2.2, 2.2)["decomp"]
    three_way_pct = round(100.0 * peak_d["t_wpb"] / (peak_d["sum"] - 1.0), 1)
    fi_1x_60 = eval_first_initiation_exit(h_mult=1.0, n_gh=60)
    fi_1x_120 = eval_first_initiation_exit(h_mult=1.0, n_gh=120)
    fi_20x_60 = eval_first_initiation_exit(h_mult=20.0, n_gh=60)
    fi_20x_120 = eval_first_initiation_exit(h_mult=20.0, n_gh=120)
    fi_max_diff = max(
        abs(fi_1x_60["a_first_exact"] - fi_1x_120["a_first_exact"]),
        abs(fi_20x_60["a_first_exact"] - fi_20x_120["a_first_exact"]),
    )

    metrics = {
        "p_m0": eval_models(0.8, 0.0)["p_m0"],
        "max_gh_60_vs_120_diff": max_diff,
        "max_gh_partial_60_vs_100_diff": max_pd_diff,
        "three_way_excess_share_pct": three_way_pct,
        "peak_20x_exact_vs_ah": {"a_risk_20x": round(r20x["a_risk"], 4), "a_h": round(r20x["a_h"], 4)},
        "first_initiation_termination": {
            "h_1x": {k: v for k, v in fi_1x_60.items() if not k.endswith("_exact")},
            "h_20x": {k: v for k, v in fi_20x_60.items() if not k.endswith("_exact")},
            "max_gh_60_vs_120_diff": fi_max_diff,
        },
        "symmetric_table": sym_table,
        "mixed_sign_sw12": mixed,
        "partial_dependence": pd_table,
        "m1_20x_sw12": round(eval_models(1.2, 0.0, h_cell=20 * H_CELL_0)["m1"], 4),
    }
    (OUT / "figure12_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    # 2x2 reproduction plot
    cmap = LinearSegmentedColormap.from_list("div", ["#123f7a", "#4a90d9", "#faf9f5", "#e58d4e", "#9e2a1c"])
    norm = TwoSlopeNorm(vmin=-1.6, vcenter=0.0, vmax=3.4)
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 6.2), dpi=200)
    cc = np.linspace(-0.8, 2.2, 80)
    for sw, ls in [(0.8, "-"), (1.2, "--")]:
        axes[0, 0].plot(cc, [eval_models(sw, c)["m2"] for c in cc], color="#2b6cb0", ls=ls, label=f"M2 (sw={sw})")
        axes[0, 0].plot(cc, [eval_models(sw, c)["m3"] for c in cc], color="#c8651b", ls=ls, label=f"M3 (sw={sw})")
    axes[0, 0].axhline(1.0, color="#666666", ls=":", lw=0.8)
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_title("(a) Model hierarchy")
    axes[0, 0].legend(fontsize=7, frameon=False)

    sw_g = np.linspace(0.2, 1.2, 50)
    cc_g = np.linspace(-0.8, 2.2, 60)
    Zb = np.array([[np.log2(eval_models(s, c)["m3"]) for c in cc_g] for s in sw_g])
    axes[0, 1].pcolormesh(cc_g, sw_g, Zb, cmap=cmap, norm=norm, shading="gouraud")
    axes[0, 1].set_title("(b) Common-stress sensitivity")

    bp_g = np.linspace(-0.8, 2.2, 45)
    bb_g = np.linspace(-0.8, 2.2, 45)
    Zc = np.array([[np.log2(eval_models(1.2, p, b)["m3"]) for p in bp_g] for b in bb_g])
    axes[1, 0].pcolormesh(bp_g, bb_g, Zc, cmap=cmap, norm=norm, shading="gouraud")
    axes[1, 0].set_title("(c) Opposing dependencies (sw=1.2)")

    rhos = [r["rho"] for r in pd_table]
    axes[1, 1].plot(rhos, [r["a_risk"] for r in pd_table], "o-", color="#c8651b", label="A_risk (left)")
    axr = axes[1, 1].twinx()
    axr.plot(rhos, [r["q_b_init_pct"] for r in pd_table], "s--", color="#2b6cb0", label="q_B,init % (right)")
    axes[1, 1].set_title("(d) Fixed-marginal partial dependence")
    axes[1, 1].set_xlabel("Shared-stress loading rho")

    fig.tight_layout()
    fig.savefig(OUT / "figure12_reproduced.pdf")
    fig.savefig(OUT / "figure12_reproduced.png")
    plt.close(fig)
    print(f"Figure 12 verified: 60-120={max_diff:.2e}, pd 60-100={max_pd_diff:.2e}, 3-way={three_way_pct:.1f}%")
    return metrics


if __name__ == "__main__":
    compute_all()
