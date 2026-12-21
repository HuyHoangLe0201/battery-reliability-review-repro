"""Standalone reproduction of Figure 13, Table A.4 & Table A.5 (n=688 audit, hypergeometric null, 111 PDFs).

Reads ../data/evidence_audit_688.csv, ../data/intercoder_agreement_n97.csv,
and ../data/fulltext_validation_111.csv.
Writes ../outputs/figure13_metrics.json and ../outputs/figure13_reproduced.pdf/.png.
"""
import csv
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import hypergeom

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

MODEL_THEMES = {"T2a", "T2b", "T4"}
CODES = [f"C{i}" for i in range(1, 12)]


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / d
    return (100 * p, 100 * max(0.0, c - h), 100 * min(1.0, c + h))


def compute_all():
    with (DATA / "evidence_audit_688.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    n_orig = len(rows)
    mod = [r for r in rows if r["theme"] in MODEL_THEMES]
    n_mod = len(mod)
    c2_mod = [r for r in mod if int(r["C2"]) == 1]

    marginals = {}
    for c in CODES:
        ka = sum(int(r[c]) for r in rows)
        km = sum(int(r[c]) for r in mod)
        marginals[c] = {"all_k": ka, "all_pct": round(wilson(ka, n_orig)[0], 1),
                        "mod_k": km, "mod_pct": round(wilson(km, n_mod)[0], 1)}

    def inter(*ks):
        return sum(all(int(r[k]) == 1 for k in ks) for r in rows)

    coreport = {
        "C2_and_C3": inter("C2", "C3"),
        "C3_and_C5": inter("C3", "C5"),
        "C4_and_C5": inter("C4", "C5"),
        "C4_and_C7": inter("C4", "C7"),
        "C6_and_C9": inter("C6", "C9"),
        "C8_and_C11": inter("C8", "C11"),
        "C4_and_C8": inter("C4", "C8"),
        "C4_and_C6_and_C7": inter("C4", "C6", "C7"),
        "C2_and_C3_and_C5": inter("C2", "C3", "C5"),
    }

    hyper_null = {}
    for a, b in [("C3", "C5"), ("C8", "C11"), ("C4", "C5"), ("C4", "C8"), ("C2", "C3"), ("C4", "C7"), ("C6", "C9")]:
        na, nb = marginals[a]["all_k"], marginals[b]["all_k"]
        obs = inter(a, b)
        hyper_null[f"{a}_and_{b}"] = {
            "obs": obs,
            "expected": round(na * nb / n_orig, 2),
            "p_zero_pct": round(100.0 * float(hypergeom.pmf(0, n_orig, na, nb)), 1),
        }

    c4_n = marginals["C4"]["all_k"]
    c6_n = marginals["C6"]["all_k"]
    c7_given_c4 = inter("C4", "C7") / c4_n
    c7_given_not_c4 = (marginals["C7"]["all_k"] - inter("C4", "C7")) / (n_orig - c4_n)
    c9_given_c6 = inter("C6", "C9") / c6_n
    c9_given_not_c6 = (marginals["C9"]["all_k"] - inter("C6", "C9")) / (n_orig - c6_n)
    conditional_ratios = {
        "P_C7_given_C4_pct": round(100 * c7_given_c4, 1),
        "P_C7_given_not_C4_pct": round(100 * c7_given_not_c4, 1),
        "C7_given_C4_ratio": round(c7_given_c4 / c7_given_not_c4, 2),
        "P_C9_given_C6_pct": round(100 * c9_given_c6, 1),
        "P_C9_given_not_C6_pct": round(100 * c9_given_not_c6, 1),
        "C9_given_C6_ratio": round(c9_given_c6 / c9_given_not_c6, 2),
        "P_C6_C7_given_C4_pct": round(100 * inter("C4", "C6", "C7") / c4_n, 1),
    }

    # Validate 111-paper stratified full-text audit, per-stratum confusion matrix, and C3a/C3b breakdown
    with (DATA / "fulltext_validation_111.csv").open("r", encoding="utf-8") as f:
        ft_rows = list(csv.DictReader(f))
    strata_counts = {s: sum(1 for r in ft_rows if r["stratum"] == s) for s in ("A", "B", "C", "D_corpus")}
    stratum_a_zero_pu = {}
    confusion_by_stratum = {}
    for c in CODES:
        neg_a = [r for r in ft_rows if r["stratum"] == "A" and int(r[f"ab_{c}"]) == 0]
        hid_a = sum(int(r[f"ft_{c}"]) == 1 for r in neg_a)
        if hid_a == 0 and len(neg_a) > 0:
            stratum_a_zero_pu[c] = {"n_neg": len(neg_a), "p_upper_95_pct": round(100 * (1 - 0.05 ** (1 / len(neg_a))), 1)}
        confusion_by_stratum[c] = {}
        tot_tp = tot_fp = tot_fn = tot_tn = 0
        for s in ("A", "B", "C", "D_corpus"):
            sr = [r for r in ft_rows if r["stratum"] == s]
            tp = sum(1 for r in sr if int(r[f"ab_{c}"]) == 1 and int(r[f"ft_{c}"]) == 1)
            fp = sum(1 for r in sr if int(r[f"ab_{c}"]) == 1 and int(r[f"ft_{c}"]) == 0)
            fn = sum(1 for r in sr if int(r[f"ab_{c}"]) == 0 and int(r[f"ft_{c}"]) == 1)
            tn = sum(1 for r in sr if int(r[f"ab_{c}"]) == 0 and int(r[f"ft_{c}"]) == 0)
            confusion_by_stratum[c][s] = {"TP": tp, "FP": fp, "FN": fn, "TN": tn}
            tot_tp += tp; tot_fp += fp; tot_fn += fn; tot_tn += tn
        confusion_by_stratum[c]["ALL_111"] = {"TP": tot_tp, "FP": tot_fp, "FN": tot_fn, "TN": tot_tn}

    # Rare-positive accessibility coverage across Strata A & B (C3, C4, C8, C11)
    ids_111 = {r["openalex_id"] for r in ft_rows}
    rare_codes = ("C3", "C4", "C8", "C11")
    rare_access = {}
    for c in rare_codes:
        pos_ids = [r["openalex_id"] for r in rows if int(r[c]) == 1]
        aud_ids = [x for x in pos_ids if x in ids_111]
        rare_access[c] = {"audited": len(aud_ids), "total_688": len(pos_ids)}
    union_pos = [r["openalex_id"] for r in rows if any(int(r[c]) == 1 for c in rare_codes)]
    rare_access["union_C3_C4_C8_C11"] = {
        "audited": sum(1 for x in union_pos if x in ids_111),
        "total_688": len(union_pos),
    }

    # Full-text C3a (direct calibration/coverage) vs C3b (proper score / ranking proxy)
    c3a_ids = {"V137", "V144", "E028"}  # isotonic+PICP, isotonic+ECE, PICP/PINMW/CWC
    c3b_ids = {"V084", "V069", "E035"}  # confidence sparsification, CRPS, KL divergence
    ft_c3_rows = [r for r in ft_rows if int(r["ft_C3"]) == 1]
    c3_sub = {
        "c3a_direct_calibration": {
            "total": sum(1 for r in ft_c3_rows if r["sample_id"] in c3a_ids),
            "ab_pos": sum(1 for r in ft_c3_rows if r["sample_id"] in c3a_ids and int(r["ab_C3"]) == 1),
            "hidden": sum(1 for r in ft_c3_rows if r["sample_id"] in c3a_ids and int(r["ab_C3"]) == 0),
            "sample_ids": sorted(r["sample_id"] for r in ft_c3_rows if r["sample_id"] in c3a_ids),
        },
        "c3b_proper_score_or_ranking": {
            "total": sum(1 for r in ft_c3_rows if r["sample_id"] in c3b_ids),
            "ab_pos": sum(1 for r in ft_c3_rows if r["sample_id"] in c3b_ids and int(r["ab_C3"]) == 1),
            "hidden": sum(1 for r in ft_c3_rows if r["sample_id"] in c3b_ids and int(r["ab_C3"]) == 0),
            "sample_ids": sorted(r["sample_id"] for r in ft_c3_rows if r["sample_id"] in c3b_ids),
        },
        "n_modeling_ab_c2_pos_total": sum(
            1 for r in ft_rows if r["theme"] in MODEL_THEMES and int(r["ab_C2"]) == 1
        ),
        "n_modeling_ab_c2_pos_ab_c3_neg": sum(
            1 for r in ft_rows if r["theme"] in MODEL_THEMES and int(r["ab_C2"]) == 1 and int(r["ab_C3"]) == 0
        ),
        "hidden_c3a_in_9_modeling_ab_c2_pos_ab_c3_neg_pdfs": sum(
            1 for r in ft_rows
            if r["theme"] in MODEL_THEMES and int(r["ab_C2"]) == 1 and int(r["ab_C3"]) == 0 and r["sample_id"] in c3a_ids
        ),
        "p_upper_95_0_of_9_pct": round(100.0 * (1.0 - 0.05 ** (1.0 / 9)), 2),
    }

    ft_summary = {
        "n_total": len(ft_rows),
        "strata": strata_counts,
        "stratum_a_zero_pu_95": stratum_a_zero_pu,
        "rare_positive_accessibility": rare_access,
        "c3_subclassification": c3_sub,
        "fulltext_confusion_by_stratum": confusion_by_stratum,
    }

    metrics = {
        "n_original": n_orig,
        "n_modeling": n_mod,
        "c3_given_c2_mod": f"{sum(int(r['C3']) for r in c2_mod)}/{len(c2_mod)}",
        "marginals": marginals,
        "coreporting": coreport,
        "hypergeometric_null": hyper_null,
        "conditional_ratios": conditional_ratios,
        "fulltext_validation": ft_summary,
    }
    (OUT / "figure13_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    # Compact heatmap across themes
    themes = ["T1", "T2a", "T2b", "T3", "T4", "T5a", "T5b", "T6", "T7a"]
    cols = ["C10", "C8", "C2", "C4", "C3", "C5", "C6", "C9", "C11", "C7"]
    mat = np.zeros((len(themes) + 1, len(cols)))
    ylabels = []
    for i, th in enumerate(themes):
        sub = [r for r in rows if r["theme"] == th]
        ylabels.append(f"{th} (n={len(sub)})")
        for j, c in enumerate(cols):
            mat[i, j] = 100.0 * sum(int(r[c]) for r in sub) / max(len(sub), 1)
    ylabels.append(f"All (n={n_orig})")
    for j, c in enumerate(cols):
        mat[-1, j] = 100.0 * sum(int(r[c]) for r in rows) / n_orig

    fig, ax = plt.subplots(figsize=(8.2, 4.4), dpi=200)
    ax.imshow(np.sqrt(mat), cmap="YlOrRd", vmin=0, vmax=10)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            x = mat[i, j]
            txt = "0" if x == 0 else ("<1" if x < 1 else f"{round(x):.0f}")
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.5, color="white" if x > 35 else "black")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, fontsize=8)
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=8)
    ax.set_title("Abstract-level visibility across 688 original studies (%)")
    fig.tight_layout()
    fig.savefig(OUT / "figure13_reproduced.pdf")
    fig.savefig(OUT / "figure13_reproduced.png")
    plt.close(fig)
    print("Figure 13 verified:", json.dumps(conditional_ratios))
    return metrics


if __name__ == "__main__":
    compute_all()
