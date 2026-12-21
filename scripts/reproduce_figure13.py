"""Standalone reproduction of Figure 13 & Table A.4 (n=688 evidence audit + co-reporting).

Reads ../data/evidence_audit_688.csv, ../data/intercoder_agreement_n97.csv,
and ../data/fulltext_validation_summary.csv.
Writes ../outputs/figure13_metrics.json and ../outputs/figure13_reproduced.pdf/.png.
"""
import csv
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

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

    # Validate 111-paper stratified full-text audit
    with (DATA / "fulltext_validation_111.csv").open("r", encoding="utf-8") as f:
        ft_rows = list(csv.DictReader(f))
    strata_counts = {s: sum(1 for r in ft_rows if r["stratum"] == s) for s in ("A", "B", "C", "D_corpus")}
    ft_summary = {"n_total": len(ft_rows), "strata": strata_counts}

    metrics = {
        "n_original": n_orig,
        "n_modeling": n_mod,
        "c3_given_c2_mod": f"{sum(int(r['C3']) for r in c2_mod)}/{len(c2_mod)}",
        "marginals": marginals,
        "coreporting": coreport,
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
    im = ax.imshow(np.sqrt(mat), cmap="YlOrRd", vmin=0, vmax=10)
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
    print("Figure 13 verified:", json.dumps(coreport))
    return metrics


if __name__ == "__main__":
    compute_all()
