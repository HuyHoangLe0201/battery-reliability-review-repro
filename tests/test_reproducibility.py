"""Automated verification of published numbers for Ms. No. RINENG-D-26-24430."""
import csv
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import reproduce_figure6 as f6
import reproduce_figure12 as f12
import reproduce_figure13 as f13


def test_no_copyrighted_pdfs():
    pdfs = [p for p in ROOT.rglob("*.pdf") if "outputs" not in p.parts]
    assert pdfs == [], f"Unexpected third-party PDFs in repo: {pdfs}"


def test_figure6_and_arc_numbers():
    m = f6.compute_all()
    assert abs(m["harris_b10_cycles"] - 311.0) < 0.5
    assert abs(m["harris_b10_lower95_1sided"] - 248.0) < 1.0
    assert abs(m["first_cell_288_b10_cycles"] - 87.6) < 0.5
    assert abs(m["arc_r2"] - 0.917) < 0.002
    assert m["arc_exact_perm_frac_study_arm"] == "2/35"
    assert abs(m["arc_exact_perm_p_study_arm"] - 0.05714) < 0.0005
    assert abs(m["risk15_retired_pct"] - 0.137) < 0.01
    assert abs(m["risk15_replaced_pct"] - 0.203) < 0.01
    assert abs(m["risk15_sev_pct"] - 4.41) < 0.05


def test_figure12_coupled_pack_and_quadrature():
    m = f12.compute_all()
    assert m["max_gh_60_vs_120_diff"] < 1e-7
    assert m["max_gh_partial_60_vs_100_diff"] < 1e-7
    assert abs(m["three_way_excess_share_pct"] - 45.2) < 0.2
    assert abs(m["peak_20x_exact_vs_ah"]["a_risk_20x"] - 8.884) < 0.01
    assert abs(m["peak_20x_exact_vs_ah"]["a_h"] - 10.125) < 0.01
    assert abs(m["mixed_sign_sw12"]["+2.2,+2.2"] - 10.0468) < 0.01
    assert abs(m["mixed_sign_sw12"]["-0.8,+2.2"] - 0.858) < 0.005
    peak_row = [r for r in m["symmetric_table"] if r["sigma_w"] == 1.2 and r["beta_cc"] == 2.2][0]
    assert abs(peak_row["p_bc_given_h_pct"] - 46.08) < 0.1
    assert abs(peak_row["decomp"]["t_wpb"] - 4.12) < 0.05
    pd_map = {r["rho"]: r for r in m["partial_dependence"]}
    assert abs(pd_map[0.0]["a_risk"] - 0.999) < 0.005
    assert abs(pd_map[0.5]["a_risk"] - 3.710) < 0.005
    assert abs(pd_map[0.75]["a_risk"] - 6.419) < 0.005
    assert abs(pd_map[1.0]["a_risk"] - 10.047) < 0.005
    assert abs(pd_map[0.5]["p_bc_given_h_pct"] - 28.45) < 0.1
    assert abs(pd_map[1.0]["p_bc_given_h_pct"] - 46.08) < 0.1


def test_evidence_audit_and_fulltext_integrity():
    m = f13.compute_all()
    assert m["n_original"] == 688
    assert m["n_modeling"] == 365
    assert m["marginals"]["C4"]["all_k"] == 17
    assert m["marginals"]["C3"]["all_k"] == 3
    assert m["c3_given_c2_mod"] == "3/56"
    assert m["coreporting"]["C3_and_C5"] == 0
    assert m["coreporting"]["C8_and_C11"] == 0
    assert m["coreporting"]["C4_and_C5"] == 1
    assert m["coreporting"]["C6_and_C9"] == 47
    assert m["coreporting"]["C4_and_C6_and_C7"] == 7
    assert abs(m["hypergeometric_null"]["C3_and_C5"]["expected"] - 0.20) <= 0.01
    assert abs(m["hypergeometric_null"]["C3_and_C5"]["p_zero_pct"] - 81.6) < 0.2
    assert abs(m["hypergeometric_null"]["C8_and_C11"]["expected"] - 0.33) <= 0.01
    assert abs(m["hypergeometric_null"]["C8_and_C11"]["p_zero_pct"] - 71.7) < 0.2
    assert abs(m["conditional_ratios"]["P_C7_given_C4_pct"] - 52.9) < 0.2
    assert abs(m["conditional_ratios"]["P_C9_given_C6_pct"] - 35.9) < 0.2
    assert abs(m["fulltext_validation"]["stratum_a_zero_pu_95"]["C3"]["p_upper_95_pct"] - 9.5) < 0.2
    assert abs(m["fulltext_validation"]["stratum_a_zero_pu_95"]["C10"]["p_upper_95_pct"] - 9.2) < 0.2

    with (ROOT / "data" / "fulltext_validation_111.csv").open("r", encoding="utf-8") as f:
        ft = list(csv.DictReader(f))
    assert len(ft) == 111
    assert len({r["openalex_id"] for r in ft}) == 111
    assert sum(1 for r in ft if r["stratum"] == "A") == 31
    assert sum(1 for r in ft if r["stratum"] == "B") == 34
    assert sum(1 for r in ft if r["stratum"] == "C") == 4
    assert sum(1 for r in ft if r["stratum"] == "D_corpus") == 42
    import json
    for r in ft:
        ev = json.loads(r["ft_evidence_json"])
        for i in range(1, 12):
            ck = f"C{i}"
            if int(r[f"ft_{ck}"]) == 1:
                assert str(ev.get(ck, "")).strip(), f"Missing quote for {r['sample_id']} {ck}"
