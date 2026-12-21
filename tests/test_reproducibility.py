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
    hq = m["harris_qualification_6fits"]
    assert abs(hq["min_b10_point"] - 311.013) < 0.2
    assert abs(hq["max_lower_95_bound"] - 278.565) < 0.2
    assert hq["integer_horizon_min"] == 279 and hq["integer_horizon_max"] == 311
    np280 = hq["nonparametric_280"]
    assert np280["survivors"] == 23 and np280["total"] == 24
    assert abs(np280["clopper_pearson_1sided_lo95_pct"] - 81.71) < 0.1
    dp = {p["max_failures_c"]: p for p in m["demonstration_power_plans"]}
    assert dp[0]["min_cells_n"] == 29 and abs(dp[0]["p_pass_r98_pct"] - 55.66) < 0.05
    assert dp[1]["min_cells_n"] == 46 and abs(dp[1]["p_pass_r98_pct"] - 76.55) < 0.05
    assert dp[2]["min_cells_n"] == 61 and abs(dp[2]["p_pass_r98_pct"] - 87.69) < 0.05
    assert dp[3]["min_cells_n"] == 76 and abs(dp[3]["p_pass_r98_pct"] - 93.37) < 0.05
    assert dp[4]["min_cells_n"] == 89 and abs(dp[4]["p_pass_r98_pct"] - 96.66) < 0.05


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
    assert abs(pd_map[0.25]["third_order_excess_share_pct"] - 16.8) < 0.15
    assert abs(pd_map[0.5]["third_order_excess_share_pct"] - 30.9) < 0.15
    assert abs(pd_map[0.75]["third_order_excess_share_pct"] - 40.2) < 0.15
    assert abs(pd_map[0.9]["third_order_excess_share_pct"] - 43.6) < 0.15
    assert abs(pd_map[1.0]["third_order_excess_share_pct"] - 45.2) < 0.15
    fi = m["first_initiation_termination"]
    assert abs(fi["h_1x"]["a_first"] - 10.0447) < 0.002
    assert abs(fi["h_20x"]["a_first"] - 8.8443) < 0.002
    assert fi["max_gh_60_vs_120_diff"] < 1e-7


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
    # Check rare-positive accessibility (37/47) & C3a/C3b sub-classification
    ra = m["fulltext_validation"]["rare_positive_accessibility"]
    assert ra["union_C3_C4_C8_C11"] == {"audited": 37, "total_688": 47}
    assert ra["C3"] == {"audited": 3, "total_688": 3}
    assert ra["C4"] == {"audited": 13, "total_688": 17}
    assert ra["C8"] == {"audited": 13, "total_688": 14}
    assert ra["C11"] == {"audited": 11, "total_688": 16}
    c3s = m["fulltext_validation"]["c3_subclassification"]
    assert c3s["c3a_direct_calibration"]["total"] == 3
    assert c3s["c3b_proper_score_or_ranking"]["total"] == 3
    assert c3s["n_modeling_ab_c2_pos_total"] == 12
    assert c3s["n_modeling_ab_c2_pos_ab_c3_neg"] == 9
    assert c3s["hidden_c3a_in_9_modeling_ab_c2_pos_ab_c3_neg_pdfs"] == 0
    assert abs(c3s["p_upper_95_0_of_9_pct"] - 28.31) < 0.05
    # Verify per-stratum confusion CSV sums to 111 per indicator and matches Stratum B hidden counts
    with (ROOT / "data" / "fulltext_confusion_by_stratum.csv").open("r", encoding="utf-8") as f:
        cf = list(csv.DictReader(f))
    for i in range(1, 12):
        ck = f"C{i}"
        sub = [r for r in cf if r["code"] == ck and r["stratum"] != "ALL_111"]
        assert len(sub) == 4
        assert sum(int(r["TP"]) + int(r["FP"]) + int(r["FN"]) + int(r["TN"]) for r in sub) == 111
    b_fn = {r["code"]: int(r["FN"]) for r in cf if r["stratum"] == "B"}
    assert b_fn["C2"] == 1 and b_fn["C6"] == 1 and b_fn["C9"] == 4 and b_fn["C10"] == 1
    import json
    for r in ft:
        ev = json.loads(r["ft_evidence_json"])
        for i in range(1, 12):
            ck = f"C{i}"
            if int(r[f"ft_{ck}"]) == 1:
                assert str(ev.get(ck, "")).strip(), f"Missing quote for {r['sample_id']} {ck}"
