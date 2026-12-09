"""
Unit tests for the low-expression mode (AZ priority 5), synthetic data.

"Classify first, then rank": every cell line gets an expression category from
raw TPM, and for a LOW gene the category decides the order before the score.
Thresholds (config): below detection < 0.1 TPM, off < 1 TPM, moderate > 3 TPM.
"""

import pandas as pd
import pytest
from pydantic import ValidationError

from app import config
from app.models import RankRequest
from app.services import data_service
from app.services.ranking_service import run_ranking

LOW = {"hugo": "G1", "ensembl_id": "ENSG_G1", "direction": "low", "weight": 1.0}
HIGH_G2 = {"hugo": "G2", "ensembl_id": "ENSG_G2", "direction": "high", "weight": 1.0}

# ach_id order is the OPPOSITE of the TPM order inside the off group, so a
# noise-driven order (D, C, B, A) and a tied order (A, B, C, D) look different.
DEPMAP = {
    "A": 0.9, "B": 0.6, "C": 0.06, "D": 0.0,   # off (below 1 TPM in both sources)
    "E": 2.0, "F": 1.2,                         # low measurable (1-3 TPM)
    "G": 50.0, "H": 10.0,                       # moderate (> 3 TPM)
}
HPA = {"A": 0.8, "B": 0.3, "C": 0.0, "D": 0.0, "E": 1.5, "F": 1.0, "G": 40.0, "H": 8.0}


def _order(results):
    return [r["ach_id"] for r in results]


@pytest.fixture
def low_data(fake_data):
    fake_data["expression"] = {"fact_expression_depmap": dict(DEPMAP), "fact_expression_hpa": dict(HPA)}
    return fake_data


# ── Categories ───────────────────────────────────────────────

def test_thresholds_are_the_agreed_values():
    assert config.EXPR_OFF_TPM == 1.0
    assert config.EXPR_MODERATE_TPM == 3.0
    assert config.EXPR_DETECTION_TPM == {"depmap": 0.1, "hpa": 0.1}


def test_classify_expression_bands(low_data):
    cats = data_service.classify_expression(data_service.get_rna_consensus("ENSG_G1", ["depmap", "hpa"]))
    assert cats["category"].to_dict() == {
        "A": "negligible", "B": "negligible", "C": "below_detection", "D": "below_detection",
        "E": "low_measurable", "F": "low_measurable", "G": "moderate", "H": "moderate",
    }
    assert cats.loc["A", "tpm"] == pytest.approx(0.85)
    assert cats.loc["A", "tpm_depmap"] == 0.9 and cats.loc["A", "tpm_hpa"] == 0.8


def test_category_uses_the_highest_source(fake_data):
    # Off only when EVERY source agrees. X: DepMap says off, HPA says expressed
    # -> low measurable, flagged. Y: DepMap 1.17 vs HPA 11.5 (BT549 CDH1) ->
    # moderate; both say expressed, so it is not an off/on disagreement.
    fake_data["expression"] = {
        "fact_expression_depmap": {"X": 0.5, "Y": 1.17, "Z": 20.0},
        "fact_expression_hpa": {"X": 2.0, "Y": 11.5, "Z": 30.0},
    }
    cats = data_service.classify_expression(data_service.get_rna_consensus("ENSG_G1", ["depmap", "hpa"]))
    assert cats.loc["X", "category"] == "low_measurable"
    assert cats.loc["Y", "category"] == "moderate"
    assert cats["sources_disagree"].astype(bool).to_dict() == {"X": True, "Y": False, "Z": False}


def test_one_source_only_is_classified_on_that_source(low_data):
    low_data["expression"]["fact_expression_hpa"].pop("E")
    cats = data_service.classify_expression(data_service.get_rna_consensus("ENSG_G1", ["depmap", "hpa"]))
    assert cats.loc["E", "category"] == "low_measurable"
    assert cats.loc["E", "tpm"] == 2.0
    assert pd.isna(cats.loc["E", "tpm_hpa"])


# ── Single LOW gene: the three modes ─────────────────────────

def test_off_mode_puts_off_lines_first_and_ties_them(low_data):
    # Off lines tie on RNA, so they follow the ach_id tie rule, not TPM noise.
    assert _order(run_ranking([LOW], low_expression_mode="off")) == ["A", "B", "C", "D", "F", "E", "H", "G"]


def test_off_mode_is_the_default(low_data):
    assert _order(run_ranking([LOW])) == _order(run_ranking([LOW], low_expression_mode="off"))
    assert RankRequest(genes=[{"hugo": "EGFR"}]).low_expression_mode == "off"


def test_noise_below_1_tpm_does_not_change_the_order(low_data):
    first = _order(run_ranking([LOW]))
    # Shuffle the TPM values inside the off group: the order must not change.
    low_data["expression"]["fact_expression_depmap"].update({"A": 0.0, "B": 0.06, "C": 0.9, "D": 0.6})
    low_data["expression"]["fact_expression_hpa"].update({"A": 0.0, "B": 0.0, "C": 0.8, "D": 0.3})
    assert _order(run_ranking([LOW])) == first


def test_measurable_mode_ranks_1_to_3_tpm_first_and_off_last(low_data):
    assert _order(run_ranking([LOW], low_expression_mode="measurable")) == ["F", "E", "H", "G", "A", "B", "C", "D"]


def test_measurable_mode_puts_source_disagreement_after_agreement(low_data):
    # X: DepMap 1.5 but HPA 0 -> low measurable, but the sources disagree, so it
    # comes after E and F even though its consensus score is the lowest.
    low_data["expression"]["fact_expression_depmap"]["X"] = 1.5
    low_data["expression"]["fact_expression_hpa"]["X"] = 0.0
    order = _order(run_ranking([LOW], low_expression_mode="measurable"))
    assert order[:3] == ["F", "E", "X"]
    # In "off" mode X is simply low measurable (tier after the off lines).
    # (only the tier is checked; the order of near-equal 1-2 TPM lines inside it is noise
    # in this 9-line fixture, where the median itself falls on one of the lines)
    assert set(_order(run_ranking([LOW]))[4:7]) == {"X", "F", "E"}


def test_score_mode_keeps_the_old_order(low_data):
    # Legacy: plain ascending score, so noise below 1 TPM decides the order.
    assert _order(run_ranking([LOW], low_expression_mode="score")) == ["D", "C", "B", "A", "F", "E", "H", "G"]


def test_protein_still_orders_lines_inside_the_off_group(low_data):
    low_data["protein"] = {"A": 9.0, "B": 5.0, "C": 3.0, "D": 1.0, "E": 2.0, "F": 2.0, "G": 8.0, "H": 6.0}
    assert _order(run_ranking([LOW]))[:4] == ["D", "C", "B", "A"]


def test_cell_line_without_rna_comes_last(low_data):
    low_data["protein"] = {"P": 0.0, "A": 1.0, "G": 5.0}   # P has protein but no RNA
    results = run_ranking([LOW], top_n=50)
    assert _order(results)[-1] == "P"
    assert results[-1]["expression"]["G1"]["category"] == "missing"


def test_post_filter_resort_keeps_the_tiers(low_data):
    # core_only triggers the post-filter re-sort; the tiers must survive it.
    assert _order(run_ranking([LOW], core_only=True)) == ["A", "B", "C", "D", "F", "E", "H", "G"]


def test_q6_boost_keeps_the_tiers(low_data, monkeypatch):
    # Q6 inflates low scores of non-matching lines; it must not lift a
    # measurable line above an off line.
    from app.services import q6_lineage_scorer

    monkeypatch.setattr(data_service, "get_full_dim", lambda: pd.DataFrame())
    monkeypatch.setattr(
        q6_lineage_scorer, "compute_q6_score",
        lambda *a, **k: pd.DataFrame({
            "ach_id": list(DEPMAP),
            "q6_score": [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            "match_level": ["none"] * 4 + ["same_lineage"] * 4,
        }),
    )
    order = _order(run_ranking([LOW], target_lineage="Breast", q6_boost_enabled=True))
    assert set(order[:4]) == {"A", "B", "C", "D"}


# ── HIGH genes are not changed ───────────────────────────────

@pytest.mark.parametrize("mode", ["off", "measurable", "score"])
def test_high_gene_order_does_not_depend_on_the_mode(low_data, mode):
    high = {**LOW, "direction": "high"}
    assert _order(run_ranking([high], low_expression_mode=mode)) == ["G", "H", "E", "F", "A", "B", "C", "D"]


# ── Several genes (geometric mean) ───────────────────────────

def _multi(low_data, mode):
    flat = {k: 5.0 for k in DEPMAP}    # G2 is the same for every line: only G1 decides
    low_data["by_gene"]["ENSG_G2"] = {"fact_expression_depmap": flat, "fact_expression_hpa": flat}
    return _order(run_ranking([LOW, HIGH_G2], low_expression_mode=mode))


def test_multi_gene_off_mode_gives_off_lines_full_desirability(low_data):
    assert _multi(low_data, "off")[:4] == ["A", "B", "C", "D"]


def test_multi_gene_measurable_mode_treats_off_as_a_failed_gene(low_data):
    assert _multi(low_data, "measurable")[-4:] == ["A", "B", "C", "D"]


# ── What the API returns ─────────────────────────────────────

def test_results_show_tpm_and_category(low_data):
    by_id = {r["ach_id"]: r for r in run_ranking([LOW])}
    info = dict(by_id["C"]["expression"]["G1"])
    assert isinstance(info.pop("rna_value"), float)      # the RNA z of the chosen method, checked in test_ranking.py
    assert isinstance(info.pop("percentile"), float)     # AZ: percentile among the lines with RNA data ...
    assert info.pop("level") in ("high", "mid", "low")   # ... and high (> 75th) / low (< 25th) / mid
    assert info == {
        "category": "below_detection",
        "tpm": 0.03,
        "tpm_by_source": {"depmap": 0.06, "hpa": 0.0},
        "sources_disagree": False,
    }
    assert by_id["G"]["expression"]["G1"]["category"] == "moderate"
    assert "_tier" not in by_id["G"]


def test_disagreement_is_flagged(fake_data):
    fake_data["expression"] = {
        "fact_expression_depmap": {"X": 0.5, "Y": 20.0, "Z": 0.1},
        "fact_expression_hpa": {"X": 2.5, "Y": 30.0, "Z": 0.2},
    }
    by_id = {r["ach_id"]: r for r in run_ranking([LOW])}
    def disagree(row):   # DepMap is almost all below 1 TPM in this fixture, so a MAD=0 note may also appear
        return [f for f in (row["score_flags"] or []) if f.startswith("Sources disagree")]
    assert disagree(by_id["X"]) == ["Sources disagree on expressed vs off (DepMap 0.5, HPA 2.5 TPM)"]
    assert disagree(by_id["Y"]) == []


def test_unknown_mode_is_rejected(low_data):
    with pytest.raises(ValidationError):
        RankRequest(genes=[{"hugo": "EGFR"}], low_expression_mode="lowest")
    with pytest.raises(ValueError):
        run_ranking([LOW], low_expression_mode="lowest")


# ── Note when a LOW gene does not separate the lines shown ───

def _flat_high_g2(low_data):
    flat = {k: 5.0 for k in DEPMAP}
    low_data["by_gene"]["ENSG_G2"] = {"fact_expression_depmap": flat, "fact_expression_hpa": flat}


def test_note_when_low_gene_is_off_in_every_line_shown(low_data):
    _flat_high_g2(low_data)
    notes = []
    results = run_ranking([HIGH_G2, LOW], top_n=4, notes_out=notes)
    assert all(r["expression"]["G1"]["category"] in data_service.OFF_CATEGORIES for r in results)
    assert notes == [
        "G1 (LOW) is below 1 TPM in all 4 cell lines shown, so it does not separate them. "
        "None of the 4 cell lines that express G1 (1 TPM or more) would have been in this list "
        "without it, so there was nothing for G1 (LOW) to remove."
    ]


def test_no_note_when_low_gene_pushed_expressing_lines_out(low_data):
    # Without G1, G and H (which express G1) would top the list. G1 LOW pushes
    # them out, so its effect is visible and no note is needed even though every
    # line shown is off for G1.
    # H's G2 is only a little above A-D: on the raw TPM scale H (10 TPM of G1) still
    # gets a G1 LOW desirability of ~0.6 (G at 50 TPM sets the scale), so with a much
    # higher G2 (e.g. 90) the geometric mean rightly lets H back into the top 4.
    g2 = {"A": 50.0, "B": 50.0, "C": 50.0, "D": 50.0, "E": 10.0, "F": 10.0, "G": 100.0, "H": 60.0}
    low_data["by_gene"]["ENSG_G2"] = {"fact_expression_depmap": g2, "fact_expression_hpa": g2}
    notes = []
    results = run_ranking([HIGH_G2, LOW], top_n=4, notes_out=notes)
    assert {r["ach_id"] for r in results} == {"A", "B", "C", "D"}
    assert notes == []


def test_no_note_when_low_gene_separates_the_lines_shown(low_data):
    _flat_high_g2(low_data)
    notes = []
    run_ranking([HIGH_G2, LOW], top_n=6, notes_out=notes)   # top 6 includes F and E (1-3 TPM)
    assert notes == []


@pytest.mark.parametrize("genes, mode", [
    ([LOW], "off"),                    # single gene: the off group is the answer itself
    ([HIGH_G2, LOW], "measurable"),    # other modes rank by TPM above 1, not "off"
    ([HIGH_G2, LOW], "score"),
])
def test_no_note_outside_multi_gene_off_mode(low_data, genes, mode):
    _flat_high_g2(low_data)
    notes = []
    run_ranking(genes, top_n=4, low_expression_mode=mode, notes_out=notes)
    assert notes == []


# ── Several genes: the LOW gene's category comes first too ───

# G2 (HIGH) is strongest exactly where G1 (LOW) is expressed, so without tiers
# the geometric mean can keep a line that expresses the LOW gene near the top.
G2_FAVOURS_EXPRESSING = {"A": 20.0, "B": 20.0, "C": 20.0, "D": 20.0,
                         "E": 900.0, "F": 900.0, "G": 1000.0, "H": 1000.0}
G3 = {"hugo": "G3", "ensembl_id": "ENSG_G3", "direction": "low", "weight": 1.0}


def _set_g2(low_data, values):
    low_data["by_gene"]["ENSG_G2"] = {"fact_expression_depmap": dict(values), "fact_expression_hpa": dict(values)}


def test_multi_gene_off_lines_come_before_lines_that_express_the_low_gene(low_data):
    # "ERBB2 high + ESR1 low": however strong the HIGH gene is, a line that
    # expresses the LOW gene (>= 1 TPM) comes after every line where it is off.
    _set_g2(low_data, G2_FAVOURS_EXPRESSING)
    order = _order(run_ranking([HIGH_G2, LOW], top_n=10))
    assert set(order[:4]) == {"A", "B", "C", "D"}          # off for G1
    assert set(order[4:6]) == {"E", "F"}                   # 1-3 TPM
    assert set(order[6:]) == {"G", "H"}                    # > 3 TPM


def test_multi_gene_score_mode_keeps_the_old_mild_penalty(low_data):
    # Legacy mode has no tiers: the strong HIGH gene can outweigh the LOW gene.
    _set_g2(low_data, G2_FAVOURS_EXPRESSING)
    order = _order(run_ranking([HIGH_G2, LOW], top_n=10, low_expression_mode="score"))
    assert set(order[:4]) != {"A", "B", "C", "D"}


def test_multi_gene_measurable_mode_puts_1_to_3_tpm_first(low_data):
    _set_g2(low_data, G2_FAVOURS_EXPRESSING)
    order = _order(run_ranking([HIGH_G2, LOW], top_n=10, low_expression_mode="measurable"))
    assert set(order[:2]) == {"E", "F"}
    assert set(order[-4:]) == {"A", "B", "C", "D"}


def test_two_low_genes_use_the_worst_tier(low_data):
    # G1 and G3 both LOW. A is off for G1 but expressed (moderate) for G3, so it
    # must come after lines that are off for both, even with the best G2 score.
    _set_g2(low_data, {**{k: 20.0 for k in DEPMAP}, "A": 1000.0})
    g3 = {k: 0.0 for k in DEPMAP}
    g3["A"] = 50.0
    low_data["by_gene"]["ENSG_G3"] = {"fact_expression_depmap": g3, "fact_expression_hpa": g3}
    order = _order(run_ranking([HIGH_G2, LOW, G3], top_n=10))
    assert set(order[:3]) == {"B", "C", "D"}                # off for G1 and G3
    assert order.index("A") > order.index("D")


def test_high_only_multi_gene_search_has_no_tiers(low_data):
    # No LOW gene: the order is the plain geometric mean, as before.
    _set_g2(low_data, G2_FAVOURS_EXPRESSING)
    high_g1 = {**LOW, "direction": "high"}
    order = _order(run_ranking([HIGH_G2, high_g1], top_n=10))
    assert order[:2] == ["G", "H"]
