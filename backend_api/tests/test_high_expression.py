"""
HIGH genes and cell lines below 1 TPM (AZ request), synthetic data.

- A HIGH gene that no cell line expresses (all below 1 TPM) cannot be ranked:
  it is left out of the score with a note; on its own there is nothing to rank.
- exclude_below_1_high hides cell lines below 1 TPM in ALL the searched HIGH
  genes (AZ: "if both genes are below 1"): a hard filter, always on in the
  website and the API default.
- One expressed line with no spread no longer ties with every other line: the
  z-score scale falls back to all cell lines (OR2Z1 / SHP77 case).
"""

import pytest

from app.models import RankRequest
from app.services.ranking_service import run_ranking

HIGH = {"hugo": "G1", "ensembl_id": "ENSG_G1", "direction": "high", "weight": 1.0}
HIGH2 = {"hugo": "G2", "ensembl_id": "ENSG_G2", "direction": "high", "weight": 1.0}
LOW2 = {"hugo": "G2", "ensembl_id": "ENSG_G2", "direction": "low", "weight": 1.0}


def _order(results):
    return [r["ach_id"] for r in results]


def _set(fake_data, ensg, values):
    fake_data["by_gene"][ensg] = {"fact_expression_depmap": dict(values), "fact_expression_hpa": dict(values)}


NOT_EXPRESSED = {"A": 0.0, "B": 0.3, "C": 0.9, "D": 0.1}          # every line below 1 TPM
EXPRESSED = {"A": 100.0, "B": 50.0, "C": 10.0, "D": 2.0}


# ── Not-expressed HIGH gene ──────────────────────────────────

def test_not_expressed_high_gene_alone_has_nothing_to_rank(fake_data):
    _set(fake_data, "ENSG_G1", NOT_EXPRESSED)
    notes = []
    assert run_ranking([HIGH], notes_out=notes) == []
    assert notes == ["G1 is not expressed in any cell line: all 4 cell lines are below 1 TPM, "
                     "so there is nothing to rank for G1 (HIGH)."]


def test_not_expressed_high_gene_is_left_out_of_a_multi_gene_score(fake_data):
    _set(fake_data, "ENSG_G1", NOT_EXPRESSED)
    _set(fake_data, "ENSG_G2", EXPRESSED)
    notes = []
    both = run_ranking([HIGH, HIGH2], notes_out=notes)
    alone = run_ranking([HIGH2])
    assert [(r["ach_id"], r["score"]) for r in both] == [(r["ach_id"], r["score"]) for r in alone]
    assert "G1" not in both[0]["expression"]
    assert notes[0].startswith("G1 (HIGH) is not expressed in any cell line") and notes[0].endswith("uses G2 only.")


def test_not_expressed_high_gene_still_ranks_on_protein_when_rna_weight_is_0(fake_data):
    # RNA 0% / Protein 100%: the RNA is not used, so a gene with no RNA above
    # 1 TPM is not left out; its protein ranks the cell lines.
    _set(fake_data, "ENSG_G1", NOT_EXPRESSED)
    fake_data["protein"] = {"A": 10.0, "B": 50.0, "C": 30.0}
    notes = []
    results = run_ranking([HIGH], w_rna=0.0, w_protein=1.0, notes_out=notes)
    assert _order(results) == ["B", "C", "A"]
    assert not any("not expressed" in n for n in notes)
    # With RNA in the score the gene is still left out (AZ request)
    assert run_ranking([HIGH], w_rna=0.7, w_protein=0.3) == []


def test_search_left_with_one_low_gene_is_scored_as_a_single_low_search(fake_data):
    # HIGH G1 (not expressed) + LOW G2 becomes "LOW G2" alone, including the
    # single-gene way a LOW score is used (not the inverted multi-gene score).
    _set(fake_data, "ENSG_G1", NOT_EXPRESSED)
    _set(fake_data, "ENSG_G2", EXPRESSED)
    assert _order(run_ranking([HIGH, LOW2])) == _order(run_ranking([LOW2])) == ["D", "C", "B", "A"]


def test_low_gene_that_nobody_expresses_still_ranks(fake_data):
    # For LOW, "off everywhere" is a valid answer: every line qualifies.
    _set(fake_data, "ENSG_G1", NOT_EXPRESSED)
    results = run_ranking([{**HIGH, "direction": "low"}])
    assert len(results) == 4


def test_gene_with_no_rna_data_is_not_called_not_expressed(fake_data):
    fake_data["by_gene"]["ENSG_G2"] = {}
    notes = []
    results = run_ranking([HIGH, HIGH2], notes_out=notes)
    assert results and not any("not expressed" in n for n in notes)
    assert all("No data for G2, skipped" in (r["score_flags"] or []) for r in results)


# ── Hide cell lines below 1 TPM for HIGH genes ───────────────

MIXED = {"A": 100.0, "B": 50.0, "C": 0.5, "D": 0.2}             # C and D below 1 TPM


def test_hide_below_1_removes_lines_below_1_tpm_for_a_high_gene(fake_data):
    _set(fake_data, "ENSG_G1", MIXED)
    notes = []
    assert _order(run_ranking([HIGH], exclude_below_1_high=True, notes_out=notes)) == ["A", "B"]
    assert notes == []                                  # the rule, so no note (AZ request)


def test_hide_below_1_is_on_by_default_in_the_api(fake_data):
    # Hard filter (AZ request): the API default hides them; run_ranking keeps
    # False as its own default, and false in the API still shows every line.
    _set(fake_data, "ENSG_G1", MIXED)
    assert RankRequest(genes=[{"hugo": "EGFR"}]).exclude_below_1_high is True
    assert _order(run_ranking([HIGH])) == ["A", "B", "C", "D"]


def test_hide_below_1_does_not_touch_low_genes(fake_data):
    # G1 HIGH (all expressed), G2 LOW with lines below 1 TPM: nothing hidden.
    _set(fake_data, "ENSG_G1", EXPRESSED)
    _set(fake_data, "ENSG_G2", MIXED)
    notes = []
    results = run_ranking([HIGH, LOW2], exclude_below_1_high=True, notes_out=notes)
    assert len(results) == 4
    assert notes == []


def test_hide_below_1_with_two_high_genes_only_when_both_are_below_1(fake_data):
    # AZ: "if both genes are below 1". C and D are below 1 TPM for G2 only:
    # they stay (G1 expresses them), their score is just lowered by G2.
    _set(fake_data, "ENSG_G1", EXPRESSED)
    _set(fake_data, "ENSG_G2", MIXED)
    notes = []
    results = run_ranking([HIGH, HIGH2], exclude_below_1_high=True, notes_out=notes)
    assert set(_order(results)) == {"A", "B", "C", "D"}
    assert notes == []


def test_hide_below_1_with_two_high_genes_drops_lines_below_1_in_both(fake_data):
    _set(fake_data, "ENSG_G1", MIXED)                             # C, D below 1 TPM for G1
    _set(fake_data, "ENSG_G2", MIXED)                             # and for G2
    notes = []
    assert set(_order(run_ranking([HIGH, HIGH2], exclude_below_1_high=True, notes_out=notes))) == {"A", "B"}
    assert notes == []


def test_hide_below_1_keeps_lines_without_rna_data(fake_data):
    # P has protein but no RNA: no data is not "below 1 TPM", so it stays.
    _set(fake_data, "ENSG_G1", MIXED)
    fake_data["protein"] = {"P": 5.0, "A": 1.0, "B": 2.0}
    assert "P" in _order(run_ranking([HIGH], exclude_below_1_high=True, top_n=50))


# ── One expressed line still ranks first ─────────────────────

@pytest.mark.parametrize("rna_method", ["robust_z", "standard_z", "log2_tpm"])
def test_single_expressed_line_ranks_first(fake_data, rna_method):
    # Like OR2Z1: only one cell line (SHP) is above 1 TPM. Its expressed
    # reference has no spread, so the scale falls back to all cell lines.
    values = {f"L{i:02d}": 0.0 for i in range(20)}
    values.update({"L03": 0.2, "L07": 0.1, "SHP": 3.0})
    _set(fake_data, "ENSG_G1", values)
    results = run_ranking([HIGH], rna_method=rna_method, top_n=50)
    assert results[0]["ach_id"] == "SHP"
    assert results[0]["score"] > results[1]["score"]
