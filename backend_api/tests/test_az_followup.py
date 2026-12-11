"""
AZ feedback follow-up (Dec 2026), synthetic data:

- the mutation / fusion hard filter works for every gene in the panel
  (a cell line counts as mutated / fused when ANY searched gene is);
- HIGH / LOW by percentile: over the 75th percentile is high, below the 25th is low.
"""

import random

import pandas as pd
import pytest

from app.services import data_service
from app.services.data_service import percentile_level
from app.services.ranking_service import run_ranking

HIGH = {"hugo": "G1", "ensembl_id": "ENSG_G1", "direction": "high", "weight": 1.0}
HIGH2 = {"hugo": "G2", "ensembl_id": "ENSG_G2", "direction": "high", "weight": 1.0}


def test_rank_request_allows_at_most_four_genes():
    from pydantic import ValidationError

    from app.models import MAX_GENES, RankRequest

    assert MAX_GENES == 4
    four = RankRequest(genes=[{"hugo": g} for g in ["A", "B", "C", "D"]])
    assert len(four.genes) == 4
    with pytest.raises(ValidationError):
        RankRequest(genes=[{"hugo": g} for g in ["A", "B", "C", "D", "E"]])


def _order(results):
    return [r["ach_id"] for r in results]


@pytest.fixture
def variants(monkeypatch, fake_data):
    """Mutated / fused cell lines per gene; edit the dicts in a test."""
    state = {
        "mutated": {"ENSG_G1": {"A"}, "ENSG_G2": {"B"}},
        "fused": {"G1": {"C"}, "G2": set()},
    }
    monkeypatch.setattr(data_service, "get_mutated_cell_lines", lambda ensg: set(state["mutated"].get(ensg, ())))
    monkeypatch.setattr(data_service, "get_fused_cell_lines", lambda hugo: set(state["fused"].get(hugo, ())))
    # only used to list the mutations of the lines kept in include mode
    monkeypatch.setattr(data_service, "get_mutations_for_gene", lambda ensg: [])
    monkeypatch.setattr(data_service, "get_fusions_for_gene", lambda hugo: [])
    return state


# ── Mutation / fusion filter for a panel ─────────────────────

def test_mutation_include_keeps_lines_mutated_in_any_panel_gene(variants):
    results = run_ranking([HIGH, HIGH2], mutation_mode="include", top_n=50)
    assert set(_order(results)) == {"A", "B"}          # A mutated in G1, B in G2


def test_mutation_exclude_drops_lines_mutated_in_any_panel_gene(variants):
    # A is mutated in G1 only; it must not come back through G2.
    results = run_ranking([HIGH, HIGH2], mutation_mode="exclude", top_n=50)
    assert set(_order(results)) == {"C", "D"}


def test_mutation_filter_with_one_gene_is_unchanged(variants):
    assert set(_order(run_ranking([HIGH], mutation_mode="include", top_n=50))) == {"A"}
    assert set(_order(run_ranking([HIGH], mutation_mode="exclude", top_n=50))) == {"B", "C", "D"}


def test_mutation_filter_does_not_change_the_scores_of_the_lines_kept(variants):
    # The filter only removes lines; it must not re-score the others.
    everything = {r["ach_id"]: r["score"] for r in run_ranking([HIGH, HIGH2], top_n=50)}
    kept = {r["ach_id"]: r["score"] for r in run_ranking([HIGH, HIGH2], mutation_mode="include", top_n=50)}
    assert kept == {a: everything[a] for a in kept}


def test_fusion_filter_works_for_a_panel(variants):
    assert set(_order(run_ranking([HIGH, HIGH2], fusion_mode="include", top_n=50))) == {"C"}   # fused in G1
    assert set(_order(run_ranking([HIGH, HIGH2], fusion_mode="exclude", top_n=50))) == {"A", "B", "D"}


def test_mutation_and_fusion_filters_are_combined(variants):
    # mutated in some gene AND fused in some gene: A, B vs C do not overlap
    assert run_ranking([HIGH, HIGH2], mutation_mode="include", fusion_mode="include", top_n=50) == []
    variants["fused"]["G2"] = {"A"}
    assert set(_order(run_ranking([HIGH, HIGH2], mutation_mode="include", fusion_mode="include", top_n=50))) == {"A"}


def test_ignore_does_not_look_up_mutations(monkeypatch, fake_data):
    def boom(*args):
        raise AssertionError("mutations should not be queried when the filter is off")

    monkeypatch.setattr(data_service, "get_mutated_cell_lines", boom)
    monkeypatch.setattr(data_service, "get_fused_cell_lines", boom)
    assert len(run_ranking([HIGH, HIGH2], top_n=50)) == 4


# ── High / low by percentile ─────────────────────────────────

@pytest.mark.parametrize("pct, level", [
    (98.6, "high"), (75.1, "high"), (75.0, "mid"), (50.0, "mid"), (25.0, "mid"),
    (24.9, "low"), (0.1, "low"), (None, None), (float("nan"), None),
])
def test_percentile_level_uses_the_75th_and_25th(pct, level):
    assert percentile_level(pct) == level


# ── Several genes: data for every gene (AZ item 13) ──────────

def _set(fake_data, ensg, values):
    fake_data["by_gene"][ensg] = {"fact_expression_depmap": dict(values), "fact_expression_hpa": dict(values)}


def _protein_per_gene(monkeypatch, by_ensg):
    def get_protein_for_gene(ensg):
        values = by_ensg.get(ensg, {})
        return pd.DataFrame({"ach_id": list(values), "protein_intensity": list(values.values())})

    monkeypatch.setattr(data_service, "get_protein_for_gene", get_protein_for_gene)


def test_protein_only_line_for_one_gene_is_not_ranked_for_two_genes(monkeypatch, fake_data):
    # ERBB2 + TAL1 case: E has protein for G1 only (no G1 RNA, nothing for G2).
    # It used to be scored on that one protein value alone and rank near the top.
    _set(fake_data, "ENSG_G1", {"A": 100.0, "B": 50.0, "C": 10.0})
    _set(fake_data, "ENSG_G2", {"A": 100.0, "B": 50.0, "C": 10.0})
    _protein_per_gene(monkeypatch, {"ENSG_G1": {"A": 1.0, "B": 2.0, "C": 3.0, "E": 99.0}})

    assert "E" in _order(run_ranking([HIGH], top_n=50))                  # one gene: E still ranks
    for w_rna, w_protein in [(0.7, 0.3), (0.5, 0.5), (0.2, 0.8)]:
        results = run_ranking([HIGH, HIGH2], w_rna=w_rna, w_protein=w_protein, top_n=50)
        assert set(_order(results)) == {"A", "B", "C"}


def test_line_with_data_for_one_gene_only_is_left_out(fake_data):
    _set(fake_data, "ENSG_G1", {"A": 100.0, "B": 50.0, "C": 10.0, "D": 5.0})
    _set(fake_data, "ENSG_G2", {"A": 100.0, "B": 50.0, "C": 10.0})        # no G2 data for D
    assert set(_order(run_ranking([HIGH, HIGH2], top_n=50))) == {"A", "B", "C"}


def test_gene_without_any_data_is_still_skipped_for_every_line(fake_data):
    # Nothing can be compared for G2, so it is skipped as before (not "everything is left out")
    fake_data["by_gene"]["ENSG_G2"] = {}
    results = run_ranking([HIGH, HIGH2], top_n=50)
    assert set(_order(results)) == {"A", "B", "C", "D"}
    assert all("No data for G2, skipped" in (r["score_flags"] or []) for r in results)


def test_no_line_with_data_for_all_genes_gives_a_note(fake_data):
    _set(fake_data, "ENSG_G1", {"A": 100.0, "B": 50.0})
    _set(fake_data, "ENSG_G2", {"C": 100.0, "D": 50.0})
    notes = []
    assert run_ranking([HIGH, HIGH2], top_n=50, notes_out=notes) == []
    assert notes == ["No cell line has data (RNA or protein) for all of the searched genes: G1, G2."]


def test_single_gene_search_is_not_affected_by_the_every_gene_rule(fake_data):
    _set(fake_data, "ENSG_G1", {"A": 100.0, "B": 50.0, "C": 10.0, "D": 5.0})
    assert set(_order(run_ranking([HIGH], top_n=50))) == {"A", "B", "C", "D"}


def test_require_protein_needs_protein_for_every_gene(monkeypatch, fake_data):
    # A and B have protein for both genes, C for G1 only, D for none.
    # "RNA+Protein | RNA only" (C) used to pass because one gene had protein.
    _protein_per_gene(monkeypatch, {
        "ENSG_G1": {"A": 1.0, "B": 2.0, "C": 3.0},
        "ENSG_G2": {"A": 1.0, "B": 2.0},
    })
    results = run_ranking([HIGH, HIGH2], require_protein=True, top_n=50)
    assert set(_order(results)) == {"A", "B"}
    assert all(r["scenario"] == "RNA+Protein | RNA+Protein" for r in results)
    assert set(_order(run_ranking([HIGH, HIGH2], top_n=50))) == {"A", "B", "C", "D"}   # off: unchanged
    assert set(_order(run_ranking([HIGH], require_protein=True, top_n=50))) == {"A", "B", "C"}


# ── Random panels keep the rules ─────────────────────────────

@pytest.mark.parametrize("seed", range(120))
def test_random_panels_keep_the_rules(monkeypatch, fake_data, seed):
    """Random searches (1-3 genes, random data, weights and filters): no crash, and
    every returned cell line obeys the mutation / fusion / require-protein /
    data-for-every-gene rules."""
    rnd = random.Random(seed)
    lines_all = list("ABCDEFGH")
    genes = [
        {"hugo": f"G{i}", "ensembl_id": f"ENSG_G{i}", "direction": rnd.choice(["high", "high", "low"]), "weight": 1.0}
        for i in range(1, rnd.choice([1, 2, 2, 3]) + 1)
    ]
    rna, prot = {}, {}
    for g in genes:
        ens = g["ensembl_id"]
        rna[ens] = {l: rnd.choice([0.0, 0.2, 0.9, 1.5, 3.0, 10.0, 50.0, 200.0]) for l in lines_all if rnd.random() < 0.7}
        fake_data["by_gene"][ens] = {
            "fact_expression_depmap": dict(rna[ens]),
            "fact_expression_hpa": {l: v * rnd.uniform(0.5, 1.5) for l, v in rna[ens].items()},
        }
        chosen = [l for l in lines_all if rnd.random() < 0.5]
        prot[ens] = {l: rnd.uniform(0, 10) for l in chosen} if len(chosen) >= 2 else {}   # 1 value cannot be scored
    _protein_per_gene(monkeypatch, prot)

    mut = {g["ensembl_id"]: {l for l in lines_all if rnd.random() < 0.25} for g in genes}
    fus = {g["hugo"]: {l for l in lines_all if rnd.random() < 0.2} for g in genes}
    monkeypatch.setattr(data_service, "get_mutated_cell_lines", lambda e: set(mut[e]))
    monkeypatch.setattr(data_service, "get_fused_cell_lines", lambda h: set(fus[h]))
    monkeypatch.setattr(data_service, "get_mutations_for_gene", lambda e: [])
    monkeypatch.setattr(data_service, "get_fusions_for_gene", lambda h: [])

    w_rna = rnd.choice([0.0, 0.3, 0.5, 0.7, 1.0])
    w_protein = round(1.0 - w_rna, 2) if rnd.random() < 0.7 else rnd.choice([0.0, 0.3, 1.0])
    if w_rna + w_protein <= 0:
        w_protein = 0.3
    kw = dict(
        w_rna=w_rna, w_protein=w_protein,
        mutation_mode=rnd.choice(["ignore", "include", "exclude"]),
        fusion_mode=rnd.choice(["ignore", "include", "exclude"]),
        require_protein=rnd.random() < 0.3,
        exclude_below_1_high=rnd.random() < 0.6,
        low_expression_mode=rnd.choice(["off", "measurable", "score"]),
        top_n=50,
    )
    results = run_ranking(genes, notes_out=[], **kw)

    assert [r["rank"] for r in results] == list(range(1, len(results) + 1))
    assert all(0.0 <= r["score"] <= 1.0 + 1e-9 for r in results)

    def usable(g):    # data that counts under the weights
        found = set()
        if kw["w_rna"] > 0:
            found |= set(rna[g["ensembl_id"]])
        if kw["w_protein"] > 0:
            found |= set(prot[g["ensembl_id"]])
        return found

    for r in results:
        a = r["ach_id"]
        mutated = any(a in mut[g["ensembl_id"]] for g in genes)
        fused = any(a in fus[g["hugo"]] for g in genes)
        assert {"include": mutated, "exclude": not mutated, "ignore": True}[kw["mutation_mode"]]
        assert {"include": fused, "exclude": not fused, "ignore": True}[kw["fusion_mode"]]
        if kw["require_protein"]:
            assert all("Protein" in part for part in r["scenario"].split(" | "))
        scored = [g for g in genes if g["hugo"] in r["expression"]]
        with_data = [g for g in scored if usable(g)]
        if len(with_data) > 1:
            assert all(a in usable(g) for g in with_data)


def test_mutation_filter_counts_a_gene_that_was_left_out_for_not_being_expressed(variants, fake_data):
    # G1 is below 1 TPM everywhere, so it is left out of the score, but a line
    # mutated in G1 still counts for the mutation filter (A is mutated in G1).
    _set(fake_data, "ENSG_G1", {"A": 0.0, "B": 0.3, "C": 0.9, "D": 0.1})
    _set(fake_data, "ENSG_G2", {"A": 100.0, "B": 50.0, "C": 10.0, "D": 5.0})
    assert set(_order(run_ranking([HIGH, HIGH2], mutation_mode="include", top_n=50))) == {"A", "B"}
