"""
The weight-sensitivity sweep reports the rules behind sensitive_candidates, so
the detail panel can judge cells outside the checked top-N window the same way
(it must not call a cell "Stable" that was never checked).
"""

from app.services import sensitivity_service

HIGH = {"hugo": "G1", "ensembl_id": "ENSG_G1", "direction": "high", "weight": 1.0}


def test_sensitivity_reports_its_rules(fake_data):
    values = {"A": 100.0, "B": 50.0, "C": 10.0, "D": 2.0}
    fake_data["by_gene"]["ENSG_G1"] = {"fact_expression_depmap": values, "fact_expression_hpa": values}
    report = sensitivity_service.compute_sensitivity([HIGH], {"top_n": 10})
    assert report["min_rank_change"] == sensitivity_service.SENSITIVE_MIN_RANK_CHANGE
    assert report["max_default_rank"] == sensitivity_service.SENSITIVE_MAX_DEFAULT_RANK
    assert report["default_setting"] in report["rankings_per_setting"]
