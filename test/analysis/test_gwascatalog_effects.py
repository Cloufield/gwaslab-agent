"""Catalog confidence interval and effect-scale parsing safeguards."""

import pandas as pd

from gwaslab_agent.analysis.gwascatalog_effects import parse_catalog_effects


def test_effect_parser_requires_a_point_estimate_on_the_same_scale_as_its_interval():
    parsed = parse_catalog_effects(pd.DataFrame([
        {"beta": 0.3, "ci_lower": 0.1, "ci_upper": 0.5},
        {"beta": "95% CI [0.037-0.058]", "ci_lower": 0.037, "ci_upper": 0.058},
        {"beta": "0.047695 unit decrease", "ci_lower": 0.037, "ci_upper": 0.058},
        {"beta": "0.2 cm increase", "or_value": "1.05", "ci_lower": 0.1, "ci_upper": 1.5},
        {"or_value": "1.2", "or_per_copy_num": 1.4, "ci_lower": 1.1, "ci_upper": 1.5},
        {"beta": "-0.2 cm increase", "ci_lower": 0.1, "ci_upper": 0.3},
        {"beta": "0.2 cm increase", "ci_lower": 0.3, "ci_upper": 0.1},
    ]))
    assert parsed.loc[0, ["BETA", "BETA_95L", "BETA_95U"]].tolist() == [0.3, 0.1, 0.5]
    assert pd.isna(parsed.loc[0, "BETA_UNIT"])
    assert pd.isna(parsed.loc[1, "BETA"])
    assert parsed.loc[2, "CI_LOWER"] == 0.037
    assert parsed.loc[2, "BETA"] == -0.047695
    assert parsed.loc[3, ["BETA", "OR"]].tolist() == [0.2, 1.05]
    assert pd.isna(parsed.loc[4, "OR"])
    assert pd.isna(parsed.loc[5, "BETA"])
    assert parsed.loc[1:, ["BETA_95L", "BETA_95U", "OR_95L", "OR_95U"]].isna().all().all()
