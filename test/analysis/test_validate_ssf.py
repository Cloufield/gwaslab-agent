"""
Test suite for SSF validator.
"""
import os
import sys
import tempfile
import pandas as pd
import numpy as np
from pathlib import Path
import pytest

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parents[2] / "src"))

from gwaslab.extension.gwas_sumstats_tools.validate_ssf import validate_ssf_file
from gwaslab.common.log import Log


def create_test_ssf_file(
    data: pd.DataFrame,
    filename: Path,
    compress: bool = False
) -> Path:
    """Create a test SSF file."""
    if compress:
        output_file = filename.with_suffix('.tsv.gz')
        data.to_csv(output_file, sep='\t', index=False, compression='gzip')
    else:
        output_file = filename.with_suffix('.tsv')
        data.to_csv(output_file, sep='\t', index=False)
    return output_file





@pytest.mark.docs_case("gwaslab.extension.gwas_sumstats_tools.validate_ssf", "qc-stat-ssf")
def test_ssf_rejects_out_of_range_p_values_and_frequencies(tmp_path, docs_case):
    """The built-in GWAS-SSF file validator rejects out-of-range P and EAF."""
    columns = ["p_value", "effect_allele_frequency"]
    scenarios = [
        ("Valid file", ["qc-stat-ssf"], dict(zip(columns, (.1, .2))), {"Valid": True, "Invalid fields": []}),
        ("Out-of-range P", ["qc-stat-ssf"], dict(zip(columns, (1.5, .2))),
         {"Valid": False, "Invalid fields": ["p_value"]}),
        ("Out-of-range EAF", ["qc-stat-ssf"], dict(zip(columns, (.1, -.1))),
         {"Valid": False, "Invalid fields": ["effect_allele_frequency"]}),
    ]
    docs_case.describe_workflow({"Built-in validator": "GWAS-SSF", "Synthetic control rows": "One per autosome",
                                 "Minimum rows for this test": 22}, scenarios)
    table = pd.DataFrame({
        "chromosome": range(1, 23), "base_pair_location": 100, "effect_allele": "A", "other_allele": "G",
        "beta": .1, "standard_error": .02, "effect_allele_frequency": .2, "p_value": .1,
    })
    path = tmp_path / "example.tsv"
    observed = {}
    for label, _, change, _ in scenarios:
        data = table.copy()
        data.loc[0, columns] = [change[col] for col in columns]
        data.to_csv(path, sep="\t", index=False)
        valid, _, errors = validate_ssf_file(path, minimum_rows=22, sample_size=22)
        observed[label] = {"Valid": valid, "Invalid fields": [col for col in columns
                           if any(col in error for error in errors or [])]}
    docs_case.verify(observed)
