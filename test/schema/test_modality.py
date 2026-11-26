"""QTL tables (one molecular phenotype per row in TRAIT) keep their phenotypes apart (ARCHITECTURE goal 12)."""

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.signals import get_lead
from gwaslab_agent.qc.fix_sumstats import remove_dup


def _qtl():
    # the same two variants tested against two genes
    return pd.DataFrame({"SNPID": ["1:100:G:A", "1:200:T:C"] * 2, "CHR": [1, 1, 1, 1], "POS": [100, 200, 100, 200],
                         "EA": ["A", "C", "A", "C"], "NEA": ["G", "T", "G", "T"], "BETA": [0.1, 0.2, 0.3, 0.4],
                         "SE": [0.1] * 4, "P": [1e-10, 1e-9, 1e-12, 0.5],
                         "TRAIT": ["ENSG1", "ENSG1", "ENSG2", "ENSG2"]})


def test_remove_dup_keeps_one_record_per_variant_and_phenotype():
    out = remove_dup(_qtl(), mode="dm", log=Log(verbose=False))
    assert len(out) == 4
    gwas = _qtl().drop(columns="TRAIT")
    assert len(remove_dup(gwas, mode="dm", log=Log(verbose=False))) == 2


def test_leads_per_phenotype():
    leads = get_lead(_qtl(), window_kb=500, log=Log(verbose=False))
    assert sorted(zip(leads["TRAIT"], leads["POS"])) == [("ENSG1", 100), ("ENSG2", 100)]


def test_multi_refuses_tables_of_several_phenotypes():
    qtl = gl.Sumstats(_qtl(), fmt="gwaslab", study="eQTL", verbose=False)
    gwas = gl.Sumstats(_qtl().drop(columns="TRAIT").iloc[:2], fmt="gwaslab", study="GWAS", verbose=False)
    with pytest.raises(UsageError, match="several phenotypes"):
        gl.SumstatsMulti([qtl, gwas], verbose=False)
