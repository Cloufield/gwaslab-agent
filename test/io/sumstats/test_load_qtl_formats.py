"""QTL formats: study_type from the format, tissue as study metadata (V5_PLAN 8d "Modality")."""

import gzip

import pandas as pd

import gwaslab_agent as gl

ALL = ("variant\tr2\tpvalue\tmolecular_trait_object_id\tmolecular_trait_id\tmaf\tgene_id\tmedian_tpm\tbeta\tse\t"
       "an\tac\tma_samples\tchromosome\tposition\tref\talt\ttype\trsid\n"
       "chr1_1000_C_T\tNA\t1e-9\tENSG1\tENSG1\t0.2\tENSG1\t10\t0.5\t0.05\t200\t40\t35\t1\t1000\tC\tT\tSNP\trs1\n"
       "chr1_1000_C_T\tNA\t0.3\tENSG2\tENSG2\t0.2\tENSG2\t5\t0.1\t0.09\t200\t40\t35\t1\t1000\tC\tT\tSNP\trs1\n")


def test_eqtl_catalogue_all(tmp_path):
    path = tmp_path / "QTD000001.all.tsv.gz"
    with gzip.open(path, "wt") as f:
        f.write(ALL)
    s = gl.load(path, fmt="eqtl_catalogue", tissue="monocyte", verbose=False)
    assert {"TRAIT", "GENEID", "CHR", "POS", "EA", "NEA", "MAF", "P", "BETA", "SE", "rsID"} <= set(s.data.columns)
    assert s.data["TRAIT"].astype(str).tolist() == ["ENSG1", "ENSG2"]
    assert s.data["EA"].astype(str).tolist() == ["T", "T"]
    assert (s.study_type, s.tissue) == ("QTL", "monocyte")
    assert s.meta["gwaslab"]["tissue"] == "monocyte"


def test_study_type_from_format_or_argument():
    df = pd.DataFrame({"CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"], "P": [0.5]})
    s = gl.Sumstats(df, fmt="gwaslab", verbose=False)
    assert (s.study_type, s.tissue) == (None, None)
    assert gl.Sumstats(df, fmt="gwaslab", study_type="pQTL", verbose=False).study_type == "pQTL"


def test_tensorqtl_formats_are_qtl():
    from gwaslab_agent.sumstats.meta import format_study_type

    assert format_study_type("tensorqtl_cis_nominal") == "QTL"
    assert format_study_type("eqtl_catalogue_susie") == "QTL"
    assert format_study_type("gwaslab") is None
    assert format_study_type("no_such_format") is None


def test_multi_labels_use_tissue_when_traits_repeat():
    from gwaslab_agent.sumstats.multi import study_labels

    df = pd.DataFrame({"CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"], "P": [0.5]})
    a = gl.Sumstats(df, fmt="gwaslab", trait="ENSG1", tissue="liver", verbose=False)
    b = gl.Sumstats(df, fmt="gwaslab", trait="ENSG1", tissue="blood", verbose=False)
    assert study_labels([a, b]) == ["ENSG1_liver", "ENSG1_blood"]
    m = gl.SumstatsMulti([a, b], verbose=False)
    assert m.meta["gwaslab"]["tissues"] == ["liver", "blood"]
