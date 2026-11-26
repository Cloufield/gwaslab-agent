"""check_cis, check_novel_set and annotate_genes on hand-made tables."""

import pandas as pd

from gwaslab_agent.common.log import Log


def test_check_cis_accepts_text_chromosomes():
    """CHR "X", "chr1" in the known table and the sumstats are compared as chromosome numbers."""
    from gwaslab_agent.ops.signals import check_cis

    variants = pd.DataFrame({"SNPID": ["a", "b", "c"], "CHR": ["chrX", "1", "1"],
                             "POS": [1500, 1_500_000, 1], "GENE": ["GX", "G1", "G1"]})
    known = pd.DataFrame({"GENE": ["GX", "G1"], "CHR": ["X", "chr1"], "START": [1000, 1000],
                          "END": [2000, 999_000]})
    out = check_cis(variants, known=known, group_key="GENE", log=Log(verbose=False))
    assert out["CIS/TRANS"].tolist() == ["Cis", "Trans", "Cis"]
    assert out["REF_CHR"].tolist() == [23, 1, 1]


def test_check_cis_reads_text_chromosomes_from_file(tmp_path):
    from gwaslab_agent.ops.signals import check_cis

    path = tmp_path / "known.tsv"
    path.write_text("GENE CHR START END\nGX X 1000 2000\n")
    variants = pd.DataFrame({"SNPID": ["a"], "CHR": [23], "POS": [2500], "GENE": ["GX"]})
    out = check_cis(variants, known=path, group_key="GENE", window_kb=1, log=Log(verbose=False))
    assert out["CIS/TRANS"].tolist() == ["Cis"]


def test_check_novel_set_matches_integer_group_keys():
    """Integer group keys in the sumstats match the same keys in the known table."""
    from gwaslab_agent.ops.signals import check_novel_set

    variants = pd.DataFrame({"SNPID": ["v1", "v2"], "T": [1, 2], "SNPSET": [7, 7]})
    known = pd.DataFrame({"SNPID": ["v1", "v2"], "T": ["1", 3], "SNPSET": [3, 4]})
    out = check_novel_set(variants, known=known, group_key="T", log=Log(verbose=False))
    assert out["T"].tolist() == [1, 2]
    assert out["KNOWN_SET"].tolist()[0] == "3"
    assert pd.isna(out["KNOWN_SET"].iloc[1])
    assert out["KNOWN_SET_SIZE"].tolist() == [1, 0]


def test_annotate_genes_skips_rows_without_coordinates(tmp_path):
    """Rows without CHR or POS keep the no-gene sentinel; distances are signed in genomic order."""
    from gwaslab_agent.ops.signals import annotate_genes

    gtf = tmp_path / "t.gtf"
    gtf.write_text(
        '1\tsrc\tgene\t1000\t2000\t.\t+\t.\tgene_id "G2"; gene_name "G2A"; gene_biotype "protein_coding";\n'
        '1\tsrc\tgene\t5000\t6000\t.\t-\t.\tgene_id "G3"; gene_name "G3B"; gene_biotype "protein_coding";\n'
    )
    variants = pd.DataFrame({"SNPID": list("abcdef"),
                             "CHR": pd.array([1, None, 1, 1, 1, 2], dtype="Int64"),
                             "POS": pd.array([1500, 1500, None, 500, 7000, 100], dtype="Int64")})
    out = annotate_genes(variants, build="19", gtf_path=gtf, log=Log(verbose=False))
    assert out["GENE"].tolist() == ["G2A", "Unknown", "Unknown", "G2A", "G3B", "Unknown"]
    assert out["LOCATION"].tolist() == [0, 1_000_000, 1_000_000, -500, 1000, 1_000_000]
    empty = annotate_genes(variants.iloc[0:0], build="19", gtf_path=gtf, log=Log(verbose=False))
    assert str(empty["LOCATION"].dtype) == "int64" and len(empty) == 0
