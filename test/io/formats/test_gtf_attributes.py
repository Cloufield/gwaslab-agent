"""GTF/GFF3 contigs, attributes, frame and derived-file paths."""

import gzip

import pandas as pd

from gwaslab_agent import io
from gwaslab_agent.io.formats.gtf import _derived_gtf_path, gtf_to_all_gene, read_gtf

GTF = (
    'chr1\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "D;E"; gene_biotype "protein_coding";\n'
    'KI270728.1\tsrc\tgene\t5\t50\t.\t-\t.\tgene_id "G2"; gene_name "K";\n'
    'chrM\tsrc\tCDS\t5\t50\t.\t-\t2\tgene_id "G3"; gene_name "M";\n'
)


def test_gtf_contigs_quotes_and_frame(tmp_path):
    path = tmp_path / "t.gtf"
    path.write_text(GTF)
    gtf = io.read_annotation(path)
    # Unnumbered contigs keep their label instead of becoming "nan"
    assert gtf["seqname"].tolist() == ["1", "KI270728.1", "MT"]
    # A ';' inside a quoted value does not end the attribute
    assert gtf["gene_name"].tolist() == ["D;E", "K", "M"]
    # '.' frame is missing, not 0
    assert gtf["frame"].isna().tolist() == [True, True, False]
    assert gtf["frame"].iloc[2] == 2
    assert read_gtf(str(path), chrom="KI270728.1")["gene_id"].tolist() == ["G2"]


def test_gff3_attributes_are_parsed(tmp_path):
    path = tmp_path / "t.gff"
    path.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=gene:G1;Name=ABC;biotype=protein_coding;note=a%3Bb\n"
        "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=transcript:T1;Parent=gene:G1;Name=ABC-201\n"
    )
    gff = io.read_annotation(path)
    assert gff["ID"].tolist() == ["gene:G1", "transcript:T1"]
    assert gff["note"].tolist()[0] == "a;b"
    assert gff["gene_id"].tolist()[0] == "G1" and pd.isna(gff["gene_id"].iloc[1])
    assert gff["gene_name"].tolist()[0] == "ABC" and pd.isna(gff["gene_name"].iloc[1])
    assert gff["gene_biotype"].tolist()[0] == "protein_coding"
    restricted = read_gtf(str(path), usecols=["seqname", "gene_id", "gene_name"], features={"gene"})
    assert restricted.values.tolist() == [["1", "G1", "ABC"]]


def test_derived_gtf_paths(tmp_path):
    assert _derived_gtf_path("/d/genes.gtf.gz", "all_genes") == "/d/genes.all_genes.gtf.gz"
    assert _derived_gtf_path("/d/genes.gtf", "protein_coding") == "/d/genes.protein_coding.gtf.gz"
    plain = tmp_path / "genes.gtf"
    plain.write_text(GTF)
    out = gtf_to_all_gene(str(plain))
    assert out == str(tmp_path / "genes.all_genes.gtf.gz")
    with gzip.open(out, "rt") as handle:
        assert len(handle.read().splitlines()) == 2
