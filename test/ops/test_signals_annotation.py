"""Correctness of classifications against supplied regions and variant sets."""

import pandas as pd
import pytest

from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.signals import check_cis, check_novel_set


@pytest.mark.docs_case("gwaslab_agent.ops.signals")
def test_classify_cis_trans_and_missing_reference(docs_case):
    """Both ends of the gene plus its flanking window are inclusive. A missing gene has its own label."""
    variants = pd.DataFrame({
        "SNPID": ["v1", "v2", "v3", "v4", "v5", "v6"],
        "GENE": ["gene_a"] * 5 + ["gene_b"],
        "CHR": [1, 1, 1, 1, 2, 1],
        "POS": [99_000, 103_000, 98_999, 103_001, 101_000, 101_000],
    })
    regions = pd.DataFrame({"GENE": ["gene_a"], "CHR": [1], "START": [100_000], "END": [102_000]})
    window_kb = 1
    labels = ["Cis", "Cis", "Trans", "Trans", "Trans", "NoReference"]
    docs_case.describe(
        {"Variants": variants.to_dict("records"), "Gene regions": regions.to_dict("records"),
         "Window (kb)": window_kb},
        {"Classifications": [{"SNPID": snpid, "CIS/TRANS": label}
                             for snpid, label in zip(variants["SNPID"], labels)]},
    )
    result = check_cis(variants, known=regions, group_key="GENE", window_kb=window_kb, log=Log(verbose=False))
    docs_case.verify({"Classifications": result[["SNPID", "CIS/TRANS"]].to_dict("records")})


@pytest.mark.docs_case("gwaslab_agent.ops.signals")
def test_detect_known_variant_set_overlap_within_group(docs_case):
    """A shared variant counts as an overlap only when the query and reference sets belong to the same group."""
    columns = ["TRAIT", "SNPSET", "SNPID"]
    variants = pd.DataFrame([
        ("trait_a", "query_a", "v1"),
        ("trait_a", "query_a", "v2"),
        ("trait_b", "query_b", "v1"),
    ], columns=columns)
    known = pd.DataFrame([
        ("trait_a", "known_a", "v1"),
        ("trait_a", "known_a", "v3"),
        ("trait_b", "known_b", "v4"),
    ], columns=columns)
    output_columns = columns + ["KNOWN_SET", "OVERLAP_VARIANT", "KNOWN_SET_SIZE"]
    docs_case.describe(
        {"Query sets": variants.to_dict("records"), "Known sets": known.to_dict("records"),
         "Group column": "TRAIT"},
        {"Overlap by variant": [
            dict(zip(output_columns, ("trait_a", "query_a", "v1", "known_a", "v1", 2))),
            dict(zip(output_columns, ("trait_a", "query_a", "v2", None, None, 0))),
            dict(zip(output_columns, ("trait_b", "query_b", "v1", None, None, 0))),
        ]},
    )
    result = check_novel_set(variants, known=known, group_key="TRAIT", log=Log(verbose=False))
    overlap = result[output_columns].astype(object)
    docs_case.verify({"Overlap by variant": overlap.where(overlap.notna(), None).to_dict("records")})


def test_gene_annotation_preserves_boundaries_and_tied_reference_order(tmp_path):
    from gwaslab_agent import Sumstats
    from gwaslab_agent.ops.signals import SimpleGenome

    rows = [
        (60, 70, 'gene_id "d"; gene_name "D";'),
        (10, 30, 'gene_id "a"; gene_name "A";'),
        (20, 40, 'gene_id "b"; gene_name "B";'),
        (80, 90, 'gene_id "u";'),
        (60, 60, 'gene_id "e"; gene_name "E";'),
        (100, 110, 'gene_id "f"; gene_name "F";'),
    ]
    gtf = tmp_path / "genes.gtf"
    gtf.write_text("".join(f"1\ttest\tgene\t{start}\t{end}\t.\t+\t.\t{attrs}\n"
                           for start, end, attrs in rows))
    positions = [50, 20, 30, 40, 60, 70, 75, 84, 91, 95, 5, 1_000_110, 50, 20]
    chromosomes = [1] * (len(positions) - 1) + [2]
    study = Sumstats(pd.DataFrame({"CHR": chromosomes, "POS": positions, "P": [1e-9] * len(positions)}),
                     fmt="gwaslab", build="19", verbose=False)
    annotated = study.annotate_genes(gtf_path=gtf, verbose=False)
    assert annotated["GENE"].tolist() == [
        "D,B,E", "A,B", "A,B", "B", "D,E", "D", "D", "Unknown", "Unknown", "F",
        "A", "Unknown", "D,B,E", "Unknown",
    ]
    assert annotated["LOCATION"].tolist() == [-10, 0, 0, 0, 0, 0, 5, 0, 1_000_000, 5,
                                              -5, 1_000_000, -10, 1_000_000]
    assert annotated["POS"].tolist() == positions
    assert "GENE" not in study.data

    genome = SimpleGenome(str(gtf))
    assert genome.closest_genes_vectorized(1, [50, 84, 95], use_gene_id=True).to_dict("list") == {
        "distance": [-10, 0, 5], "gene_names": ["d,b,e", "u", "u,f"],
    }
    leads = study.get_lead(anno=True, gtf_path=gtf, verbose=False).set_index(["CHR", "POS"])
    expected = annotated.drop_duplicates(["CHR", "POS"]).set_index(["CHR", "POS"])
    pd.testing.assert_frame_equal(
        leads[["GENE", "LOCATION"]], expected.loc[leads.index, ["GENE", "LOCATION"]],
        check_index_type=False,
    )
