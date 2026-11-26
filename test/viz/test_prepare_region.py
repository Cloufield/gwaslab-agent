"""gwaslab_agent.viz.prepare.region and gwaslab_agent.io.formats.regional: values only (§8 step 8b.2)."""

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.regional import gene_table, read_vcf_region, recombination_table
from gwaslab_agent.viz.prepare.region import (
    find_lead,
    genes_at,
    join_ld,
    ld_bin,
    ld_r2,
    mark_ids,
    match_reference,
    region_window,
    stack_genes,
)


def _sumstats():
    return pd.DataFrame({
        "SNPID": ["a", "b", "c", "d", "e"],
        "rsID": ["rs1", "rs2", "rs3", "rs4", pd.NA],
        "CHR": [1, 1, 1, 2, 1],
        "POS": [300, 100, 200, 150, 900],
        "EA": ["A", "C", "G", "A", "T"],
        "NEA": ["G", "T", "A", "G", "C"],
        "MLOG10P": [2.0, 8.0, np.nan, 9.0, 1.0],
    }, index=[10, 11, 12, 13, 14])


def test_region_window_filters_and_sorts():
    w = region_window(_sumstats(), (1, 100, 500))
    assert list(w["SNPID"]) == ["b", "a"]  # c has no MLOG10P, d on chr2, e outside
    assert list(w.index) == [11, 10]


def test_find_lead_default_and_by_id():
    w = region_window(_sumstats(), (1, 1, 1000))
    assert find_lead(w) == 11
    assert find_lead(w, "rs1") == 10
    assert find_lead(w, "e") == 14
    with pytest.raises(InputError, match="not in the region"):
        find_lead(w, "rs4")
    with pytest.raises(InputError):
        find_lead(w.iloc[0:0])


def test_mark_ids():
    w = region_window(_sumstats(), (1, 1, 1000))
    assert mark_ids(w, ["rs1", "e"]).tolist() == [False, True, True]
    assert mark_ids(w, None).tolist() == [False, False, False]


def test_match_reference_alleles_either_orientation():
    w = region_window(_sumstats(), (1, 1, 1000))  # b(100 C/T), a(300 A/G), e(900 T/C)
    pos = np.array([100, 300, 300, 900])
    ref = np.array(["T", "A", "G", "A"], dtype=object)
    alt = np.array(["C", "C", "A", "G"], dtype=object)
    assert match_reference(w, pos, ref, alt).tolist() == [0, 2, -1]
    no_alleles = w.drop(columns=["EA", "NEA"])
    assert match_reference(no_alleles, pos, ref, alt).tolist() == [0, 1, 3]


def test_ld_r2_values():
    d = np.array([[0, 1, 2, 0, 1, 2],
                  [0, 1, 2, 0, 1, 2],   # identical: r2 1
                  [2, 1, 0, 2, 1, 0],   # inverted: r2 1
                  [1, 1, 1, 1, 1, 1],   # monomorphic: NaN
                  [0, 0, 1, 1, 2, np.nan]], dtype=float)
    r2 = ld_r2(d, 0)
    assert r2[:3] == pytest.approx([1, 1, 1])
    assert np.isnan(r2[3])
    x, y = d[0, :5], d[4, :5]
    assert r2[4] == pytest.approx(np.corrcoef(x, y)[0, 1] ** 2)


def test_join_ld_sets_lead_and_missing():
    w = region_window(_sumstats(), (1, 1, 1000))
    out = join_ld(w, 11, pos=np.array([100, 300]), ref=np.array(["T", "A"], dtype=object),
                  alt=np.array(["C", "G"], dtype=object),
                  dosage=np.array([[0, 1, 2, 0], [0, 1, 2, 1]], dtype=float))
    assert out["LEAD"].tolist() == [True, False, False]
    assert out["R2"].iloc[0] == 1.0
    # corrcoef([0, 1, 2, 0], [0, 1, 2, 1])^2 = 2^2 / (2.75 * 2) = 8/11
    assert out["R2"].iloc[1] == pytest.approx(8 / 11, rel=1e-12)
    assert out["R2"].iloc[1] == pytest.approx(np.corrcoef([0, 1, 2, 0], [0, 1, 2, 1])[0, 1] ** 2, rel=1e-12)
    assert np.isnan(out["R2"].iloc[2])
    assert "R2" not in w.columns  # input untouched
    no_ref = join_ld(w, 10)
    assert no_ref["R2"].isna().tolist() == [True, False, True]


def test_ld_bin_edges():
    bins = [0.2, 0.4, 0.6, 0.8, 1.0]
    assert ld_bin([0.0, 0.2, 0.21, 0.5, 0.8, 0.95, 1.0, np.nan], bins).tolist() == [0, 0, 1, 2, 3, 4, 4, -1]


def _genes():
    return pd.DataFrame({
        "name": ["G1", "G2", "G3", "G1"],
        "feature": ["gene", "gene", "gene", "exon"],
        "start": [100, 150, 400, 120],
        "end": [200, 300, 500, 140],
        "strand": ["+", "-", "+", "+"],
        "biotype": ["protein_coding"] * 4,
    })


def test_stack_genes_rows_and_labels():
    out = stack_genes(_genes(), window=(0, 1000))
    assert out["row"].tolist() == [0, 1, 0, 0]  # G2 overlaps G1; G3 fits in row 0; exon follows G1
    assert out["label_x"].iloc[0] == 150 and np.isnan(out["label_x"].iloc[3])
    wide = stack_genes(_genes(), window=(0, 1000), bp_per_char=40)  # G1 label 160 bp wide reaches 230
    assert wide["row"].tolist() == [0, 1, 0, 0]
    wider = stack_genes(_genes(), window=(0, 1000), bp_per_char=100)  # G1 label to 300+: G3 can't share
    assert wider["row"].tolist() == [0, 1, 2, 0]
    edge = stack_genes(_genes(), window=(160, 1000), bp_per_char=10)
    assert edge["label_x"].iloc[0] >= 160 + 20  # kept inside the window


def test_genes_at():
    assert genes_at(_genes(), [130]).tolist() == [True, False, False, True]


def test_gene_table_from_gtf_rows():
    gtf = pd.DataFrame({
        "seqname": ["7"] * 4,
        "feature": ["gene", "exon", "gene", "transcript"],
        "start": [100, 110, 5000, 100],
        "end": [200, 150, 6000, 200],
        "strand": ["+", "+", "-", "+"],
        "gene_id": ["ENSG1", "ENSG1", "ENSG2", "ENSG1"],
        "gene_name": ["ABC", "ABC", None, "ABC"],
        "gene_biotype": ["protein_coding", "protein_coding", "lncRNA", "protein_coding"],
    })
    out = gene_table(gtf, (7, 1, 10000))
    assert out["name"].tolist() == ["ABC", "ABC", "ENSG2"]
    assert gene_table(gtf, (7, 1, 10000), protein_coding_only=True)["name"].tolist() == ["ABC", "ABC"]
    assert gene_table(gtf, (7, 300, 400)).empty


def test_recombination_table():
    raw = pd.DataFrame({"Chromosome": ["chr1"] * 3, "Position(bp)": [10, 20, 30],
                        "Rate(cM/Mb)": [0.5, 1.5, 2.5], "Map(cM)": [0, 0, 0]})
    out = recombination_table(raw, (1, 15, 30))
    assert out.columns.tolist() == ["POS", "RATE"] and out["POS"].tolist() == [20, 30]
    with pytest.raises(InputError):
        recombination_table(raw.drop(columns=["Rate(cM/Mb)"]), (1, 0, 100))


def write_vcf(path, rows, n_samples=4):
    """Plain VCF: rows of (pos, ref, alt, [genotype strings])."""
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=1000000>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(f"S{i}" for i in range(n_samples))]
    for pos, ref, alt, gts in rows:
        lines.append(f"1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gts))
    path.write_text("\n".join(lines) + "\n")
    return path


def test_read_vcf_region(tmp_path):
    vcf = write_vcf(tmp_path / "p.vcf", [
        (100, "T", "C", ["0|0", "0|1", "1|1", "./."]),
        (300, "A", "G", ["0|0", "0|1", "1|1", "0|1"]),
        (5000, "A", "G", ["0|0", "0|0", "0|0", "0|0"]),
    ])
    g = read_vcf_region(vcf, (1, 1, 1000))
    assert g.pos.tolist() == [100, 300]
    assert g.ref.tolist() == ["T", "A"] and g.alt.tolist() == ["C", "G"]
    assert g.dosage.shape == (2, 4)
    assert g.dosage[0, :3].tolist() == [0, 1, 2] and np.isnan(g.dosage[0, 3])
    empty = read_vcf_region(vcf, (1, 2000, 3000))
    assert len(empty) == 0
    with pytest.raises(InputError):
        read_vcf_region(tmp_path / "missing.vcf", (1, 1, 10))


def test_ld_link_pairs_to_own_lead():
    from gwaslab_agent.viz.prepare.region import ld_link_pairs

    w = pd.DataFrame({"POS": [10, 20, 30, 40, 50, 60], "MLOG10P": [9.0, 5.0, 3.0, 1.0, 8.0, 2.0],
                      "LEAD": [True, False, False, False, True, False],
                      "R2": [1.0, 0.9, 0.1, np.nan, 1.0, 0.5], "LEAD_GROUP": [0, 0, 0, -1, 1, 1]})
    links = ld_link_pairs(w, 0.2)
    # weakest first; each variant joined to the lead of its LEAD_GROUP; r2 < 0.2 and NaN left out
    assert links.to_dict("list") == {"x1": [50.0, 10.0], "y1": [8.0, 9.0], "x2": [60.0, 20.0],
                                     "y2": [2.0, 5.0], "r2": [0.5, 0.9]}
    assert ld_link_pairs(w.drop(columns=["R2"]), 0.2).empty
    assert ld_link_pairs(w.assign(LEAD=False), 0.2).empty


@pytest.mark.parametrize("swapped", [False, True])
def test_region_panel_r2_with_vcf_ref_alt_swapped(tmp_path, swapped):
    # b (100, EA C / NEA T) is the lead, a (300, EA A / NEA G); dosages of ALT
    # [0, 1, 2, 0] and [0, 1, 2, 1] -> r2 = 8/11. Swapping REF/ALT inverts the dosages
    # (2 - d) and must give the same r2.
    from gwaslab_agent.viz.prepare.region import region_panel

    def gts(d, inv):
        return [("1|1", "1|0", "0|0")[x] if inv else ("0|0", "0|1", "1|1")[x] for x in d]

    rows = [(100, "C", "T", gts([0, 1, 2, 0], True)), (300, "G", "A", gts([0, 1, 2, 1], True))] if swapped \
        else [(100, "T", "C", gts([0, 1, 2, 0], False)), (300, "A", "G", gts([0, 1, 2, 1], False))]
    vcf = write_vcf(tmp_path / "p.vcf", rows)
    out = region_panel(_sumstats(), (1, 1, 1000), lead=["b"], genotypes=read_vcf_region(vcf, (1, 1, 1000)))
    r2 = dict(zip(out["SNPID"], out["R2"]))
    assert r2["b"] == 1.0
    assert r2["a"] == pytest.approx(8 / 11, rel=1e-12)
    assert np.isnan(r2["e"])
