"""Species-aware chromosome handling (ARCHITECTURE goal 12): human by default, others by name."""

import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.filter import filter_region, search_variants
from gwaslab_agent.schema.chromosomes import require_human
from gwaslab_agent.schema.region import parse_region
from gwaslab_agent.viz.prepare.tracks import _region_chrom


def test_parse_region_reads_species_names():
    assert parse_region("chrX:1-5") == (23, 1, 5)
    assert parse_region("Z:1-100", "chicken") == (29, 1, 100)
    assert parse_region("28:1-100", "chicken") == (28, 1, 100)
    with pytest.raises(InputError, match="no chromosome 'Z'"):
        parse_region("Z:1-100")


def test_filter_and_search_keep_chicken_z_apart_from_chromosome_23():
    df = pd.DataFrame({"SNPID": ["a", "b"], "CHR": [23, 29], "POS": [50, 50], "EA": ["A", "A"], "NEA": ["G", "G"]})
    log = Log(verbose=False)
    assert filter_region(df, region="Z:1-100", species="chicken", log=log)["SNPID"].tolist() == ["b"]
    assert filter_region(df, region="23:1-100", species="chicken", log=log)["SNPID"].tolist() == ["a"]
    assert search_variants(df, variant_ids=["Z:50"], species="chicken", log=log)["SNPID"].tolist() == ["b"]
    assert search_variants(df, variant_ids=["X:50"], log=log)["SNPID"].tolist() == ["a"]


def test_track_chromosome_names_follow_species():
    assert _region_chrom((23, 1, 2)) == "X"
    assert _region_chrom((29, 1, 2), "chicken") == "Z"


def test_require_human():
    require_human(None, "op")
    require_human("Homo sapiens", "op")
    with pytest.raises(InputError, match="human data only"):
        require_human("chicken", "LDSC")


# --- unknown species, bundled human data, phenogram (V5_PLAN 8d) -------------------------------
def _chicken():
    from gwaslab_agent.sumstats.sumstats import Sumstats

    df = pd.DataFrame({"SNPID": ["a", "b"], "CHR": [1, 29], "POS": [100, 200], "EA": ["A", "C"],
                       "NEA": ["G", "T"], "BETA": [0.1, 0.2], "SE": [0.01, 0.02], "P": [1e-10, 1e-9],
                       "N": [1000, 1000]})
    return Sumstats(df, fmt="gwaslab", species="Gallus_gallus", verbose=False)


def test_unknown_species_raises_instead_of_human():
    from gwaslab_agent.schema.chromosomes import Chromosomes, canonical_species
    from gwaslab_agent.sumstats.sumstats import Sumstats

    assert canonical_species(None) == "homo sapiens"
    assert canonical_species(" Mus_Musculus ") == "mus musculus"
    assert Chromosomes("Chicken").sex_chromosomes == ["Z", "W"]
    with pytest.raises(InputError, match="unknown species 'sheep'.*chicken"):
        Chromosomes("sheep")
    with pytest.raises(InputError, match="unknown species"):
        Sumstats(pd.DataFrame({"CHR": [1], "POS": [1]}), fmt="gwaslab", species="sheep", verbose=False)
    assert _chicken().species == "gallus gallus"


def test_bundled_human_data_raise_for_other_species(tmp_path):
    s = _chicken()
    with pytest.raises(InputError, match="get_novel with efo"):
        s.get_novel(efo=["EFO_0004339"], verbose=False)
    with pytest.raises(InputError, match="get_novel with anno"):
        s.get_novel(known_path=tmp_path / "known.txt", anno=True, verbose=False)
    with pytest.raises(InputError, match="filter_variants with kind='hla'"):
        s.filter_variants(kind="hla", keep=False, verbose=False)
    with pytest.raises(InputError, match="save with exclude_hla"):
        s.save(out=tmp_path / "out", fmt="ldsc", exclude_hla=True, verbose=False)
    with pytest.raises(InputError, match="plot_phenogram without cytoband_path"):
        s.plot_phenogram(extract_leads=False, verbose=False)
    s.filter_variants(kind="snp", verbose=False)  # not bundled data: fine


def test_get_novel_with_own_known_loci_works_for_other_species(tmp_path):
    known = tmp_path / "known.txt"
    known.write_text("CHR POS\n29 1000\n")
    out = _chicken().get_novel(known_path=known, if_get_lead=False, verbose=False)
    assert out.set_index("SNPID").loc["a", "NOVEL"]
    assert not out.set_index("SNPID").loc["b", "NOVEL"]


def test_magma_skips_hla_for_other_species(monkeypatch):
    import gwaslab_agent.analysis.magma as magma

    seen = {}
    monkeypatch.setattr(magma, "_run_magma", lambda data, **kw: seen.update(kw) or {})
    monkeypatch.setattr("shutil.which", lambda name, *a, **k: "/bin/" + name)
    _chicken().run_magma(ref_path="ref", gene_loc="genes.loc", verbose=False)
    assert seen["exclude_hla"] is False


def test_phenogram_follows_species():
    from gwaslab_agent.viz.prepare.phenogram import chrom_name, chromosome_table, phenogram_hits

    cyto = pd.DataFrame({"CHR": ["chr1", "chr28", "chrZ", "chrW"], "START": [0] * 4,
                         "END": [300, 100, 200, 50], "STAIN": ["gneg"] * 4})
    assert chrom_name(29, "chicken") == "Z" and chrom_name(23, "chicken") == "23"
    assert chrom_name(23) == "X"
    table = chromosome_table(cyto, include_sex_chr=True, species="chicken")
    assert list(table["chrom"]) == ["1", "28", "Z", "W"]
    assert list(chromosome_table(cyto, include_sex_chr=True)["chrom"]) == ["1"]  # human: no 28, Z, W
    grid = table.assign(row=0, col=range(4))
    hits = phenogram_hits(pd.DataFrame({"CHR": [29, 28], "POS": [10, 20]}), grid, species="chicken")
    assert list(hits["chrom"]) == ["28", "Z"]
