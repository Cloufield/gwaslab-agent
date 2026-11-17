"""Species-aware chromosome handling (ARCHITECTURE goal 12): human by default, others by name."""

import pandas as pd
import pytest

from gwaslab.common.errors import InputError
from gwaslab.common.log import Log
from gwaslab.ops.filter import filter_region, search_variants
from gwaslab.schema.chromosomes import require_human
from gwaslab.schema.region import parse_region
from gwaslab.viz.prepare.tracks import _region_chrom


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
