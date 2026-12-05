"""Offline end-to-end cases for chain liftover and target-reference validation."""

import gzip
from pathlib import Path

import pandas as pd
import pytest

from gwaslab_agent import Sumstats
from gwaslab_agent.common.errors import DependencyError, InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.harmonize.liftover import _liftover_variant
from gwaslab_agent.schema import status


def _study(positions, *, chromosomes=1, build="19"):
    frame = pd.DataFrame({"CHR": chromosomes, "POS": positions, "EA": "G", "NEA": "A"})
    study = Sumstats(frame, fmt="gwaslab", build=build, verbose=False)
    study["STATUS"] = status.set(
        status.new(study.data.index), build=status.build_value(build), chr="valid", pos="valid",
        align="match", panel="found",
    )
    return study


@pytest.fixture
def primary(tmp_path):
    path = tmp_path / "primary.chain.gz"
    with gzip.open(path, "wt") as stream:
        stream.write(
            "# Synthetic forward chain and a gap\n"
            "chain\t100\tchr1\t100\t+\t0\t6\tchr1\t100\t+\t10\t18\t1\n"
            "2\t2\t4\n2\n"
            "chain 100 chr1 100 + 10 12 chr1 100 - 20 22 2\n2\n"
            "chain 100 chr1 100 + 20 21 chr1_alt 100 + 30 31 3\n1\n"
            "chain 100 chr1 100 + 30 31 chr2 100 + 40 41 4\n1\n"
            "chain 120 chr1 100 + 1 2 chr1 100 + 60 61 5\n1\n"
            "chain 120 chr1 100 + 1 2 chr1 100 + 70 71 6\n1\n"
            "chain 100 chr1 100 + 40 41 chr1 100 + 10 11 7\n1\n"
            "chain 100 chr2 100 + 0 2 chr2 100 + 20 22 8\n2\n"
        )
    return path


def test_chain_boundaries_orientation_and_diagnostics(primary, capsys):
    study = _study([1, 2, 2, 3, 5, 6, 7, 11, 12, 13, 21, 31, 41])
    study.liftover(chain_path=primary, to_build="38", remove=False)
    expected = pd.array([11, 61, 61, None, 17, 18, None, 80, 79, None, None, None, 11], dtype="Int64")
    pd.testing.assert_extension_array_equal(study.data["POS"].array, expected)
    assert study.build == "38"
    codes = study.data["STATUS"]
    assert status.is_(codes[study.data["POS"].notna()], build="hg38", chr="valid", pos="valid",
                      fixed="lifted", align="unchecked", panel="unchecked").all()
    assert status.is_(codes[study.data["POS"].isna()], build="unmapped", chr="missing", pos="missing").all()
    log = capsys.readouterr().out
    for line in ("Primary chain mapped 8 variants", "Final unmapped variants: 5",
                 "Rejected 2 mappings", "Source coordinates hitting multiple chains: 1",
                 "Target coordinates shared by distinct source coordinates: 1"):
        assert line in log


@pytest.mark.parametrize("remove", [False, True])
def test_reverse_strand_block_complements_snps_and_unmaps_indels(tmp_path, remove, capsys):
    """A reverse-strand block (target strand -, qSize 1000) maps 1-based p to 1001 - p and the
    alleles to their complements. An indel's left-anchored target position needs the base next to
    the variant on the target genome, so indels and multi-base alleles are left unmapped."""
    chain = tmp_path / "reverse.chain"
    chain.write_text("chain 100 chr2 1000 + 0 100 chr2 1000 - 0 100 9\n100\n")
    frame = pd.DataFrame({"CHR": 2, "POS": [1, 50, 10, 20],
                          "EA": ["G", "T", "AT", "GC"], "NEA": ["A", "A", "A", "AT"]})
    study = Sumstats(frame, fmt="gwaslab", build="19", verbose=False)
    study["STATUS"] = status.set(status.new(study.data.index), build="hg19", chr="valid", pos="valid",
                                 align="match")
    study.liftover(chain_path=chain, to_build="38", remove=remove)
    out = study.data
    kept = [0, 1] if remove else [0, 1, 2, 3]
    assert out["POS"].tolist() == [1000, 951, pd.NA, pd.NA][:len(kept)]
    assert out["EA"].astype(str).tolist() == ["C", "A", "AT", "GC"][:len(kept)]
    assert out["NEA"].astype(str).tolist() == ["T", "T", "A", "AT"][:len(kept)]
    codes = out["STATUS"]
    assert status.get(codes, "fixed").astype(str).tolist()[:2] == ["rc|lifted", "rc|lifted"]
    assert status.is_(codes.iloc[:2], build="hg38", chr="valid", pos="valid").all()
    if not remove:
        assert status.is_(codes.iloc[2:], build="unmapped", chr="missing", pos="missing").all()
        assert status.get(codes, "fixed").astype(str).tolist()[2:] == ["none", "none"]
    log = capsys.readouterr().out
    assert "Unmapped 2 indel or multi-base variants on reverse-strand chain blocks" in log
    # The unmapped indels are not counted as primary mappings, and without a bridge chain there is
    # no bridge count (it was printed as -2).
    assert "Primary chain mapped 2 variants" in log
    assert "Final unmapped variants: 2" in log
    assert "Bridge chain recovered" not in log


def test_bridge_preserves_primary_and_only_retries_eligible_rows(primary, tmp_path, monkeypatch, capsys):
    fallback = tmp_path / "bridge.chain"
    fallback.write_text("chain 200 chr1 100 + 0 4 chr1 100 + 60 64 1\n4\n")
    calls = []

    def bridge(*, log):
        calls.append(True)
        return fallback

    monkeypatch.setattr("gwaslab_agent.harmonize.liftover.get_bridge_chain", bridge)
    study = _study([1, 3, 4, 50])
    study["STATUS"] = status.set(study.data["STATUS"], study.data["POS"].eq(4), pos="unchecked")
    original_status = study.data.loc[2, "STATUS"]
    baseline = study.data.copy()
    first = _liftover_variant(baseline, from_build="19", to_build="38", chain_path=primary,
                             log=Log(verbose=False))
    assert calls == []
    assert first.data["POS"].tolist() == [11, 4]
    study.liftover(chain_path=primary, to_build="38", bridge_chain=True)
    assert calls == [True]
    assert study.data["POS"].tolist() == [11, 63, 4]
    assert study.data.loc[2, "STATUS"] == original_status
    assert study.meta["gwaslab"]["genome_build"] == "99"
    log = capsys.readouterr().out
    assert "Bridge chain recovered 1 variants" in log
    assert "Retained 1 source variants" in log


def test_bridge_download_failure_and_unsupported_direction(primary, monkeypatch):
    def network_unavailable(name, *, log):
        raise OSError("network unavailable")

    monkeypatch.setattr("gwaslab_agent.reference.common_data.check_and_download", network_unavailable)
    study = _study([50])
    with pytest.raises(DependencyError, match="Cannot obtain the UCSC"):
        study.liftover(chain_path=primary, to_build="38", bridge_chain=True)
    with pytest.raises(UsageError, match="only for GRCh37 to GRCh38"):
        study.liftover(chain_path=primary, to_build="19", bridge_chain=True)
    assert study.build == "19"
    assert study.data["POS"].tolist() == [50]


def test_invalid_positions_and_empty_eligibility(primary):
    frame = pd.DataFrame({"CHR": 1, "POS": [pd.NA, 0, -5, 1.9, "9223372036854775810", 1]})
    result = _liftover_variant(frame, from_build="19", to_build="38", chain_path=primary,
                              filter_by_status=False, remove=False, log=Log(verbose=False))
    assert result.data["POS"].isna().tolist() == [True, True, True, True, True, False]
    assert result.data["POS"].iloc[-1] == 11
    study = _study([1])
    study["STATUS"] = status.set(study.data["STATUS"], chr="unchecked")
    study.liftover(chain_path=Path("not-read.chain"), to_build="38", verbose=False)
    assert study.build == "19" and study.data["POS"].tolist() == [1]
    empty = _study([])
    empty.liftover(to_build="38", verbose=False)
    assert empty.build == "19" and empty.data.empty


def test_invalid_chain_reports_line(tmp_path):
    chain = tmp_path / "broken.chain"
    chain.write_text("chain 100 chr1 100 + 0 6 chr1 100 + 10 18 1\n2\n")
    with pytest.raises(InputError, match=r"line 2.*chain end"):
        _study([1]).liftover(to_build="38", chain_path=chain, verbose=False)


def test_liftover_then_check_target_fasta(primary, tmp_path):
    study = _study([1, 1], chromosomes=[1, 2])
    fasta = tmp_path / "target.fa"
    fasta.write_text(">chr1\n" + "A" * 100 + "\n")
    study.liftover(chain_path=primary, to_build="38", verbose=False)
    study.check_ref(ref_path=fasta)
    assert status.get(study.data["STATUS"], "align").tolist() == ["match", "no_ref"]
    assert "Compared with FASTA: 1 variants" in study.log.log_text
    assert "Skipped because chromosome was absent from FASTA: 1 variants" in study.log.log_text


@pytest.mark.docs_case("gwaslab_agent.harmonize.liftover")
def test_distinct_positions_map_to_same_target_issue_181(docs_case):
    """Two distinct hg38 positions on each chromosome share one hg19 target."""
    examples = {"CHR": [6, 6, 8, 8], "POS": [60276731, 57375221, 45768523, 45807253]}
    expected = {"CHR": [6, 6, 8, 8], "POS": [57240019, 57240019, 46853116, 46853116],
                "Distinct shared target positions": 2, "Source positions with multiple chain hits": 0}
    docs_case.describe({"GRCh38": examples, "Chain": "UCSC hg38ToHg19.over.chain.gz"}, expected)
    study = _study(examples["POS"], chromosomes=examples["CHR"], build="38")
    study.liftover(to_build="19")
    records = study.log.log_text
    docs_case.verify({
        "CHR": study.data["CHR"].tolist(), "POS": study.data["POS"].tolist(),
        "Distinct shared target positions": int(records.split("Target coordinates shared by distinct source coordinates: ")[-1].splitlines()[0]),
        "Source positions with multiple chain hits": int(records.split("Source coordinates hitting multiple chains: ")[-1].splitlines()[0]),
    })
