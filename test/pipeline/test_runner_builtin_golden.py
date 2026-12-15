"""Built-in pipelines reproduce their golden outputs on ``test/raw`` (ARCHITECTURE.md §5.7, L4).

Each pipeline runs offline on a committed fixture; its table outputs are compared with
``test/golden/pipeline/<name>/`` (values within tolerance, dtypes, row counts, STATUS
counts). A second run must give the same table checksum. Regenerate after an intended
change with ``python scripts/update_golden.py test/pipeline/test_runner_builtin_golden.py`` and
review the diff.

``liftover`` uses the UCSC hg19ToHg38 chain kept in the repository at ``gwaslab_agent/data/chains``; its positions
are also checked against a direct walk of that chain file. Not here: ``harmonize-standard``
needs a reference sequence (V5_PLAN T6); ``plot-standard`` and ``report`` produce figures
(snapshot tests).
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd
import pytest

from _support.golden import assert_matches_golden
from gwaslab_agent.pipeline.runner import run

RAW = Path(__file__).resolve().parents[1] / "raw"
DIRTY = str(RAW / "dirty_sumstats.tsv")
# 40 variants on chr1/2/7 (hg19): 30 HapMap3 SNPs, 10 non-HM3 neighbours, seeded statistics with
# genome-wide hits at rs1165500 (chr1), and one HM3 SNP each on chr2 and chr7.
HM3_SMALL = str(Path(__file__).resolve().parents[1] / "fixtures" / "hm3_small.tsv")
SOURCE = {"tool": "gwaslab", "command": "pipeline.runner.run on test/raw (see the test)"}


def _run(name: str, out_dir: Path, sumstats: str = DIRTY, **overrides) -> dict:
    result = run(name, inputs={"sumstats": sumstats}, out_dir=out_dir,
                 overrides={"sumstats_fmt": "gwaslab", **overrides}, verbose=False)
    assert result["status"] == "ok"
    assert [s["status"] for s in result["steps"]] == ["ok"] * len(result["steps"])
    return result


def _read_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", compression="infer", low_memory=False)


def test_qc_standard(tmp_path):
    """Check both removal policies and the deterministic default result."""
    from gwaslab_agent.sumstats.sumstats import load_gsf

    first = _run("qc-standard", tmp_path / "a", remove=True)
    removed = load_gsf(tmp_path / "a" / "qc.gsf", verbose=False)
    assert_matches_golden(removed.data, "pipeline/qc-standard", source=SOURCE)
    assert _run("qc-standard", tmp_path / "b")["checksums"] == first["checksums"]

    # Sanity checks and hard coordinate limits still apply with remove=False.
    _run("qc-standard", tmp_path / "keep", remove=False)
    kept = load_gsf(tmp_path / "keep" / "qc.gsf", verbose=False)
    assert len(removed.data) < len(kept.data) < len(pd.read_csv(DIRTY, sep="\t"))
    assert_matches_golden(kept.data, "pipeline/qc-standard-keep", source=SOURCE)


@pytest.mark.parametrize("to_fmt", ["ldsc", "ssf"])
def test_format_convert(to_fmt, tmp_path):
    result = _run("format-convert", tmp_path, to_fmt=to_fmt)
    files = [Path(p) for p in result["outputs"].values() if not str(p).endswith((".yaml", ".log"))]
    assert files, result["outputs"]
    table = _read_table(files[0])
    assert_matches_golden(table, f"pipeline/format-convert-{to_fmt}", source=SOURCE)


def test_ldsc_munge(tmp_path):
    result = _run("ldsc-munge", tmp_path, sumstats=HM3_SMALL, build="19")
    table = _read_table(Path(next(iter(result["outputs"].values()))))
    assert len(table) == 30  # exactly the HapMap3 SNPs
    assert table["SNP"].str.startswith("rs").all()
    assert_matches_golden(table, "pipeline/ldsc-munge", source=SOURCE)


def test_lead_and_novel(tmp_path):
    known = tmp_path / "known.tsv"
    known.write_text("CHR\tPOS\n1\t56219293\n")  # the chr1 hit is known; chr2 and chr7 hits are novel
    _run("lead-and-novel", tmp_path / "out", sumstats=HM3_SMALL, known_path=str(known))
    leads = _read_table(tmp_path / "out" / "leads.tsv")
    novel = _read_table(tmp_path / "out" / "novel.tsv")
    assert sorted(leads["CHR"]) == [1, 2, 7]
    assert dict(zip(novel["CHR"], novel["NOVEL"])) == {1: False, 2: True, 7: True}
    assert_matches_golden(leads, "pipeline/lead-and-novel-leads", source=SOURCE)
    assert_matches_golden(novel, "pipeline/lead-and-novel-novel", source=SOURCE)


def _chain_lift(chain: Path, positions: list[tuple[str, int]]) -> dict[tuple[str, int], tuple[str, int]]:
    """Independent lift of 1-based ``(chrom, pos)`` through a UCSC chain file: the aligned block of
    the highest-scoring chain that contains the position (+ strand targets only, as in this fixture)."""
    want: dict[str, set[int]] = {}
    for c, p in positions:
        want.setdefault(f"chr{c}", set()).add(p)
    best: dict[tuple[str, int], tuple[int, str, int]] = {}
    header = None
    with gzip.open(chain, "rt") as fh:
        for line in fh:
            f = line.split()
            if not f:
                header = None
            elif f[0] == "chain":
                header = (int(f[1]), f[2], f[7], f[9])  # score, tName, qName, qStrand
                t, q = int(f[5]), int(f[10])
            elif header is not None and header[1] in want:
                size = int(f[0])
                for p in want[header[1]]:
                    if t <= p - 1 < t + size and header[3] == "+":
                        key = (header[1][3:], p)
                        if key not in best or best[key][0] < header[0]:
                            best[key] = (header[0], header[2][3:], q + (p - 1 - t) + 1)
                if len(f) == 3:
                    t, q = t + size + int(f[1]), q + size + int(f[2])
    return {k: (v[1], v[2]) for k, v in best.items()}


def test_liftover(tmp_path):
    from gwaslab_agent.common.package_data import DATA_DIR
    from gwaslab_agent.sumstats.sumstats import load_gsf

    _run("liftover", tmp_path, sumstats=HM3_SMALL, to_build="38", from_build="19")
    lifted = load_gsf(tmp_path / "lifted.gsf", verbose=False)
    assert lifted.build == "38"
    raw = pd.read_csv(HM3_SMALL, sep="\t")
    expected = _chain_lift(DATA_DIR / "chains" / "hg19ToHg38.over.chain.gz",
                           [(str(c), int(p)) for c, p in zip(raw["CHR"], raw["POS"])])
    got = lifted.data.set_index("SNPID")
    assert len(got) == len(raw) == len(expected)
    for snpid, c, p in zip(raw["SNPID"], raw["CHR"], raw["POS"]):
        assert (str(got.at[snpid, "CHR"]), int(got.at[snpid, "POS"])) == expected[(str(c), int(p))], snpid
    assert_matches_golden(lifted.data, "pipeline/liftover", source=SOURCE)
