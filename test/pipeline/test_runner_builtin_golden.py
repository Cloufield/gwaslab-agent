"""Built-in pipelines reproduce their golden outputs on ``test/raw`` (ARCHITECTURE.md §5.7, L4).

Each pipeline runs offline on a committed fixture; its table outputs are compared with
``test/golden/pipeline/<name>/`` (values within tolerance, dtypes, row counts, STATUS
counts). A second run must give the same table checksum. Regenerate after an intended
change with ``python scripts/update_golden.py test/pipeline/test_runner_builtin_golden.py`` and
review the diff.

Not here: ``harmonize-standard`` and ``liftover`` need reference files (V5_PLAN T6);
``plot-standard`` and ``report`` produce figures (snapshot tests).
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from _support.golden import assert_matches_golden
from gwaslab.pipeline.runner import run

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
    from gwaslab.sumstats.sumstats import load_gsf

    first = _run("qc-standard", tmp_path / "a")
    out = load_gsf(str(tmp_path / "a" / "qc.gsf"), verbose=False)
    assert_matches_golden(out.data, "pipeline/qc-standard", source=SOURCE)
    second = _run("qc-standard", tmp_path / "b")
    assert first["checksums"] == second["checksums"]


def test_qc_standard_without_removal(tmp_path):
    """remove=false skips removing bad CHR/POS/alleles and duplicates only: check_sanity still
    drops out-of-range statistics, and fix_chr/fix_pos drop CHR < 1 and POS outliers."""
    from gwaslab.sumstats.sumstats import load_gsf

    _run("qc-standard", tmp_path / "keep", remove=False)
    _run("qc-standard", tmp_path / "remove", remove=True)
    kept = load_gsf(str(tmp_path / "keep" / "qc.gsf"), verbose=False)
    removed = load_gsf(str(tmp_path / "remove" / "qc.gsf"), verbose=False)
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
