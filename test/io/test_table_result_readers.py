"""Public result-file and interval readers of ``gwaslab.api.io``: ``read_ldsc``/``read_popcorn``/
``read_greml`` need ``filelist``; ``read_bed``/``read_bedpe`` honour ``verbose``."""

import contextlib
import io
from pathlib import Path

import pytest

from gwaslab.api.io import read_bed, read_bedpe, read_greml, read_ldsc, read_popcorn
from gwaslab.common.errors import UsageError
from gwaslab.common.log import Log

LOGS = Path(__file__).resolve().parents[1] / "ref" / "ldsc_logs"


@pytest.mark.parametrize("reader", [read_ldsc, read_popcorn, read_greml])
@pytest.mark.parametrize("filelist", [None, []])
def test_result_readers_need_filelist(reader, filelist):
    with pytest.raises(UsageError, match="needs filelist"):
        reader(filelist=filelist)


def test_read_ldsc_parses_given_log():
    table = read_ldsc(filelist=[str(LOGS / "simulated_h2_1.log")])
    # values as printed in the log: "Total Observed scale h2: 0.1583 (0.0281)", "Lambda GC: 1.1523",
    # "Intercept: 1.0563 (0.0114)"
    row = table.iloc[0]
    assert len(table) == 1
    assert float(row["h2_obs"]) == pytest.approx(0.1583)
    assert float(row["h2_se"]) == pytest.approx(0.0281)
    assert float(row["Lambda_gc"]) == pytest.approx(1.1523)
    assert float(row["Intercept"]) == pytest.approx(1.0563)


@pytest.fixture
def bed(tmp_path):
    path = tmp_path / "a.bed"
    path.write_text("chr1\t10\t20\nchr2\t30\t45\n")
    return path


@pytest.fixture
def bedpe(tmp_path):
    path = tmp_path / "a.bedpe"
    path.write_text("chr1\t10\t20\tchr1\t50\t60\n")
    return path


def _printed(fn, *args, **kwargs):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        result = fn(*args, **kwargs)
    return result, buf.getvalue()


def test_read_bed_verbose(bed):
    table, quiet = _printed(read_bed, str(bed), verbose=False)
    assert table["chromStart"].tolist() == [10, 30] and table["chromEnd"].tolist() == [20, 45]
    assert "Reading BED file" not in quiet
    _, loud = _printed(read_bed, str(bed), verbose=True)
    assert "Reading BED file" in loud


def test_read_bed_verbose_false_keeps_given_log_records(bed):
    log = Log()
    _, printed = _printed(read_bed, str(bed), verbose=False, log=log)
    assert "Reading BED file" not in printed
    assert "Reading BED file" in log.log_text


def test_read_bedpe_verbose(bedpe):
    table, quiet = _printed(read_bedpe, str(bedpe), verbose=False)
    assert len(table) == 1
    assert "BEDPE" not in quiet
    _, loud = _printed(read_bedpe, str(bedpe), verbose=True)
    assert "BEDPE" in loud
