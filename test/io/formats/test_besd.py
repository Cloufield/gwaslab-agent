"""Current and legacy little-endian BESD layouts and structural checks."""

from struct import pack

import numpy as np
import pytest

from _support.smr_case import make_smr_case
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.besd import open_besd


@pytest.mark.parametrize("kind", [0, 3, 5, 0x40400000])
def test_besd_reads_one_probe_at_a_time(tmp_path, kind):
    case = make_smr_case(tmp_path, kind=kind)
    with open_besd(case.besd.with_suffix(".besd")) as dataset:
        assert len(dataset.variants) == 8
        assert dataset.probes.PROBE_ID.tolist() == ["shared_0_0", "heterogeneous_0_0", "few_0_0", "weak_0_0"]
        rows, beta, se = dataset.read_probe(2)
        valid = se > 0
        np.testing.assert_array_equal(rows[valid], [0, 1])
        np.testing.assert_allclose(beta[valid], [.42, .22])
        if kind in (0, 5):
            rows, beta, se = dataset.read_probe(1, dense_indices=np.array([2, 5]))
            np.testing.assert_array_equal(rows, [2, 5])
            np.testing.assert_allclose(beta, [.31, -.22])
    np.testing.assert_allclose(se[se > 0], .022)


@pytest.mark.parametrize("mutate,match", [
    (lambda data: data[:-1], "file length"),
    (lambda data: data[:8] + pack("<i", 30) + data[12:], "dimensions"),
    (lambda data: data[:72] + pack("<Q", 1) + data[80:], "offsets"),
    (lambda data: data[:80] + pack("<Q", 6) + data[88:], "different lengths"),
])
def test_besd_rejects_broken_headers(tmp_path, mutate, match):
    case = make_smr_case(tmp_path)
    besd = case.besd.with_suffix(".besd")
    besd.write_bytes(mutate(besd.read_bytes()))
    with pytest.raises(InputError, match=match), open_besd(case.besd):
        pytest.fail("opened invalid BESD")


def test_besd_rejects_misaligned_sparse_rows_and_accepts_missing_eaf(tmp_path):
    case = make_smr_case(tmp_path)
    esi = case.besd.with_suffix(".esi")
    esi.write_text("".join(line.rsplit("\t", 1)[0] + "\n" for line in esi.read_text().splitlines()))
    besd = case.besd.with_suffix(".besd")
    data = besd.read_bytes()
    row_offset = 64 + 8 + 9 * 8 + 7 * 4
    besd.write_bytes(data[:row_offset] + pack("<I", 5) + data[row_offset + 4:])
    with open_besd(case.besd) as dataset:
        assert dataset.variants.EAF.isna().all()
        with pytest.raises(InputError, match="invalid beta/SE row IDs for probe shared_0_0"):
            dataset.read_probe(0)
