"""CC-GWAS runner (analysis/r/ccgwas.py): parameters, script location and failure handling (fake Rscript)."""
from __future__ import annotations

import pandas as pd
import pytest

from gwaslab_agent.analysis.r.ccgwas import _run_ccgwas
from gwaslab_agent.common.errors import OpError, UsageError
from gwaslab_agent.common.log import Log


def _pair():
    stats = {f"{c}_{i}": [0.1] for c in ("EAF", "OR", "SE", "P", "N_EFF") for i in (1, 2)}
    return pd.DataFrame({"SNPID": ["1:1:A:G"], "CHR": [1], "POS": [1], "EA": ["A"], "NEA": ["G"], **stats})


def _fake_r(tmp_path, code):
    exe = tmp_path / "Rscript"
    exe.write_text('#!/bin/sh\nif [ "$1" = "--version" ]; then echo "R 4"; exit 0; fi\n'
                   f'cp "$1" "{tmp_path}/seen.R"\nexit {code}\n')
    exe.chmod(0o755)
    return str(exe)


PARAMS = dict(prevalences=[0.01, 0.02], h2l_A1A0=0.1, h2l_B1B0=0.2, rg_A1A0_B1B0=0.5, intercept_A1A0_B1B0=0.05,
              N_A1=1, N_B1=1, N_A0=1, N_B0=1)


def test_prevalence_bounds_and_script_in_out_dir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    out = tmp_path / "out"
    files = _run_ccgwas(_pair(), r=_fake_r(tmp_path, 0), group="G", studies=["A", "B"], out=str(out),
                        log=Log(verbose=False), **PARAMS)
    script = "".join((tmp_path / "seen.R").read_text().split())
    # prevalence bounds default to 1.1·K and K/1.1
    for name, value in (("K_A1A0", 0.01), ("K_A1A0_high", 1.1 * 0.01), ("K_A1A0_low", 0.01 / 1.1),
                        ("K_B1B0", 0.02), ("K_B1B0_high", 1.1 * 0.02), ("K_B1B0_low", 0.02 / 1.1)):
        assert f"{name}={value!r}," in script
    assert files["prefix"] == f"{out}/G_ccgwas"
    assert list(tmp_path.glob("*.R")) == [tmp_path / "seen.R"]  # nothing left in the working directory
    assert not list(out.glob("*.R"))


def test_failed_r_raises_and_keeps_script(tmp_path):
    out = tmp_path / "out"
    with pytest.raises(OpError, match="CC-GWAS failed \\(exit code 1\\)"):
        _run_ccgwas(_pair(), r=_fake_r(tmp_path, 1), group="G", studies=["A", "B"], out=str(out),
                    log=Log(verbose=False), **PARAMS)
    assert [p.name for p in out.glob("*.R")] == ["_G_gwaslab_ccgwas_temp.R"]


def test_missing_parameters_are_a_usage_error(tmp_path):
    params = {k: v for k, v in PARAMS.items() if k != "h2l_B1B0"}
    with pytest.raises(UsageError, match="h2l_B1B0"):
        _run_ccgwas(_pair(), r=_fake_r(tmp_path, 0), studies=["A", "B"], out=str(tmp_path),
                    log=Log(verbose=False), **params)
