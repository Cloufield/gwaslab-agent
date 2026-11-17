"""``common/process`` (the one door to external programs) and ``common/tools`` (finding them)."""

import sys

import pandas as pd
import pytest

from gwaslab.common.errors import DependencyError, OpError
from gwaslab.common.log import Log
from gwaslab.common.process import run_process, stream_process
from gwaslab.common.tools import check_tools, require_tool, tool_version

PY = sys.executable


def test_run_list_and_shell():
    result = run_process([PY, "-c", "import sys; print('out'); print('err', file=sys.stderr)"])
    assert result.ok and "out" in result.output and "err" in result.output  # merged
    result = run_process([PY, "-c", "import sys; print('out'); print('err', file=sys.stderr)"], merge_stderr=False)
    assert result.output.strip() == "out" and result.stderr.strip() == "err"
    assert run_process("echo hi | tr a-z A-Z").output.strip() == "HI"


def test_run_failure_and_check():
    result = run_process([PY, "-c", "raise SystemExit(3)"])
    assert not result.ok and result.returncode == 3
    with pytest.raises(OpError, match="exit code 3"):
        run_process([PY, "-c", "raise SystemExit(3)"], check=True)


def test_missing_program_is_dependency_error():
    with pytest.raises(DependencyError, match="no-such-tool-xyz"):
        run_process(["no-such-tool-xyz", "--version"])
    assert run_process("no-such-tool-xyz --version").returncode == 127  # shell: a result unless check
    with pytest.raises(DependencyError):
        run_process("no-such-tool-xyz --version", check=True)


def test_timeout_and_stdout_path(tmp_path):
    result = run_process([PY, "-c", "import time; time.sleep(5)"], timeout=0.3)
    assert result.timed_out and not result.ok
    out = tmp_path / "o.txt"
    assert run_process([PY, "-c", "print(42)"], stdout_path=str(out)).ok
    assert out.read_text().strip() == "42"


def test_stream_reads_while_running_and_checks_exit():
    with stream_process([PY, "-c", "print('1\\t2'); print('3\\t4')"]) as out:
        df = pd.read_csv(out, sep="\t", header=None)
    assert df.shape == (2, 2)
    with pytest.raises(OpError, match="exit code 2"):
        with stream_process([PY, "-c", "import sys; print('x'); sys.exit(2)"]) as out:
            out.read()


def test_tools():
    assert tool_version(PY).startswith("Python")
    assert tool_version("no-such-tool-xyz") is None
    log = Log()
    assert require_tool(PY, "Python", log=log, verbose=False).startswith("Python")
    with pytest.raises(DependencyError):
        require_tool("no-such-tool-xyz", "X", log=log, verbose=False)
    found = check_tools(["python", "no-such-tool-xyz"], {"python": PY}, log=log, verbose=False)
    assert found["python"]["available"] and found["python"]["version"].startswith("Python")
    assert not found["no-such-tool-xyz"]["available"]
