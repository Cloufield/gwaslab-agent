"""STATUS is read and written by field name only (ARCHITECTURE §8 step 18 phase 6).

Outside ``schema/status`` no code may do digit arithmetic on STATUS or use the removed v4
helpers; ops use ``status.is_`` / ``status.get`` / ``write_status`` and the presets.
"""
import re
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "src" / "gwaslab_agent"
V4_HELPERS = re.compile(r"\b(vchange_status|status_match|match_status|set_status_digit|set_status_build|"
                        r"copy_status|get_status_prefix|get_status_suffix|_extract_status_digit|_pl_vchange_status|"
                        r"_pl_status_steps|shadow_set|_STATUS5)\b")
DIGIT_MATH = re.compile(r"""(STATUS["']?\]|\[status\w*\]|status_(vals|int|series))\)?\s*(//|%)""")


def _offenders(pattern):
    out = []
    for path in SRC.rglob("*.py"):
        if "schema/status" in path.as_posix():
            continue
        for i, line in enumerate(path.read_text().splitlines(), 1):
            if pattern.search(line.split("#")[0]):
                out.append(f"{path.relative_to(SRC)}:{i}: {line.strip()}")
    return out


def test_no_v4_status_helpers_outside_schema():
    assert not _offenders(V4_HELPERS)


def test_no_digit_arithmetic_on_status():
    assert not _offenders(DIGIT_MATH)
