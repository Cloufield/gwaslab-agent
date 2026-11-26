"""Track region conversion from 1-based closed to 0-based half-open coordinates."""

from gwaslab_agent.io.formats.tracks import _flanked_0based


def test_flanked_0based_is_half_open():
    # 1-based bases 100..200 are 0-based [99, 200): 101 bases, end exclusive.
    assert _flanked_0based((1, 100, 200), 0) == (99, 200)
    # A 10% flank of the 100-base span adds 10 on each side.
    assert _flanked_0based((1, 100, 200), 0.1) == (89, 210)
    assert _flanked_0based((1, 1, 1), 0) == (0, 1)
    assert _flanked_0based((1, 5, 105), 1) == (0, 205)
