"""L0 schema: the one parser for genomic regions ``CHR:START-END`` (1-based, inclusive)."""

from __future__ import annotations

import re

from gwaslab.common.errors import InputError

_REGION_RE = re.compile(r"^(?:chr)?([0-9]+|X|Y|MT|M)\s*:\s*([0-9][0-9,_]*)\s*-\s*([0-9][0-9,_]*)$", re.IGNORECASE)
_CHR_TO_NUMBER = {"X": 23, "Y": 24, "MT": 25, "M": 25}


def parse_region(region: str) -> tuple[int, int, int]:
    """Parse ``CHR:START-END`` into ``(chromosome number, start, end)``.

    Parameters
    ----------
    region : str
        Region such as ``"1:1000-2000"``, ``"chr6:25,000,000-34,000,000"`` or ``"X:1-500"``.
        Coordinates are 1-based and both ends are included. X, Y and MT map to 23, 24 and 25.

    Returns
    -------
    tuple of int
        ``(chrom, start, end)``.

    Raises
    ------
    InputError
        When the string is not ``CHR:START-END`` or ``START > END``.
    """
    if not isinstance(region, str):
        raise InputError(f"region must be a string CHR:START-END, got {type(region).__name__}")
    m = _REGION_RE.match(region.strip())
    if m is None:
        raise InputError(f"invalid region {region!r}; expected CHR:START-END, e.g. 1:1000000-2000000")
    chrom_text = m.group(1).upper()
    chrom = _CHR_TO_NUMBER[chrom_text] if chrom_text in _CHR_TO_NUMBER else int(chrom_text)
    start = int(m.group(2).replace(",", "").replace("_", ""))
    end = int(m.group(3).replace(",", "").replace("_", ""))
    if start > end:
        raise InputError(f"invalid region {region!r}: START is greater than END")
    return chrom, start, end


def format_region(chrom: int | str, start: int, end: int) -> str:
    """Format a region as ``CHR:START-END``.

    Parameters
    ----------
    chrom : int or str
        Chromosome.
    start : int
        First base (1-based, inclusive).
    end : int
        Last base (inclusive).

    Returns
    -------
    str
        The region string.
    """
    return f"{chrom}:{int(start)}-{int(end)}"
