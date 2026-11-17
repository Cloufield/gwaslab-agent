"""L0 schema: the one parser for genomic regions ``CHR:START-END`` (1-based, inclusive)."""

from __future__ import annotations

import re

from typing import Optional

from gwaslab.common.errors import InputError
from gwaslab.schema.chromosomes import chromosome_words

_REGION_RE = re.compile(r"^(?:chr)?([0-9]+|[A-Z][A-Z0-9]*)\s*:\s*([0-9][0-9,_]*)\s*-\s*([0-9][0-9,_]*)$",
                        re.IGNORECASE)


def parse_region(region: str, species: Optional[str] = None) -> tuple[int, int, int]:
    """Parse ``CHR:START-END`` into ``(chromosome number, start, end)``.

    Parameters
    ----------
    region : str
        Region such as ``"1:1000-2000"``, ``"chr6:25,000,000-34,000,000"`` or ``"X:1-500"``.
        Coordinates are 1-based and both ends are included. Named chromosomes map to the
        numbers of ``species`` (human X, Y, MT -> 23, 24, 25; chicken Z -> 29).
    species : str, optional
        Species whose chromosome names are read (``schema.chromosomes``); human by default.

    Returns
    -------
    tuple of int
        ``(chrom, start, end)``.

    Raises
    ------
    InputError
        When the string is not ``CHR:START-END``, the chromosome is not one of ``species``
        or ``START > END``.
    """
    if not isinstance(region, str):
        raise InputError(f"region must be a string CHR:START-END, got {type(region).__name__}")
    m = _REGION_RE.match(region.strip())
    if m is None:
        raise InputError(f"invalid region {region!r}; expected CHR:START-END, e.g. 1:1000000-2000000")
    chrom_text = m.group(1).upper()
    if chrom_text.isdigit():
        chrom = int(chrom_text)
    else:
        words = chromosome_words(species)
        if chrom_text not in words:
            raise InputError(f"invalid region {region!r}: no chromosome {m.group(1)!r} in {species or 'homo sapiens'}")
        chrom = words[chrom_text]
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
