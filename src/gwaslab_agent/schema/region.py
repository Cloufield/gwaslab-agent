"""L0 schema: the one parser for genomic regions ``CHR:START-END`` (1-based, inclusive)."""

from __future__ import annotations

import re
from dataclasses import dataclass

from typing import Optional

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.schema.chromosomes import chromosome_words

_REGION_RE = re.compile(r"^(?:chr)?([0-9]+|[A-Z][A-Z0-9]*)\s*:\s*([0-9][0-9,_]*)\s*-\s*([0-9][0-9,_]*)$",
                        re.IGNORECASE)


@dataclass(frozen=True)
class GenomicInterval:
    """A contig label and its zero-based, half-open interval."""

    contig: str
    start: int
    end: int

    def __post_init__(self) -> None:
        if not self.contig or self.start < 0 or self.end < self.start:
            raise InputError(f"Invalid interval {self.contig}:{self.start}-{self.end}")

    @classmethod
    def from_inclusive(cls, contig: int | str, start: int, end: int) -> "GenomicInterval":
        """Convert a one-based inclusive region to half-open coordinates."""
        if start < 1 or end < start:
            raise InputError(f"Invalid one-based region {contig}:{start}-{end}")
        return cls(str(contig), start - 1, end)

    @classmethod
    def parse(cls, region: str) -> "GenomicInterval":
        """Parse an inclusive region while preserving the caller's contig label."""
        match = re.fullmatch(r"([^:\s]+)\s*:\s*([0-9][0-9,_]*)\s*-\s*([0-9][0-9,_]*)", region.strip())
        if match is None:
            raise InputError(f"Invalid region {region!r}; expected CONTIG:START-END")
        contig, start, end = match.groups()
        return cls.from_inclusive(contig, int(start.replace(",", "").replace("_", "")),
                                  int(end.replace(",", "").replace("_", "")))

    def as_inclusive(self) -> tuple[str, int, int]:
        """Return the corresponding one-based interval."""
        if self.start == self.end:
            raise InputError("An empty interval has no inclusive representation")
        return self.contig, self.start + 1, self.end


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
