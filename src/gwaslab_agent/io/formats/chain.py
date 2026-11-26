"""Read UCSC chain headers and ungapped alignment blocks."""

from dataclasses import dataclass
from itertools import islice

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.compress import open_text

CHAIN_SUFFIXES = (".chain.gz", ".chain")


@dataclass(frozen=True)
class ChainHeader:
    source: str
    source_size: int
    source_start: int
    source_end: int
    target: str
    target_size: int
    target_start: int
    target_end: int
    reverse: bool
    score: int
    chain_id: int


def read_chain_sequence_names(path, *, limit=None):
    """Return source and destination sequence names from UCSC chain headers in order."""
    try:
        stream = open_text(path)
    except FileNotFoundError as exc:
        raise InputError(f"Chain file not found: {path}") from exc
    with stream:
        headers = (fields for line in stream if (fields := line.split()) and fields[0] == "chain"
                   and len(fields) == 13)
        return [(fields[2], fields[7]) for fields in islice(headers, limit)]


def iter_chain_blocks(path):
    """Yield each header and its ungapped blocks as (source start, end, target start)."""
    header = None
    blocks = []
    line_number = 0
    has_chain = False
    try:
        with open_text(path) as stream:
            for line_number, line in enumerate(stream, 1):
                fields = line.split()
                if not fields or fields[0].startswith("#"):
                    continue
                if header is None:
                    token, score, source, s_size, s_strand, s_start, s_end, target, t_size, strand, t_start, t_end, cid = fields
                    if token != "chain" or s_strand != "+" or strand not in ("+", "-"):
                        raise ValueError("expected a chain header with valid strand fields")
                    source_size, source_pos, source_end = map(int, (s_size, s_start, s_end))
                    target_size, target_pos, target_end = map(int, (t_size, t_start, t_end))
                    if not (0 <= source_pos < source_end <= source_size and
                            0 <= target_pos < target_end <= target_size):
                        raise ValueError("invalid chain bounds")
                    header = ChainHeader(source, source_size, source_pos, source_end,
                                         target, target_size, target_pos, target_end,
                                         strand == "-", int(score), int(cid))
                    continue
                size, *gaps = map(int, fields)
                if size <= 0 or len(gaps) not in (0, 2) or any(gap < 0 for gap in gaps):
                    raise ValueError("invalid alignment block size or gap")
                blocks.append((source_pos, source_pos + size, target_pos))
                source_pos += size
                target_pos += size
                if gaps:
                    source_pos += gaps[0]
                    target_pos += gaps[1]
                    if source_pos >= header.source_end or target_pos >= header.target_end:
                        raise ValueError("alignment block exceeds chain bounds")
                    continue
                if (source_pos, target_pos) != (header.source_end, header.target_end):
                    raise ValueError("last alignment block does not reach the chain end")
                yield header, blocks
                header, blocks = None, []
                has_chain = True
        if header is not None:
            raise ValueError("truncated chain")
        if not has_chain:
            raise ValueError("no chains found")
    except (OSError, EOFError, UnicodeError, ValueError) as exc:
        raise InputError(f"Cannot read chain {path} at line {line_number}: {exc}") from exc
