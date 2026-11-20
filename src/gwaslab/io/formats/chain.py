"""Chain file I/O module for gwaslab.

This module provides utilities for working with chain files used in liftover operations.
"""

# Chain file suffix definitions
CHAIN_SUFFIXES = (".chain.gz", ".chain")



def read_chain_sequence_names(path, *, limit=None):
    """Return target and query sequence names from UCSC chain headers in order."""
    from itertools import islice

    from gwaslab.io.formats.compress import open_text

    with open_text(path) as stream:
        headers = (line.split() for line in stream if line.startswith("chain "))
        return [(fields[2], fields[7]) for fields in islice(headers, limit) if len(fields) == 13]
