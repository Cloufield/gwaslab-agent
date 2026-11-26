"""Allele string operations.
"""

from __future__ import annotations

_COMPLEMENT = str.maketrans({"A": "T", "T": "A", "C": "G", "G": "C"})


def reverse_complement(allele: str) -> str:
    """Return the reverse-complement of a nucleotide allele string.

Parameters
----------
allele : str
    Allele sequence using A/C/G/T (case preserved through translation).
Returns
-------
str
    Reverse-complemented allele.

Notes
-----
    Orchestration in ``qc.qc_fix_sumstats`` and ``hm.hm_harmonize_sumstats``
    delegates here.
"""
    return allele[::-1].translate(_COMPLEMENT)


# From BioPython: https://github.com/biopython/biopython/blob/c5a6b1374267d769b19c1022b4b45472316e78b4/Bio/Seq.py#L36
def _maketrans(complement_mapping: dict[str, str]) -> bytes:
    """Make a python string translation table.

    Arguments:
     - complement_mapping - a dictionary.

    Returns a translation table (a bytes object of length 256) for use with
    the python string's translate method.

    Compatible with lower case and upper case sequences.
"""
    keys = "".join(complement_mapping.keys()).encode("ASCII")
    values = "".join(complement_mapping.values()).encode("ASCII")

    return bytes.maketrans(keys + keys.lower(), values + values.lower())
