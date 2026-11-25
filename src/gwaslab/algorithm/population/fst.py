"""Population genetics statistics.
"""

from __future__ import annotations


def fst_from_allele_frequencies(p_1: float, p_2: float) -> float:
    r"""Compute Nei's G_ST between two populations from allele frequencies.

Parameters
----------
p_1 : float
    Allele frequency in population 1.
p_2 : float
    Allele frequency in population 2.
Returns
-------
float
    G_ST estimate in [0, 1] for valid inputs with ``ht > 0``. GWASLab
    reports it as F_ST.

Notes
-----
$$
F_{ST}=\frac{H_T-H_S}{H_T},\quad
H_T=2\bar p(1-\bar p),\quad
H_S=\tfrac12\sum_{i=1}^2 2p_i(1-p_i).
$$

Use frequencies $p_1,p_2$ for the same allele in the two populations,
with $\bar p=(p_1+p_2)/2$. This is an equally weighted
heterozygosity ratio on the supplied frequencies: Nei's $G_{ST}$ for two
populations, an estimator of Wright's $F_{ST}$ that applies no
sample-size correction. A zero $H_T$ gives NaN.

References
----------
[Nei (1973)](https://pubmed.ncbi.nlm.nih.gov/4519626/). Analysis of gene diversity in subdivided populations. PNAS, 70(12), 3321–3323.
"""
    alt_sum = p_1 + p_2
    ref_sum = (1.0 - p_1) + (1.0 - p_2)
    if alt_sum == 0 or ref_sum == 0:
        return float("nan")
    # This is (p_1 - p_2)^2 / (alt_sum * ref_sum), without subtracting heterozygosities.
    difference = p_1 - p_2
    return (difference / alt_sum) * (difference / ref_sum)
