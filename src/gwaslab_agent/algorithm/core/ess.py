"""Effective sample size formulas.
"""

from __future__ import annotations

import numpy as np


def metal_effective_sample_size(
    n_case: np.ndarray,
    n_control: np.ndarray,
) -> np.ndarray:
    r"""Compute METAL effective sample size for case-control studies.

Parameters
----------
n_case : numpy.ndarray
    Case counts per variant or study row.
n_control : numpy.ndarray
    Control counts per variant or study row.
Returns
-------
numpy.ndarray
    Effective sample sizes ``N_EFF``.

Notes
-----
$$
N_{\mathrm{eff}}=\frac{4}{1/N_{\mathrm{case}}+1/N_{\mathrm{control}}}.
$$

Use positive case and control counts for the same variant or study.
The scale equals the total count for a balanced design and decreases as
the case fraction moves away from one half.

References
----------
[Willer, Li & Abecasis (2010)](https://csg.sph.umich.edu/abecasis/publications/pdf/Bioinformatics.vol.26-pp.2190.pdf). METAL. Bioinformatics, 26(17), 2190–2191.
"""
    n_case = np.asarray(n_case, dtype=np.float64)
    n_control = np.asarray(n_control, dtype=np.float64)
    return 4.0 / (1.0 / n_case + 1.0 / n_control)
