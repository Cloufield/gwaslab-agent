"""L2 ops: winner's curse correction of effect sizes (delegates to ``gwaslab_agent.algorithm``)."""

from __future__ import annotations

from typing import Union

import numpy as np

from gwaslab_agent.algorithm.finemapping.winners_curse import winners_curse_correct


def wc_correct(
    beta: Union[float, np.ndarray],
    se: Union[float, np.ndarray],
    sig_level: float = 5e-8,
) -> Union[float, np.ndarray]:
    """Apply winner's curse correction (Zhong & Prentice 2008).

    Parameters
    ----------
    beta : float or np.ndarray
        Observed effect sizes.
    se : float or np.ndarray
        Standard errors.
    sig_level : float
        Significance threshold used for selection.

    Returns
    -------
    float or np.ndarray
        Corrected effect sizes.
    """
    return winners_curse_correct(beta, se, sig_level=sig_level)


def wc_correct_test(
    beta: Union[float, np.ndarray],
    se: Union[float, np.ndarray],
    sig_level: float = 5e-8,
) -> Union[float, np.ndarray]:
    """Apply winner's curse correction to variants passing ``sig_level`` (same estimator as ``wc_correct``).

    Parameters
    ----------
    beta : float or np.ndarray
        Observed effect sizes.
    se : float or np.ndarray
        Standard errors.
    sig_level : float
        Significance threshold used for selection.

    Returns
    -------
    float or np.ndarray
        Corrected effect sizes.
    """
    return winners_curse_correct(beta, se, sig_level=sig_level)
