"""Principal component analysis on the complete sample for selected traits."""

from typing import NamedTuple

import pandas as pd

from gwaslab_agent.algorithm.core.phenotype import standardized_svd
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.schema.samples import sample_keys


class PhenotypePCA(NamedTuple):
    scores: pd.DataFrame
    loadings: pd.DataFrame
    variance: pd.DataFrame
    scaling: pd.DataFrame


def phenotype_pca(frame, fields, components=None):
    """Return keyed scores, trait loadings, explained variance and scaling."""
    complete = frame.dropna(subset=fields)
    try:
        scores, loadings, variance, fraction, center, scale = standardized_svd(complete[fields], components)
    except ValueError as exc:
        raise InputError(str(exc)) from exc
    pcs = [f"PC{i + 1}" for i in range(len(variance))]
    keyed = complete[sample_keys(frame)].reset_index(drop=True).join(pd.DataFrame(scores, columns=pcs))
    return PhenotypePCA(
        keyed,
        pd.DataFrame(loadings, columns=pcs, index=pd.Index(fields, name="TRAIT")),
        pd.DataFrame({"PC": pcs, "VARIANCE": variance, "FRACTION": fraction}),
        pd.DataFrame({"TRAIT": fields, "MEAN": center, "SD": scale}),
    )
