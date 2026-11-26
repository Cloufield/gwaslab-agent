"""AnalysisMixin: ``analysis`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group).

The ops live in one mixin per analysis family (``analysis_variants``, ``analysis_ldsc``,
``analysis_finemap``, ``analysis_gene_score``); their qualnames stay ``Sumstats.<op>``.
"""

from gwaslab_agent.sumstats.mixins.analysis_finemap import FinemapMixin
from gwaslab_agent.sumstats.mixins.analysis_gene_score import GeneScoreMixin
from gwaslab_agent.sumstats.mixins.analysis_ldsc import LdscMixin
from gwaslab_agent.sumstats.mixins.analysis_variants import VariantAnalysisMixin


class AnalysisMixin(VariantAnalysisMixin, LdscMixin, FinemapMixin, GeneScoreMixin):
    """``analysis`` ops; mixed into ``Sumstats``."""
