"""Op-layer data for plots (ARCHITECTURE.md §3 L3 viz rule 3): statistics and file reads a
plot needs, done before ``gwaslab_agent.viz`` draws. Used by the ``Sumstats`` plot ops and by
``gl.plot_panels`` (``gwaslab_agent.api.panels``).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log

RegionTuple = Tuple[int, int, int]


def ld_block_for_region(sumstats: pd.DataFrame, vcf: str, region: RegionTuple, *,
                        highlight: Optional[Sequence[str]] = None, species: Optional[str] = None,
                        log: Log, verbose: bool = True):
    """Compute LD of ``region`` from ``vcf`` and lay it out for the ``ld_block`` layers."""
    from gwaslab_agent.ops.filter import filter_region
    from gwaslab_agent.ops.ld import get_ld_matrix_from_vcf
    from gwaslab_agent.schema.region import format_region
    from gwaslab_agent.viz.prepare.ld_block import ld_block_data

    missing = [c for c in ("CHR", "POS", "EA", "NEA") if c not in sumstats.columns]
    if missing:
        raise InputError(f"an LD block needs column(s) {', '.join(missing)} in the sumstats")
    text = format_region(*region)
    matched, ld = get_ld_matrix_from_vcf(sumstats, vcf_path=vcf, region=text, species=species, log=log)
    with log.muted():
        in_region = filter_region(sumstats, region=text, species=species, log=log)
    if np.size(ld) == 0 or len(in_region) == 0:
        raise UsageError(f"no variants of {text} were found in {vcf}")
    return ld_block_data(in_region, matched, ld, xspan=(region[1], region[2]), highlight=highlight)


def _gene_build(build: Optional[str]) -> Optional[str]:
    """``19``/``38`` for the bundled gene and recombination resources (37 is 19); None otherwise."""
    b = None if build is None else str(build)
    return {"19": "19", "37": "19", "38": "38"}.get(b)


def region_genes(region: tuple, gtf: Optional[Path], build: Optional[str], *, log: Any, verbose: bool = True, species: Optional[str] = None):
    """Gene table of ``region`` from ``gtf`` or the default Ensembl annotation of ``build``.

    Used by ``plot_region`` and ``SumstatsMulti.plot_stacked``. Returns None (with a
    warning) when no GTF is given and the build is unknown.
    """
    from gwaslab_agent.io.formats.regional import gene_table, read_gene_table

    if gtf is not None:
        return read_gene_table(gtf, region, protein_coding_only=True, species=species, log=log)
    build = _gene_build(build)
    if build is None:
        log.warning("Genome build is unknown; no gene track (pass build= or gtf=, or set_build()).",
                    verbose=verbose)
        return None
    from gwaslab_agent.reference.gene_annotation import get_gtf
    from gwaslab_agent.schema.chromosomes import get_number_to_chr

    log.write(f" -Loading Ensembl genes for build {build}", verbose=verbose)
    if (species or "homo sapiens") not in ("homo sapiens", "human"):
        log.warning(f"No default gene annotation for {species}; no gene track (pass gtf=).", verbose=verbose)
        return None
    table = get_gtf(chrom=get_number_to_chr()[region[0]], build=build, source="ensembl")
    return gene_table(table, region, protein_coding_only=True)


def region_recombination(region: tuple, build: Optional[str], *, log: Any, verbose: bool = True):
    """Recombination rate in ``region`` from the HapMap genetic map of ``build`` (None: build unknown)."""
    from gwaslab_agent.io.formats.regional import recombination_table

    build = _gene_build(build)
    if build is None:
        log.warning("Genome build is unknown; no recombination rate (pass build= or set_build()).", verbose=verbose)
        return None
    from gwaslab_agent.reference.common_data import get_recombination_rate

    log.write(f" -Loading recombination map for build {build}", verbose=verbose)
    return recombination_table(get_recombination_rate(chrom=region[0], build=build), region)
