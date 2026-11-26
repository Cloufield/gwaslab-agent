"""Public LD file operations."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from gwaslab_agent.io.registry import resolve_format

if TYPE_CHECKING:
    import pandas as pd
    from gwaslab_agent.io.formats.ld import VariantCorrelation
    from gwaslab_agent.schema.genomic import GenomicMetadata


def read_ld(
    path: str | Path, *, variants: pd.DataFrame | None = None, id_column: str = "SNPID",
    statistic: str | None = None, allele_coding: str | None = None,
    layout: str = "square", precision: int | None = None, vars_path: str | Path | None = None,
    metadata: GenomicMetadata | None = None, format: str | None = None,
) -> VariantCorrelation:
    """Read a native LD bundle or an external matrix in variant order.

    PLINK 2 matrices use the supplied variant table and their .vars order file.
    Other external matrices use the supplied table's row order and require a
    statistic declaration. Signed external matrices also require allele coding.
    """
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.io.formats.ld import VariantCorrelation, read_ld_bundle, read_plink_ld
    from gwaslab_agent.io.formats.matrix import read_matrix

    path = Path(path)
    format = resolve_format(path, "ld", format)
    if format == "bundle":
        return read_ld_bundle(path)
    if variants is None:
        raise InputError("External LD matrices require ordered variant metadata")
    if format == "plink2":
        return read_plink_ld(path, variants, id_column=id_column, layout=layout,
                             precision=precision, vars_path=vars_path, allele_coding=allele_coding, metadata=metadata)
    if statistic == "r" and not allele_coding:
        raise InputError("Specify the counted allele convention for a signed LD matrix")
    values = read_matrix(path, fmt={"text": "txt", "binary": "bin"}.get(format, format),
                         layout=layout, precision=precision, size=len(variants))
    return VariantCorrelation(values, variants.reset_index(drop=True), statistic,
                              allele_coding=allele_coding, metadata=metadata)


def write_ld(path: str | Path, ld: VariantCorrelation, *, format: str = "bundle") -> None:
    """Write a versioned LD bundle containing the matrix and ordered variants."""
    from gwaslab_agent.io.formats.ld import write_ld_bundle

    resolve_format(path, "ld", format, writing=True)
    write_ld_bundle(path, ld)
