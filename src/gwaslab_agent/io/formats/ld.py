"""Physical codecs for variant-correlation matrices and PLINK order files."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.files import stage_output
from gwaslab_agent.io.formats.compress import open_text
from gwaslab_agent.io.formats.matrix import read_matrix, subset_matrix
from gwaslab_agent.io.formats.parquet import read_parquet_table, write_parquet
from gwaslab_agent.schema.genomic import GenomicMetadata, MetadataSource


@dataclass(frozen=True)
class VariantCorrelation:
    """Matrix with ordered variants and an explicit correlation statistic."""

    values: object
    variants: pd.DataFrame
    statistic: str
    method: str | None = None
    allele_coding: str | None = None
    metadata: GenomicMetadata | None = None

    def __post_init__(self) -> None:
        if self.statistic not in ("r", "r2"):
            raise InputError(f"Unsupported LD statistic {self.statistic!r}")
        if self.values.shape != (len(self.variants), len(self.variants)):
            raise InputError("LD matrix dimensions disagree with the ordered variants")

    def subset(self, indices):
        """Return an ordered subset on both axes and on the variant table."""
        return VariantCorrelation(subset_matrix(self.values, indices),
                                  self.variants.iloc[indices].reset_index(drop=True),
                                  self.statistic, self.method, self.allele_coding, self.metadata)


def read_plink_ld(path, variants: pd.DataFrame, *, id_column: str, layout="square", precision=None,
                  vars_path=None, allele_coding=None, metadata=None) -> VariantCorrelation:
    """Read PLINK 2 LD and order the supplied variant metadata with its .vars file."""
    path = Path(path)
    stem = path.name.removesuffix(".zst").removesuffix(".bin")
    base, _, extension = stem.rpartition(".")
    if extension not in ("vcor1", "vcor2"):
        raise InputError(f"Expected PLINK 2 .vcor1 or .vcor2 matrix: {path}")
    if extension == "vcor1" and allele_coding not in ("ref", "major"):
        raise InputError("Specify allele_coding='ref' or 'major' for a signed PLINK 2 LD matrix")
    if vars_path is None:
        vars_path = path.with_name(f"{path.name.removesuffix('.zst')}.vars")
    with open_text(vars_path) as stream:
        ids = pd.Index([line.strip() for line in stream if line.strip()], name=id_column)
    if ids.has_duplicates:
        raise InputError(f"Duplicate IDs in {vars_path}")
    if id_column not in variants.columns:
        raise InputError(f"LD variant metadata requires an {id_column!r} column")
    variants = variants.assign(**{id_column: variants[id_column].astype("string")}).set_index(id_column)
    if variants.index.has_duplicates:
        raise InputError(f"Duplicate IDs in LD variant metadata column {id_column!r}")
    missing = ids.difference(variants.index)
    if len(missing):
        raise InputError(f"LD variants missing from the supplied metadata: {', '.join(missing[:5])}")
    values = read_matrix(path, layout=layout, precision=precision, size=len(ids))
    method = base.rsplit(".", 1)[-1]
    return VariantCorrelation(values, variants.loc[ids].reset_index(),
                              "r" if extension == "vcor1" else "r2",
                              method if method in ("phased", "unphased") else None, allele_coding, metadata)


def write_ld_bundle(path, ld: VariantCorrelation) -> None:
    """Write an ordered, versioned LD bundle using an atomic file replacement."""
    import json
    from dataclasses import asdict
    from zipfile import ZipFile

    import numpy as np
    import pyarrow as pa
    from scipy import sparse

    path = Path(path)
    sparse_matrix = sparse.issparse(ld.values)
    manifest = {
        "version": 1, "statistic": ld.statistic, "method": ld.method,
        "allele_coding": ld.allele_coding,
        "sources": [asdict(item) for item in ld.metadata.sources] if ld.metadata else None,
        "matrix": "matrix.npz" if sparse_matrix else "matrix.npy",
    }
    with stage_output(path) as staging:
        with ZipFile(staging, "w") as bundle:
            bundle.writestr("manifest.json", json.dumps(manifest))
            with bundle.open("variants.parquet", "w", force_zip64=True) as stream:
                write_parquet(pa.Table.from_pandas(ld.variants, preserve_index=False), stream)
            with bundle.open(manifest["matrix"], "w", force_zip64=True) as stream:
                if sparse_matrix:
                    sparse.save_npz(stream, ld.values)
                else:
                    np.save(stream, ld.values, allow_pickle=False)


def read_ld_bundle(path) -> VariantCorrelation:
    """Read an LD bundle without changing the representation of a sparse matrix."""
    import json
    from zipfile import BadZipFile, ZipFile

    import numpy as np
    from scipy import sparse

    try:
        with ZipFile(path) as bundle:
            manifest = json.loads(bundle.read("manifest.json"))
            if manifest.get("version") != 1 or manifest.get("matrix") not in ("matrix.npz", "matrix.npy"):
                raise InputError(f"Unsupported LD bundle format: {path}")
            with bundle.open(manifest["matrix"]) as stream:
                values = sparse.load_npz(stream) if manifest["matrix"] == "matrix.npz" else np.load(
                    stream, allow_pickle=False,
                )
            with bundle.open("variants.parquet") as stream:
                variants = read_parquet_table(stream).to_pandas()
    except (BadZipFile, KeyError, ValueError) as exc:
        raise InputError(f"Cannot decode LD bundle {path}: {exc}") from exc
    sources = manifest.get("sources")
    metadata = GenomicMetadata.resolve(*(MetadataSource(**item) for item in sources)) if sources is not None else None
    return VariantCorrelation(values, variants, manifest["statistic"], manifest.get("method"),
                              manifest.get("allele_coding"), metadata)
