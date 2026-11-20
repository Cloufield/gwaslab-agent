"""IOMixin: ``io`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from typing import TYPE_CHECKING
from gwaslab.common.registry import op
from typing import Optional
from typing import Dict
from typing import Any
from typing import List
from typing import Literal
from pathlib import Path
import pandas as pd
from gwaslab.analysis.pipcs import _read_pipcs
from gwaslab.schema.chromosomes import require_human

if TYPE_CHECKING:
    pass


def _prepare_export(data, *, extract, exclude, id_use, exclude_hla, hapmap3,
                    hla_start_mb, hla_end_mb, build, log):
    """Select variants for an export before passing the table to IO."""
    from gwaslab.io.files import read_text

    ids = {k: read_text(v).split() if v is not None and not isinstance(v, (list, tuple, set)) else v
           for k, v in (("extract", extract), ("exclude", exclude))}
    from gwaslab.ops.filter import _exclude, _extract, filter_region
    from gwaslab.ops.hapmap3 import get_hapmap3

    identifier = "SNPID" if id_use == "rsID" and id_use not in data else id_use
    if ids["extract"] is not None:
        data = _extract(data, ids["extract"], id_use=identifier, log=log)
    if ids["exclude"] is not None:
        data = _exclude(data, ids["exclude"], id_use=identifier, log=log)
    if exclude_hla:
        region = f"6:{int(hla_start_mb * 1e6)}-{int(hla_end_mb * 1e6)}"
        data = filter_region(data, region=region, keep=False, log=log)
    if hapmap3:
        data = get_hapmap3(data, build=build, log=log)
    file_prefix = ("hapmap3." if hapmap3 else "") + ("noMHC." if exclude_hla else "")
    return data, file_prefix


class IOMixin:
    """``io`` ops; mixed into ``Sumstats``."""

    @op(group="io", input="sumstats", output="value", topic="load_save")
    def history(self, *, as_pipeline: Optional[Path] = None) -> List[Dict[str, Any]]:
        """List the recorded steps (op, parameters, input fingerprints, timings, rows) of the sumstats.

Parameters
----------
as_pipeline : Path, optional
    Also write the steps as a pipeline YAML, replayable with ``gwaslab run``.

Returns
-------
list of dict
    One record per op call, oldest first (ARCHITECTURE.md §4.9).
"""
        from gwaslab.common.history import as_pipeline as to_pipeline
        from gwaslab.common.history import steps_of

        records = steps_of(self.meta)
        if as_pipeline is not None:
            import yaml

            Path(as_pipeline).write_text(yaml.safe_dump(to_pipeline(records), sort_keys=False), encoding="utf-8")
        return records

    @op(group="io", input="sumstats", output="table", needs=["SNPID", "CHR", "POS"], topic="finemap")
    def read_pipcs(
        self,
        *,
        prefix: str,
        group: Optional[str] = None,
        sep: str = ",",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Read PIP and credible set files of this study written by a fine-mapping run.

Parameters
----------
prefix : str
    Path of the result file; ``@`` in the file name loads every matching locus file.
group : str, optional
    Group label stored in the GROUP column.
sep : str
    Field separator of the files.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    PIP and credible set of each variant with SNPID, CHR and POS; also stored in ``pipcs``.
"""
        from gwaslab.io.table import write_table

        self.pipcs = _read_pipcs(self.data[["SNPID", "CHR", "POS"]], prefix=prefix,
                                 study=self.meta["gwaslab"]["study_name"], group=group, sep=sep,
                                 log=self.log)
        self.finemapping["pipcs"] = self.pipcs
        if out is not None:
            write_table(self.pipcs, out)
        return self.pipcs

    @op(group="io", input="sumstats", output="files", topic="load_save")
    def save(self,
             *,
             fmt: str,
             out: Path,
             tab_fmt: Literal["tsv", "csv", "parquet"] = "tsv",
             gzip: bool = True,
             bgzip: bool = False,
             tabix: bool = False,
             md5sum: bool = False,
             extract: Optional[Path] = None,
             exclude: Optional[Path] = None,
             id_use: Literal["rsID", "SNPID"] = "rsID",
             hapmap3: bool = False,
             exclude_hla: bool = False,
             hla_start_mb: float = 25.0,
             hla_end_mb: float = 34.0,
             build: Optional[str] = None,
             sample_size: Optional[float] = None,
             include_status: bool = True,
             legacy_status: bool = False,
             write_log: bool = True,
             cols: Optional[List[str]] = None,
             float_formats: Optional[Dict[str, str]] = None,
             xymt_number: bool = False,
             xymt: Optional[List[str]] = None,
             chr_prefix: str = "",
             ssf_meta: bool = False,
             gwas_ssf_path: Optional[Path] = None,
             partition_cols: Optional[List[str]] = None,
             compression: str = "zstd",
             verbose: bool = True) -> Dict[str, Path]:
        """Write the sumstats to files in a formatbook format or as GSF.

Parameters
----------
fmt : str
    ``gsf`` (parquet with meta, the format the CLI passes between steps) or a formatbook
    format (``gwaslab``, ``ldsc``, ``ssf``, ``vcf``, ``bed``, ``vep``, ``annovar``, ...;
    ``gwaslab list formats``).
out : Path
    For ``gsf``: the output file (``.gsf`` is appended when missing) or, with
    ``partition_cols``, a directory. Otherwise the path prefix: files are named
    ``<out>.<fmt>.<tab_fmt>[.gz]``.
tab_fmt : {"tsv", "csv", "parquet"}
    Table layout for formatbook formats other than vcf, bed, vep and annovar.
gzip : bool
    Gzip-compress tabular output (level 6).
bgzip : bool
    BGzip-compress output (vcf, bed-like formats).
tabix : bool
    Write a tabix index for bgzipped output.
md5sum : bool
    Write an MD5 checksum file of the compressed output.
extract : Path, optional
    File with variant IDs (``id_use``) to keep.
exclude : Path, optional
    File with variant IDs (``id_use``) to drop.
id_use : {"rsID", "SNPID"}
    Identifier column read by ``extract`` and ``exclude``; SNPID when rsID is absent.
hapmap3 : bool
    Keep only HapMap3 SNPs.
exclude_hla : bool
    Drop variants in the HLA region on chromosome 6.
hla_start_mb : float
    Start of the HLA region in Mb.
hla_end_mb : float
    End of the HLA region in Mb.
build : str, optional
    Genome build written to the output metadata; the object's build by default.
sample_size : float, optional
    Sample size written as column N when N is missing.
include_status : bool
    Write the STATUS column.
legacy_status : bool
    Write STATUS as v4 7-digit codes instead of v5 codes (also for ``gsf``); both load back.
write_log : bool
    Write a companion ``.log`` file next to the output.
cols : list of str, optional
    Extra columns to write in tabular formats.
float_formats : dict of str to str, optional
    Per-column Python format strings (``{"BETA": "{:.6f}"}``).
xymt_number : bool
    Write sex and mitochondrial chromosomes as numbers (23, 24, 25).
xymt : list of str, optional
    Labels of X, Y and MT when ``xymt_number`` is False; from the species by default.
chr_prefix : str
    Prefix added to chromosome names (``chr``).
ssf_meta : bool
    Write the GWAS-SSF metadata YAML next to an ``ssf`` output.
gwas_ssf_path : Path, optional
    ``gwas-ssf`` executable used to validate ``ssf`` output.
partition_cols : list of str, optional
    GSF only: write a parquet dataset partitioned by these columns.
compression : str
    GSF only: parquet codec (``zstd``, ``snappy``, ``gzip``, ``brotli``, ``lz4``).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    Written files: ``sumstats`` (the main file) and sidecars such as ``log``,
    ``md5sum``, ``tbi`` and ``meta``.
"""
        from gwaslab.io import write_sumstats
        from gwaslab.io.sumstats import write_mapped_sumstats
        from gwaslab.schema.status import frame_for_output
        from gwaslab.analysis.validate_ssf import validate_ssf_output
        if fmt == "gsf":
            written = write_sumstats(out, frame_for_output(self.data, legacy_status=legacy_status, log=self.log),
                                     format="gsf", metadata=self.meta, partition_cols=partition_cols,
                                compression=compression, log=self.log)
            return {"sumstats": Path(written)}
        require_human(self.species, "save", hapmap3=hapmap3, exclude_hla=exclude_hla)
        output_build = self.build if build is None else build
        data, file_prefix = _prepare_export(
            self.data, extract=extract, exclude=exclude, id_use=id_use, exclude_hla=exclude_hla,
            hapmap3=hapmap3, hla_start_mb=hla_start_mb, hla_end_mb=hla_end_mb, build=output_build, log=self.log,
        )
        files = write_mapped_sumstats(
            out, data, format=fmt, prefix=True, tab_fmt=tab_fmt, cols=cols, name_prefix=file_prefix, build=output_build,
            n=sample_size, no_status=not include_status, legacy_status=legacy_status, output_log=write_log,
            float_formats=float_formats, xymt_number=xymt_number, xymt=xymt, chr_prefix=chr_prefix, metadata=self.meta,
            ssfmeta=ssf_meta, md5sum=md5sum, gzip=gzip, bgzip=bgzip, tabix=tabix,
            chromosomes=getattr(self, "chromosomes", None), log=self.log,
        )
        if fmt == "ssf":
            validate_ssf_output(files["sumstats"], gwas_ssf_path=gwas_ssf_path, log=self.log)
        return files

    def to_format(self, path: str, fmt: str = "gwaslab", **kwargs: Any) -> Dict[str, Path]:
        """Write the sumstats in a formatbook format; calls :meth:`save` (v4 name)."""
        renamed = {"ssfmeta": "ssf_meta", "output_log": "write_log", "n": "sample_size"}
        for old, new in renamed.items():
            if old in kwargs:
                kwargs[new] = kwargs.pop(old)
        if "no_status" in kwargs:
            kwargs["include_status"] = not kwargs.pop("no_status")
        if "hla_range" in kwargs:
            kwargs["hla_start_mb"], kwargs["hla_end_mb"] = kwargs.pop("hla_range")
        return self.save(fmt=fmt, out=path, **kwargs)

    def to_gsf(self, path: str, partition_cols: Optional[List[str]] = None,
               compression: str = "zstd", verbose: bool = True) -> Dict[str, Path]:
        """Write the sumstats as GSF; calls :meth:`save` with ``fmt="gsf"`` (v4 name)."""
        with self.log.muted_if(not verbose):
            return self.save(fmt="gsf", out=path, partition_cols=partition_cols,
                             compression=compression, verbose=verbose)
