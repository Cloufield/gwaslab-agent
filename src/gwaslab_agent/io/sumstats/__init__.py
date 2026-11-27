"""Data and metadata I/O for summary statistics."""

from pathlib import Path
from typing import NamedTuple

import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.io.files import publish_new_files, replace_fileset
from gwaslab_agent.io.registry import resolve_format
from gwaslab_agent.io.table import write_table


class SumstatsData(NamedTuple):
    """A summary-statistics table and the study metadata stored with it."""

    data: pd.DataFrame
    metadata: dict


def read_sumstats(path, *, format=None, columns=None, filters=None, build=None, species=None,
                  ancestry=None, log=None, **options) -> SumstatsData:
    """Read GSF or map an external GWAS file to standard study columns."""
    from gwaslab_agent.common.errors import UsageError
    from gwaslab_agent.io.sumstats.gsf import read_gsf
    from gwaslab_agent.io.sumstats.load import _preformat

    format = resolve_format(path, "sumstats", format)
    log = log if log is not None else Log(verbose=False)
    if filters is not None and not isinstance(filters, str):
        raise UsageError(f"filters must be a filter string such as 'P < 5e-8', not {type(filters).__name__}")
    if format == "gsf":
        data, meta = read_gsf(path, columns=columns, filters=filters, log=log, **options)
        if any((species, build, ancestry)):
            meta = _study_metadata(meta, path, species, build, ancestry)
        return SumstatsData(data, meta or {})
    if filters is not None:
        raise UsageError("Predicate filters require GSF input")
    storage = format if format in ("csv", "parquet") else "tsv"
    mapping = "gwaslab" if format == "parquet" else "auto" if format in ("csv", "tsv") else format
    meta = _external_metadata(path, mapping, log)
    meta = _study_metadata(meta, path, species, build, ancestry, study=options.get("study"))
    study = meta.get("gwaslab", {})
    input_species = study.get("species")
    if input_species is None or input_species.lower() == "unknown":
        input_species = species or "homo sapiens"
    data = _preformat(str(path), fmt=mapping, tab_fmt=storage, include=columns, log=log,
                      build=study.get("genome_build"), species=input_species, **options)
    return SumstatsData(data, meta)


def _external_metadata(path, mapping, log):
    """The GWAS Catalog ``<file>-meta.yaml`` sidecar, when there is one.

    For GWAS-SSF a broken sidecar is an error; for other mappings it is skipped with a warning.
    """
    import yaml

    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.io.files import read_text

    path = Path(path)
    sidecar = path.with_name(path.name + "-meta.yaml")
    if not sidecar.is_file():
        return {}
    try:
        meta = yaml.safe_load(read_text(sidecar))
        if not isinstance(meta, dict):
            raise InputError(f"Invalid GWAS-SSF metadata in {sidecar}")
    except (yaml.YAMLError, InputError) as exc:
        if mapping == "ssf":
            raise exc if isinstance(exc, InputError) else InputError(
                f"Cannot parse GWAS-SSF metadata in {sidecar}") from exc
        log.warning(f"Ignoring {sidecar}: not a GWAS Catalog metadata file")
        return {}
    return meta


def sidecar_build(path, build, log):
    """``build``, or the genome build its GWAS Catalog ``-meta.yaml`` declares when ``build`` is unknown.

    A sidecar that does not parse is skipped with a warning, whatever ``fmt`` is.
    """
    if not isinstance(path, str) or str(build) not in ("99", "None"):
        return build
    meta = _external_metadata(path, None, log)
    declared = _study_metadata(meta, path, None, None, None).get("gwaslab", {}).get("genome_build") if meta else None
    if declared and str(declared) != "99":
        log.write(f" -Genome build {declared} from {Path(path).name}-meta.yaml")
        return str(declared)
    return build


def _study_metadata(meta, path, species, build, ancestry, *, study=None):
    from gwaslab_agent.schema.genomic import GenomicMetadata, MetadataSource

    meta = dict(meta or {})
    original = dict(meta.get("gwaslab") or {})
    if not original and not any((species, build, ancestry, study, meta.get("genome_assembly"))):
        return meta
    declared_build = original.get("genome_build") or meta.get("genome_assembly")
    declared_species = original.get("species")
    if str(declared_species).lower() == "unknown":
        declared_species = None
    resolved = GenomicMetadata.resolve(
        MetadataSource(str(path), declared_species or species or "homo sapiens", declared_build, original.get("ancestry")),
        MetadataSource("caller", species, build, ancestry),
    )
    if not original.get("genome_build") and resolved.build:
        original["genome_build"] = build or resolved.build.code
    for key, value in (("species", species), ("ancestry", ancestry), ("study_name", study)):
        if value is not None and str(original.get(key)).lower() in ("none", "unknown", ""):
            original[key] = value
    if original:
        meta["gwaslab"] = original
    return meta


def write_sumstats(path, data, *, format=None, metadata=None, log=None, **options):
    """Write standard study columns to GSF or an external file format."""
    from gwaslab_agent.io.sumstats.gsf import write_gsf

    path = Path(path)
    if isinstance(data, SumstatsData):
        metadata = data.metadata if metadata is None else metadata
        data = data.data
    format = resolve_format(path, "sumstats", format, writing=True)
    log = log if log is not None else Log(verbose=False)
    if format == "gsf":
        return Path(write_gsf(data, path=path, meta=metadata, log=log, **options))
    if format in ("csv", "tsv", "parquet"):
        return write_table(data, path, format=format, **options)
    basename = path.name
    compressed = path.suffix.lower() in (".gz", ".bgz", ".bgzf")
    if compressed:
        basename = path.stem
    options.setdefault("tab_fmt", "csv" if basename.endswith(".csv") else
                       "parquet" if basename.endswith(".parquet") else "tsv")
    options.setdefault("gzip", compressed)
    if format == "vcf":
        data, metadata = _prepare_vcf_export(data, metadata, options)
    if format in ("vcf", "bed", "vep", "annovar") and compressed:
        options.setdefault("bgzip", True)
    return write_mapped_sumstats(path, data, format=format, metadata=metadata, log=log, **options)["sumstats"]


def _prepare_vcf_export(data, metadata, options):
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.schema.genomic import GenomicMetadata, MetadataSource
    from gwaslab_agent.schema.status import new_status

    metadata = dict(metadata or {})
    study = dict(metadata.get("gwaslab") or {})
    species = study.get("species", "homo sapiens")
    resolved = GenomicMetadata.resolve(
        MetadataSource("study", species, study.get("genome_build")),
        MetadataSource("caller", build=options.pop("build", None)),
    )
    if resolved.build is None or resolved.build.species != "homo sapiens":
        raise InputError("GWAS-VCF export requires a supported human assembly")
    options["build"] = resolved.build.code
    study.setdefault("study_name", "Study_1")
    study.setdefault("study_type", "Unknown")
    metadata["gwaslab"] = study
    if "STATUS" not in data.columns:
        data = data.assign(STATUS=new_status(data.index).array)
    return data, metadata


def write_mapped_sumstats(path, data, *, format, metadata, log, prefix=False, **options):
    """Stage formatbook output and publish its data file after the sidecars."""
    from tempfile import TemporaryDirectory

    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.io.sumstats.export import _to_format

    path = Path(path)
    if "@" in path.name:
        return _write_per_chromosome(path, data, format=format, metadata=metadata, log=log, prefix=prefix,
                                     **options)
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f".{path.name}.", dir=path.parent) as directory:
        staged_prefix = Path(directory) / "data"
        options.setdefault("output_log", False)
        emitted = _to_format(data, path=str(staged_prefix), fmt=format, meta=metadata, log=log, **options)
        files = sorted(staged_prefix.parent.glob("data.*"))
        suffixes = {".tbi": "tbi", ".csi": "csi", ".md5sum": "md5sum", "-meta.yaml": "meta", ".log": "log"}
        primaries = [file for file in files if not file.name.endswith(tuple(suffixes))]
        if len(primaries) != 1 or (emitted is not None and Path(emitted) != primaries[0]):
            raise InputError("Mapped export must produce one primary data file")
        primary = primaries[0]
        target = path.with_name(path.name + primary.name[len(staged_prefix.name):]) if prefix else path
        if prefix:
            log.write(f" -[Save results] Publishing {target}")
        published = {"sumstats": target}
        companions = []
        for source in files:
            if source == primary:
                continue
            suffix = next(ext for ext in suffixes if source.name.endswith(ext))
            if prefix:
                companion = path.with_name(path.name + source.name[len(staged_prefix.name):])
            else:
                companion = path.with_name(path.name + suffix)
            if suffix == "-meta.yaml":
                _update_ssf_data_filename(source, target)
            if suffix == ".log":
                log_file = (source, companion)
            else:
                companions.append((source, companion))
            published[suffixes[suffix]] = companion
        if companions:
            publish = replace_fileset if prefix else publish_new_files
            publish([*companions, (primary, target)])
        else:
            primary.replace(target)
        if "log" in published:
            log_file[0].replace(log_file[1])
    return published


def _write_per_chromosome(path, data, *, format, metadata, log, prefix, **options):
    """Write one file set per chromosome, replacing ``@`` in the file name with the chromosome.

    Returns ``sumstats`` as the name pattern (with ``@``) and each written file as
    ``<kind>:<chromosome>`` (``sumstats:1``, ``log:1``, ...).
    """
    from gwaslab_agent.common.errors import InputError

    if "CHR" not in data.columns:
        raise InputError("Writing one file per chromosome ('@' in the file name) needs a CHR column")
    published = {}
    log.write(" -[Save results] '@' in the file name: writing one file per chromosome")
    for chromosome in pd.unique(data["CHR"].dropna()):
        label = _chromosome_file_label(chromosome, format, metadata, options)
        files = write_mapped_sumstats(path.with_name(path.name.replace("@", label)),
                                      data.loc[data["CHR"] == chromosome], format=format, metadata=metadata,
                                      log=log, prefix=prefix, **options)
        if not published:
            pattern = files["sumstats"].name.replace(path.name.replace("@", label), path.name, 1)
            published["sumstats"] = files["sumstats"].with_name(pattern)
        published.update({f"{kind}:{label}": file for kind, file in files.items()})
    if not published:
        raise InputError("No variants with a chromosome to write")
    return published


def _chromosome_file_label(chromosome, format, metadata, options):
    """The chromosome as written in the file (X rather than 23 unless numbers are requested)."""
    from gwaslab_agent.io.sumstats.export import default_xymt
    from gwaslab_agent.schema.chromosomes import get_number_to_chr

    if format == "ssf" or options.get("xymt_number") or not pd.api.types.is_integer(chromosome):
        return str(chromosome)
    xymt = options.get("xymt") or default_xymt(options.get("chromosomes"))
    species = (metadata or {}).get("gwaslab", {}).get("species") or "homo sapiens"
    return str(get_number_to_chr(xymt=xymt, prefix="", species=species).get(chromosome, chromosome))


def _update_ssf_data_filename(source, target):
    import yaml

    lines = source.read_text(encoding="utf-8").splitlines(keepends=True)
    replacement = yaml.safe_dump({"data_file_name": str(target)})
    source.write_text("".join(replacement if line.startswith("data_file_name:") else line
                              for line in lines), encoding="utf-8")
