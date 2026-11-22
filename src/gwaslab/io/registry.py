"""Built-in business file formats and their recognition rules."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from zipfile import BadZipFile, ZipFile

from gwaslab.common.errors import InputError
from gwaslab.io.formatbook import get_formats_list


@dataclass(frozen=True)
class FileFormat:
    """Capabilities and auxiliary files of one registered format."""

    kind: str
    name: str
    suffixes: tuple[str, ...]
    writable: bool = False
    sidecars: tuple[str, ...] = ()
    indexes: tuple[str, ...] = ()
    dependencies: tuple[str, ...] = ()
    write_dependencies: tuple[str, ...] = ()
    readable: bool = True


FORMATS = (
    FileFormat("genotypes", "vcf", (".vcf",), indexes=(".tbi", ".csi"), dependencies=("pysam",)),
    FileFormat("genotypes", "bcf", (".bcf",), indexes=(".csi",), dependencies=("pysam",)),
    FileFormat("genotypes", "bed", (".bed",), True, (".bim", ".fam"), dependencies=("pgenlib",)),
    FileFormat("genotypes", "pgen", (".pgen",), True, (".pvar or .pvar.zst", ".psam"), dependencies=("pgenlib",)),
    FileFormat("genotypes", "bgen", (".bgen",), sidecars=(".sample (optional)",), dependencies=("bgen_reader",)),
    FileFormat("ld", "bundle", (".zip",), True),
    FileFormat("ld", "plink2", (".vcor1", ".vcor2", ".vcor1.bin", ".vcor2.bin"), sidecars=(".vars",)),
    FileFormat("ld", "text", (".txt", ".tsv", ".ld")),
    FileFormat("ld", "npy", (".npy",)),
    FileFormat("ld", "npz", (".npz",)),
    FileFormat("ld", "binary", (".bin",)),
    FileFormat("score", "pgscatalog", ()),
    FileFormat("sumstats", "gsf", (".gsf",), True),
    FileFormat("sumstats", "auto", ()),
    FileFormat("sumstats", "vcf", (".vcf",), True, indexes=(".tbi", ".csi")),
    FileFormat("sumstats", "bed", (), True, readable=False),
    FileFormat("sumstats", "vep", (), True, readable=False),
    FileFormat("sumstats", "annovar", (), True, readable=False),
    FileFormat("sumstats", "tsv", (".tsv", ".txt"), True),
    FileFormat("sumstats", "csv", (".csv",), True),
    FileFormat("sumstats", "parquet", (".parquet",), True),
    FileFormat("table", "tsv", (".tsv", ".txt"), True),
    FileFormat("table", "csv", (".csv",), True),
    FileFormat("table", "parquet", (".parquet",), True),
    FileFormat("table", "plink_bim", (".bim",)),
    FileFormat("table", "plink_fam", (".fam",)),
    FileFormat("table", "plink_pvar", (".pvar",)),
    FileFormat("table", "plink_psam", (".psam",)),
    FileFormat("table", "bgen_sample", (".sample",)),
    FileFormat("table", "ldsc", ()),
    FileFormat("table", "popcorn", ()),
    FileFormat("table", "greml", ()),
    FileFormat("intervals", "bed", (".bed",)),
    FileFormat("intervals", "bedpe", (".bedpe",)),
    FileFormat("annotations", "gtf", (".gtf", ".gff", ".gff3")),
    FileFormat("sequences", "fasta", (".fa", ".fasta", ".fna"), True, indexes=(".fai",)),
    FileFormat("tracks", "bigwig", (".bw", ".bigwig"), True, dependencies=("pyBigWig",)),
    FileFormat("tracks", "bigbed", (".bb", ".bigbed"), True, dependencies=("pyBigWig",),
               write_dependencies=("bedToBigBed",)),
    FileFormat("tracks", "bed", (".bed",)),
    FileFormat("tracks", "gtf", (".gtf", ".gff", ".gff3")),
    FileFormat("reference", "prscs-hdf5", (".hdf5",), dependencies=("h5py",)),
    FileFormat("reference", "rsid-hdf5", (".h5",), True, dependencies=("tables",)),
)


def resolve_format(path, kind: str, format: str | None = None, *, writing: bool = False) -> str:
    """Resolve an explicit format or infer it within a single data family."""
    registered = [item for item in FORMATS if item.kind == kind]
    formats = [item for item in registered if (item.writable if writing else item.readable)]
    if format is not None:
        if any(item.name == format for item in formats) or (
            kind == "sumstats" and not any(item.name == format for item in registered) and format in get_formats_list()
        ):
            return format
        raise InputError(f"Unsupported {kind} format {format!r}")
    path = Path(path)
    matches = _detect(path, kind, formats, writing)
    if len(matches) == 1:
        return matches[0]
    names = matches or [item.name for item in formats]
    raise InputError(f"Specify format= for {path}. {kind.capitalize()} candidates: {', '.join(names)}")


def _detect(path, kind, formats, writing):
    name = path.name.lower()
    for suffix in (".bgzf", ".bgz", ".gz", ".zst"):
        if name.endswith(suffix):
            name = name.removesuffix(suffix)
            break
    if kind == "sumstats" and not writing and path.is_dir() and next(path.rglob("*.parquet"), None):
        return ["gsf"]
    if kind == "genotypes" and not writing and path.suffix.lower() not in (".bed", ".pgen", ".bgen"):
        filesets = [item.name for item in formats if item.name in ("bed", "pgen")
                    and Path(f"{path}{item.suffixes[0]}").is_file()]
        if filesets:
            return filesets
    if not writing and path.is_file():
        detected = _signature(path, kind)
        if detected is not None:
            return [detected]
    matches = [(len(suffix), item.name) for item in formats for suffix in item.suffixes if name.endswith(suffix)]
    if not matches:
        return []
    longest = max(size for size, _ in matches)
    return [format for size, format in matches if size == longest]


def _signature(path, kind):
    with path.open("rb") as stream:
        magic = stream.read(20)
    if kind == "genotypes" and magic[16:20] == b"bgen":
        return "bgen"
    if kind == "score":
        from gwaslab.io.formats.compress import open_text

        with open_text(path, encoding="utf-8-sig") as stream:
            header = stream.readline(4096).lstrip().upper()
            if header.startswith("#") and "PGS CATALOG SCORING FILE" in header:
                return "pgscatalog"
    if kind == "ld":
        if magic.startswith(b"\x93NUMPY"):
            return "npy"
        if magic.startswith(b"PK"):
            try:
                with ZipFile(path) as bundle:
                    return "bundle" if "manifest.json" in bundle.namelist() else "npz"
            except BadZipFile:
                return None
    if kind in ("table", "sumstats") and magic.startswith(b"PAR1"):
        if kind == "sumstats":
            from gwaslab.io.formats.parquet import parquet_metadata

            if path.suffix == ".gsf" or parquet_metadata(path).get(b"gwaslab_format") == b"gsf":
                return "gsf"
        return "parquet"
    if kind == "tracks":
        for binary_format, signature in (("bigwig", 0x888FFC26), ("bigbed", 0x8789F2EB)):
            if int.from_bytes(magic[:4], "little") == signature or int.from_bytes(magic[:4], "big") == signature:
                return binary_format
    if kind in ("genotypes", "sumstats"):
        if magic.startswith(b"\x1f\x8b"):
            import gzip

            try:
                with gzip.open(path, "rb") as stream:
                    magic = stream.read(16)
            except (OSError, EOFError):
                return None
        if magic.startswith(b"##fileformat=VCF"):
            return "vcf"
        if kind == "genotypes" and magic.startswith(b"BCF\x02"):
            return "bcf"
    return None
