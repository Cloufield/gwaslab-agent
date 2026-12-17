"""L4 api: I/O ops that create objects or tables from files."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, List, Literal, Optional

from gwaslab_agent.common.registry import op
from gwaslab_agent.sumstats.sumstats import Sumstats, load_gsf

if TYPE_CHECKING:
    import pandas as pd

    from gwaslab_agent.common.log import Log
    from gwaslab_agent.sumstats.multi import SumstatsMulti


@op(group="io", input="none", output="value", topic="load_save", cite=("gwas_ssf",))
def validate_ssf(path: Path, *, minimum_rows: int = 100_000, pval_zero: bool = False) -> dict[str, bool | str]:
    """Validate a GWAS-SSF file for GWAS Catalog submission.

Parameters
----------
path : Path
    The ``.tsv`` or ``.tsv.gz`` file.
minimum_rows : int
    Minimum number of data rows required.
pval_zero : bool
    Allow zero P values when their precision is documented in the submission metadata.

Returns
-------
dict
    The validity and a summary of the checked file.

Raises
------
InputError
    The file is unreadable or fails GWAS-SSF validation.
UsageError
    The minimum row count is negative.
"""
    from gwaslab_agent.common.errors import InputError, UsageError
    from gwaslab_agent.extension.gwas_sumstats_tools.validate_ssf import (
        validate_ssf_file,
    )

    if minimum_rows < 0:
        raise UsageError("minimum_rows must be nonnegative")
    valid, message, errors = validate_ssf_file(path, minimum_rows=minimum_rows, pval_zero=pval_zero)
    if not valid:
        details = [error for error in errors or [] if error != message]
        raise InputError("\n".join([message, *details]))
    return {"valid": valid, "message": message}


#: ``load`` options that map or filter input columns: a GSF already has GWASLab columns.
_GSF_UNSUPPORTED = (
    "snpid", "rsid", "chrom", "pos", "ea", "nea", "ref", "alt", "eaf", "neaf", "maf", "n", "beta", "se",
    "chisq", "z", "p", "mlog10p", "info", "or_", "or_95l", "or_95u", "beta_95l", "beta_95u", "hr",
    "hr_95l", "hr_95u", "t", "f", "dof", "q", "test", "snpr2", "phet", "i2", "ncase", "ncontrol", "neff",
    "direction", "status", "other", "include", "exclude", "chrom_pat", "snpid_pat", "sep",
)


def _load_gsf_with_options(path, options: dict) -> Sumstats:
    """Load a GSF for ``load``, applying ``nrows`` and the study labels, checking build and species.

    Column-mapping options raise ``InputError``; a ``build`` or ``species`` that conflicts with
    the stored one raises ``InputError`` (as ``io.read_sumstats``); a build given for a file with
    an unknown build is set.
"""
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.schema.genomic import GenomicMetadata, MetadataSource

    given = [name for name in _GSF_UNSUPPORTED if options.get(name) is not None]
    if given:
        raise InputError(f"{', '.join(given)} cannot be used with GSF input {path}: a GSF already has "
                         "GWASLab columns; load it without these options")
    from gwaslab_agent.sumstats.multi import is_multi_gsf

    if is_multi_gsf(path):
        raise InputError(f"{path} is a multi-study GSF (written by SumstatsMulti.to_gsf); load it with load_multi",
                         hint_op="io.load_multi")
    sumstats = load_gsf(path, verbose=options["verbose"], nrows=options["nrows"])
    stored = sumstats.meta.setdefault("gwaslab", {})
    stored_species = stored.get("species")
    if str(stored_species).lower() in ("none", "unknown", ""):
        stored_species = None
    build = None if str(options["build"]) in ("99", "None") else options["build"]
    resolved = GenomicMetadata.resolve(  # raises InputError("Conflicting ... declarations")
        MetadataSource(str(path), stored_species or options["species"] or "homo sapiens", sumstats._build),
        MetadataSource("caller", options["species"], build),
    )
    if options["species"] is not None and stored_species is None:
        from gwaslab_agent.schema.chromosomes import canonical_species

        stored["species"] = canonical_species(options["species"])
        sumstats._attach_chromosome_helpers()  # chromosomes and mapper for the given species
    if build is not None and resolved.build is not None and sumstats._build in ("99", "Unknown", None):
        sumstats.set_build(build=build, verbose=options["verbose"])
    labels = {"study_name": "study", "trait": "trait", "ancestry": "ancestry",
              "study_type": "study_type", "tissue": "tissue"}
    for key, name in labels.items():
        value = options[name]
        if value is not None and not (name == "study" and value == "Study_1"):
            stored[key] = value
    return sumstats


@op(group="io", input="none", output="sumstats", topic="load_save")
def load(
    path: Path,
    *,
    fmt: str = "auto",
    tab_fmt: Literal["tsv", "csv", "parquet"] = "tsv",
    snpid: Optional[str] = None,
    rsid: Optional[str] = None,
    chrom: Optional[str] = None,
    pos: Optional[str] = None,
    ea: Optional[str] = None, nea: Optional[str] = None,
    ref: Optional[str] = None, alt: Optional[str] = None,
    eaf: Optional[str] = None, neaf: Optional[str] = None, maf: Optional[str] = None,
    n: Optional[str] = None,
    beta: Optional[str] = None, se: Optional[str] = None,
    chisq: Optional[str] = None,
    z: Optional[str] = None,
    p: Optional[str] = None,
    mlog10p: Optional[str] = None,
    info: Optional[str] = None,
    or_: Optional[str] = None,
    or_95l: Optional[str] = None,
    or_95u: Optional[str] = None,
    beta_95l: Optional[str] = None,
    beta_95u: Optional[str] = None,
    hr: Optional[str] = None, hr_95l: Optional[str] = None, hr_95u: Optional[str] = None,
    t: Optional[str] = None, f: Optional[str] = None, dof: Optional[str] = None,
    q: Optional[str] = None,
    test: Optional[str] = None,
    snpr2: Optional[str] = None,
    phet: Optional[str] = None, i2: Optional[str] = None,
    ncase: Optional[str] = None, ncontrol: Optional[str] = None, neff: Optional[str] = None,
    direction: Optional[str] = None,
    status: Optional[str] = None,
    other: Optional[List[str]] = None,
    include: Optional[List[str]] = None,
    exclude: Optional[List[str]] = None,
    chrom_pat: Optional[str] = None,
    snpid_pat: Optional[str] = None,
    sep: Optional[str] = None,
    nrows: Optional[int] = None,
    study: str = "Study_1",
    trait: Optional[str] = None,
    build: str = "99",
    species: Optional[str] = None, ancestry: Optional[str] = None,
    study_type: Optional[str] = None, tissue: Optional[str] = None,
    verbose: bool = True,
) -> Sumstats:
    """Load summary statistics from a file into a Sumstats object.

Column parameters name the column in the input file that holds each reserved column;
they override the mapping of ``fmt``. Renaming happens only here.

Parameters
----------
path : Path
    Input file (text, gzip-compressed text or parquet). ``@`` in the name stands for the
    chromosome number when the file is split by chromosome (``chr@.tsv.gz``).
fmt : str
    Formatbook format name (``gwaslab-agent list formats``), ``gsf`` or ``auto`` (``.gsf`` paths load as GSF).
tab_fmt : {"tsv", "csv", "parquet"}
    Table layout of ``path``.
snpid : str, optional
    Input column with variant IDs (CHR:POS:NEA:EA).
rsid : str, optional
    Input column with rsIDs.
chrom : str, optional
    Input column with chromosomes.
pos : str, optional
    Input column with base-pair positions.
ea : str, optional
    Input column with the effect allele.
nea : str, optional
    Input column with the non-effect allele.
ref : str, optional
    Input column with the reference allele.
alt : str, optional
    Input column with the alternative allele.
eaf : str, optional
    Input column with the effect-allele frequency.
neaf : str, optional
    Input column with the non-effect-allele frequency (converted to EAF).
maf : str, optional
    Input column with the minor-allele frequency.
n : str, optional
    Input column with the total sample size.
beta : str, optional
    Input column with effect sizes.
se : str, optional
    Input column with standard errors.
chisq : str, optional
    Input column with chi-square statistics.
z : str, optional
    Input column with z-scores.
p : str, optional
    Input column with P values.
mlog10p : str, optional
    Input column with -log10(P).
info : str, optional
    Input column with imputation INFO.
or_ : str, optional
    Input column with odds ratios.
or_95l : str, optional
    Input column with the lower 95% bound of the odds ratio.
or_95u : str, optional
    Input column with the upper 95% bound of the odds ratio.
beta_95l : str, optional
    Input column with the lower 95% bound of BETA.
beta_95u : str, optional
    Input column with the upper 95% bound of BETA.
hr : str, optional
    Input column with hazard ratios.
hr_95l : str, optional
    Input column with the lower 95% bound of the hazard ratio.
hr_95u : str, optional
    Input column with the upper 95% bound of the hazard ratio.
t : str, optional
    Input column with t statistics.
f : str, optional
    Input column with F statistics.
dof : str, optional
    Input column with degrees of freedom.
q : str, optional
    Input column with FDR q values (Cochran's Q goes to ``other`` or a formatbook as ``Q_HET``).
test : str, optional
    Input column with the test type.
snpr2 : str, optional
    Input column with the per-variant R².
phet : str, optional
    Input column with heterogeneity-test P values.
i2 : str, optional
    Input column with heterogeneity I² (stored as ``I2_HET``).
ncase : str, optional
    Input column with the number of cases.
ncontrol : str, optional
    Input column with the number of controls.
neff : str, optional
    Input column with the effective sample size.
direction : str, optional
    Input column with meta-analysis effect directions (``+-0?`` per cohort).
status : str, optional
    Input column with GWASLab STATUS codes.
other : list of str, optional
    Further input columns to keep under their own names.
include : list of str, optional
    Keep only these columns (input or reserved names).
exclude : list of str, optional
    Drop these columns (input or reserved names).
chrom_pat : str, optional
    Regular expression matched from the start of the chromosome; load only matching rows.
snpid_pat : str, optional
    Regular expression matched from the start of the SNPID; load only matching rows.
sep : str, optional
    Field separator. CSV layout defaults to a comma; other layouts use the format or file.
nrows : int, optional
    Read only the first ``nrows`` rows (text, parquet or GSF input).
study : str
    Study name stored in meta.
trait : str, optional
    Trait name stored in meta (``Sumstats.trait``); labels multi-study outputs.
build : str
    Genome build (``19``, ``38``, or ``99`` for unknown).
species : str, optional
    Species name. If omitted, assume human and warn on evidence of non-human chromosome labels.
ancestry : str, optional
    1000 Genomes superpopulation (``EUR``, ``EAS``, ``AMR``, ``SAS``, ``AFR``) or population code.
study_type : str, optional
    ``GWAS``, ``QTL``, ... (``Sumstats.study_type``); by default the format's (``QTL`` for tensorQTL, eQTL Catalogue).
tissue : str, optional
    Tissue or cell type (``Sumstats.tissue``): QTL files hold one tissue each, so it is study metadata, not a column.
verbose : bool
    Write progress to the log.
"""
    if fmt == "gsf" or (fmt == "auto" and str(path).endswith(".gsf")):
        return _load_gsf_with_options(path, locals())
    readargs = {k: v for k, v in (("sep", sep), ("nrows", nrows)) if v is not None}
    return Sumstats(
        str(path), fmt=fmt, tab_fmt=tab_fmt,
        snpid=snpid, rsid=rsid, chrom=chrom, pos=pos, ea=ea, nea=nea, ref=ref, alt=alt,
        eaf=eaf, neaf=neaf, maf=maf, n=n, beta=beta, se=se, chisq=chisq, z=z, p=p,
        mlog10p=mlog10p, info=info, OR=or_, OR_95L=or_95l, OR_95U=or_95u,
        beta_95L=beta_95l, beta_95U=beta_95u, HR=hr, HR_95L=hr_95l, HR_95U=hr_95u, t=t, f=f, dof=dof,
        q=q, test=test, snpr2=snpr2, phet=phet, i2=i2, ncase=ncase, ncontrol=ncontrol, neff=neff,
        direction=direction, status=status, other=other, include=include, exclude=exclude,
        chrom_pat=chrom_pat, snpid_pat=snpid_pat, study=study, trait=trait, build=build,
        species=species, ancestry=ancestry, study_type=study_type, tissue=tissue, verbose=verbose, readargs=readargs or None,
    )


def _expand_paths(paths: List[str]) -> List[str]:
    import glob

    out: List[str] = []
    for raw in paths:
        raw = str(raw)
        matches = sorted(glob.glob(raw)) if any(ch in raw for ch in "*?[") else [raw]
        out.extend(matches)
    return out


def _stem(path: str) -> str:
    name = Path(path).name
    for suffix in (".gz", ".bgz", ".parquet", ".gsf", ".tsv", ".txt", ".csv"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name


@op(group="io", input="none", output="multi", topic="load_save")
def load_multi(
    paths: List[str],
    *,
    fmt: str = "auto",
    names: Optional[List[str]] = None,
    keep_all_variants: bool = True,
    build: str = "99",
    verbose: bool = True,
) -> "SumstatsMulti":
    """Load several studies and merge them into one SumstatsMulti (wide table, one row per variant).

Parameters
----------
paths : list of str
    Input files, one per study (glob patterns are expanded in sorted order); GSF files
    (``.gsf``) are read as saved. A single multi GSF (written by ``SumstatsMulti.to_gsf``)
    is read back as it was saved.
fmt : str
    Formatbook format of the non-GSF inputs (``gwaslab-agent list formats``) or ``auto``.
names : list of str, optional
    Study names; the file names without extensions when omitted (or the names stored in
    a GSF).
keep_all_variants : bool
    Keep the union of variants; with ``--no-keep-all-variants`` only the variants
    present in every study.
build : str
    Genome build of the non-GSF inputs (``19``, ``38``, or ``99`` for unknown).
verbose : bool
    Write progress to the log.

Returns
-------
SumstatsMulti
    The merged studies.
"""
    from gwaslab_agent.common.errors import InputError, UsageError
    from gwaslab_agent.sumstats.multi import SumstatsMulti, is_multi_gsf, load_multi_gsf

    files = _expand_paths(paths)
    if len(files) == 1 and is_multi_gsf(files[0]):
        return load_multi_gsf(files[0], verbose=verbose)
    if len(files) < 2:
        raise UsageError(f"load_multi needs at least 2 input files, got {len(files)}: {files}")
    if names is not None and len(names) != len(files):
        raise UsageError(f"names has {len(names)} entries for {len(files)} files")
    studies = []
    for i, path in enumerate(files):
        if not Path(path).exists() and "@" not in path:
            raise InputError(f"input file not found: {path}")
        if path.endswith(".gsf"):
            if is_multi_gsf(path):
                raise UsageError(f"{path} is a multi GSF; give it alone to load_multi")
            studies.append(load_gsf(path, verbose=verbose))
        else:
            study = names[i] if names is not None else _stem(path)
            studies.append(Sumstats(str(path), fmt=fmt, study=study, build=build, verbose=verbose))
    if names is None:
        names = [_stem(p) if not p.endswith(".gsf") else
                 str(s.meta.get("gwaslab", {}).get("study_name", _stem(p))) for p, s in zip(files, studies)]
        names = [f"{n}_{i + 1}" if names.count(n) > 1 else n for i, n in enumerate(names)]
    return SumstatsMulti(studies, names=names, keep_all_variants=keep_all_variants, verbose=verbose)


def _require_paths(path: List[str], name: str) -> None:
    """Raise ``UsageError`` when no file is given to a result-log reader."""
    from gwaslab_agent.common.errors import UsageError

    if path is None or (not isinstance(path, (str, Path)) and len(path) == 0):
        raise UsageError(f"{name} needs path: one or more result files to parse")


@op(group="io", input="none", output="table", topic="h2_rg")
def read_ldsc(path: List[str], mode: str = "h2") -> "pd.DataFrame":
    """Read LDSC log files and parse heritability or genetic correlation results.

Parameters
----------
path : list of str
    LDSC ``.log`` files to parse (required; ``UsageError`` when empty).
mode : str
    ``h2`` for heritability logs or ``rg`` for genetic correlation logs.

Returns
-------
pandas.DataFrame
    One row per file (``h2``) or per trait pair (``rg``).
"""
    from gwaslab_agent.io import read_table

    _require_paths(path, "read_ldsc")
    return read_table(path, format="ldsc", mode=mode)


@op(group="io", input="none", output="table", topic="h2_rg")
def read_popcorn(path: List[str]) -> "pd.DataFrame":
    """Read Popcorn output files and parse cross-population genetic correlation results.

Parameters
----------
path : list of str
    Popcorn output files to parse (required; ``UsageError`` when empty).

Returns
-------
pandas.DataFrame
    One row per file.
"""
    from gwaslab_agent.io import read_table

    _require_paths(path, "read_popcorn")
    return read_table(path, format="popcorn")


@op(group="io", input="none", output="table", topic="h2_rg")
def read_greml(path: List[str]) -> "pd.DataFrame":
    """Read GCTA GREML ``.hsq`` files and parse heritability estimates.

Parameters
----------
path : list of str
    GREML ``.hsq`` files to parse (required; ``UsageError`` when empty).

Returns
-------
pandas.DataFrame
    One row per file.
"""
    from gwaslab_agent.io import read_table

    _require_paths(path, "read_greml")
    return read_table(path, format="greml")


@op(group="io", input="none", output="table", topic="load_save")
def read_gtf(
    filepath_or_buffer: str,
    usecols: Optional[List[str]] = None,
    features: Optional[List[str]] = None,
    chromosome: Optional[str] = None,
    expand_attribute_column: bool = True,
    infer_biotype_column: bool = False,
) -> "pd.DataFrame":
    """Read a GTF gene annotation file into a table.

Parameters
----------
filepath_or_buffer : str
    Path to the GTF file (may be gzip compressed) or a buffer object.
usecols : list of str, optional
    Columns to load (for example ``seqname``, ``start``, ``end``, ``gene_name``); all when None.
features : list of str, optional
    Keep only rows whose feature is in this set (for example ``gene``, ``exon``).
chromosome : str, optional
    Load only this chromosome (``1``, ``X``, ``chrX`` or ``23``); all when None.
expand_attribute_column : bool
    Expand the ``attribute`` column into separate columns.
infer_biotype_column : bool
    Infer the biotype from the ``source`` column when biotype columns are missing.

Returns
-------
pandas.DataFrame
    Parsed GTF records.
"""
    from gwaslab_agent.io import read_annotation

    return read_annotation(
        filepath_or_buffer, format="gtf",
        usecols=usecols,
        features=features,
        chrom=chromosome,
        expand_attribute_column=expand_attribute_column,
        infer_biotype_column=infer_biotype_column,
    )


@op(group="io", input="none", output="table", topic="load_save")
def read_bed(
    bed_path: str,
    usecols: Optional[List[int]] = None,
    header: Optional[bool] = None,
    comment: Optional[str] = None,
    verbose: bool = False,
    log: Optional["Log"] = None,
) -> "pd.DataFrame":
    """Read a BED file into a table.

Parameters
----------
bed_path : str
    Path to the BED file (may be gzip compressed).
usecols : list of int, optional
    0-based column indices to load; all when None.
header : bool, optional
    Whether the first line is a header; detected when None.
comment : str, optional
    Prefix of comment lines to skip.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    BED records.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.io import read_intervals

    log = Log(verbose=verbose) if log is None else log
    with log.muted_if(not verbose):
        return read_intervals(bed_path, format="bed", usecols=usecols, header=header, comment=comment, log=log)


@op(group="io", input="none", output="table", topic="load_save")
def read_bedpe(
    bedpe_path: str,
    usecols: Optional[List[int]] = None,
    header: Optional[bool] = None,
    comment: Optional[str] = None,
    verbose: bool = False,
    log: Optional["Log"] = None,
) -> "pd.DataFrame":
    """Read a BEDPE file of paired genomic intervals into a table.

Parameters
----------
bedpe_path : str
    Path to the BEDPE file (may be gzip compressed).
usecols : list of int, optional
    0-based column indices to load; all when None.
header : bool, optional
    Whether the first line is a header; detected when None.
comment : str, optional
    Prefix of comment lines to skip.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    BEDPE records.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.io import read_intervals

    log = Log(verbose=verbose) if log is None else log
    with log.muted_if(not verbose):
        return read_intervals(bedpe_path, format="bedpe", usecols=usecols, header=header, comment=comment, log=log)


@op(group="io", input="none", output="table", topic="prs")
def read_prs(path: Path, *, chromosomes: Optional[list[str]] = None,
             se: bool = False, profile_no_mean_imputation: bool = False,
             profile_missing_phenotype: Optional[str] = "-9", out: Optional[Path] = None) -> "pd.DataFrame":
    """Read individual scores or combine chromosome-specific PLINK score files.

    Parameters
    ----------
    path : Path
        Individual score table, PLINK 2 .sscore or PLINK 1 .profile.
    chromosomes : list of str, optional
        Additional chromosome files to sum by sample ID.
    se : bool
        Combine independent PLINK 2 standard errors from --score se in quadrature.
    profile_no_mean_imputation : bool
        Use CNT as denominator for PLINK 1 allele-based scores generated with no-mean-imputation.
    profile_missing_phenotype : str, optional
        Missing PHENO code in PLINK 1 profiles. None keeps all values.
    out : Path, optional
        Destination TSV, CSV or Parquet table.
    """
    from gwaslab_agent.io import write_table
    from gwaslab_agent.io.prs import read_prs as read_individual_scores

    frame = read_individual_scores(path, chromosomes=chromosomes, se=se,
                                   profile_no_mean_imputation=profile_no_mean_imputation,
                                   profile_missing_phenotype=profile_missing_phenotype)
    if out is not None:
        write_table(frame, out)
    return frame
