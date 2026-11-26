"""Match a Catalog score to target genotypes and run an additive PLINK 2 score."""

from pathlib import Path
from tempfile import TemporaryDirectory

from gwaslab_agent.analysis.prs import _match_score_rows, _score_fileset, _score_model
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.io import open_genotypes, read_score
from gwaslab_agent.io.prs import read_prs
from gwaslab_agent.io.formats.plink import plink_input_args, resolve_plink_files
from gwaslab_agent.io.plink import PlinkDataset
from gwaslab_agent.schema.build import resolve_build
from gwaslab_agent.schema.genomic import MetadataSource

_MODEL_FLAGS = ("is_interaction", "is_dominant", "is_recessive", "is_haplotype", "is_diplotype")
_MODEL_FIELDS = ("dosage_0_weight", "dosage_1_weight", "dosage_2_weight", "inclusion_criteria")
_MISSING_VALUES = {"", ".", "na", "n/a", "nr", "nan"}


def score_catalog_file(path, *, target_build, score_build, bfile, pfile, vcf, allow_partial, log):
    """Validate a Catalog score before invoking the shared PLINK 2 runner."""
    if sum(value is not None for value in (bfile, pfile, vcf)) != 1:
        raise UsageError("Specify exactly one of bfile, pfile, and vcf")
    score = read_score(path, build=score_build)
    genomic = score.metadata["genomic"]
    score_assembly = genomic.build
    target_assembly = resolve_build(target_build, genomic.species)
    if target_assembly is None:
        raise InputError(f"Invalid or unknown target build: {target_build!r}")
    if score_assembly is None:
        raise InputError("Unknown score build. Supply score_build for the coordinates used in the file")
    if score_assembly != target_assembly:
        raise InputError(f"Score build {score_assembly.assembly} conflicts with target build {target_assembly.assembly}")
    _require_additive_model(score.data)
    declared = score.metadata["variants_number"]
    if declared is not None and (not declared.isdecimal() or int(declared) != len(score.data)):
        raise InputError(f"PGS variants_number={declared!r} disagrees with {len(score.data)} scoring rows")
    target_source = MetadataSource("target_build", genomic.species, target_build)

    with TemporaryDirectory(prefix="gwaslab-pgs-") as directory:
        work = Path(directory)
        files = _prepare_score_target(work, target_source, bfile=bfile, pfile=pfile, vcf=vcf)
        target = PlinkDataset(files, target_source).variant_table
        model = _match_score_rows(score.data, target.data, allow_partial=allow_partial, log=log)
        output = _score_model(model, work / "pgs.model", plink_input_args(files),
                              mode=["no-mean-imputation"], log=log)
        return read_prs(output)


def _prepare_score_target(work, source, *, bfile, pfile, vcf):
    if vcf is None:
        return resolve_plink_files(bfile if bfile is not None else pfile, fmt="bfile" if bfile is not None else "pfile")
    dataset = open_genotypes(vcf, format="vcf", build=source.build)
    if dataset.metadata.build is None:
        raise InputError("VCF target build could not be resolved")
    return _score_fileset("vcf", dataset.path, work / "target", "plink2", 1, None)


def _require_additive_model(data):
    for field in _MODEL_FLAGS:
        if field not in data:
            continue
        values = set(data[field].str.strip().str.lower().unique()) - _MISSING_VALUES - {"false", "0"}
        if values:
            raise InputError(f"PGS model uses a non-additive or invalid {field} value")
    for field in _MODEL_FIELDS:
        if field in data and (~data[field].str.strip().str.lower().isin(_MISSING_VALUES)).any():
            raise InputError(f"PGS model uses unsupported {field}")
    if data["EA"].str.contains(r";|_x_", case=False, regex=True).any():
        raise InputError("PGS model uses complex effect alleles")
