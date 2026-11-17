"""HarmonizeMixin: ``harmonize`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from typing import TYPE_CHECKING
import gc
from gwaslab.common.registry import op
from typing import Optional
from typing import List
from typing import Literal
from pathlib import Path
import pandas as pd
from gwaslab.sumstats.meta import _set_harmonization_status
from gwaslab.sumstats.meta import _set_qc_status
from gwaslab.sumstats.meta import _update_qc_step
from gwaslab.sumstats.meta import _update_harmonize_step

if TYPE_CHECKING:
    from gwaslab.sumstats.sumstats import Sumstats


class HarmonizeMixin:
    """``harmonize`` ops; mixed into ``Sumstats``."""

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["CHR", "POS"], requires=["extra:sumstats_liftover"], topic="harmonize")
    def liftover(
        self,
        *,
        to_build: str,
        from_build: Optional[str] = None,
        chain_path: Optional[Path] = None,
        remove: bool = True,
        filter_by_status: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Convert CHR and POS to another genome build with a UCSC chain file.

Parameters
----------
to_build : str
    Target genome build ("19", "38", "13", "T2T").
from_build : str, optional
    Source genome build; the object's build when omitted.
chain_path : Path, optional
    UCSC chain file; the bundled chain for ``from_build`` → ``to_build`` when omitted.
remove : bool
    Remove variants that do not map to the target build.
filter_by_status : bool
    Lift only variants whose STATUS marks CHR and POS as valid.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.liftover import _liftover_variant
        from gwaslab.sumstats.meta import _update_harmonize_step

        if from_build is None:
            from_build = self.build
        self.data = _liftover_variant(
            self.data,
            from_build=from_build,
            to_build=to_build,
            chain_path=chain_path,
            remove=remove,
            filter_by_status=filter_by_status,
            mapper=self.mapper,
            log=self.log,
            verbose=verbose,
        )
        self.build = to_build
        self.meta["is_sorted"] = False
        self.meta["is_harmonised"] = False
        params = {"from_build": from_build, "to_build": to_build, "remove": remove,
                  "chain_path": None if chain_path is None else str(chain_path)}
        _update_harmonize_step(self, "liftover", params, True)
        self._update_mapper_from_data()
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", topic="harmonize")
    def harmonize(
        self,
        *,
        basic_check: bool = True,
        ref_seq: Optional[Path] = None,
        ref_infer: Optional[Path] = None,
        ref_rsid_vcf: Optional[Path] = None,
        ref_alt_freq: str = "AF",
        ref_maf_threshold: float = 0.4,
        maf_threshold: float = 0.4,
        daf_tolerance: float = 0.2,
        overwrite: Literal["empty", "invalid", "all"] = "empty",
        threads: int = 1,
        extract_threads: Optional[int] = None,
        remove: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Run the standard harmonization pipeline against reference files.

        Steps: the basic check (optional); ``check_ref`` and allele flipping with ``ref_seq``;
        strand inference and flipping with ``ref_infer``; rsID assignment with
        ``ref_rsid_vcf``; duplicate removal when ``remove``; sorting.

Parameters
----------
basic_check : bool
    Run the basic QC pipeline first (fix_id, fix_chr, fix_pos, fix_allele, check_sanity,
    normalize_allele, sorting).
ref_seq : Path, optional
    Reference genome FASTA for allele alignment and flipping.
ref_infer : Path, optional
    Reference VCF/BCF with allele frequencies for strand inference (needs bcftools).
ref_rsid_vcf : Path, optional
    Reference VCF/BCF with rsIDs (needs bcftools).
ref_alt_freq : str
    INFO field with the ALT allele frequency in ``ref_infer``.
ref_maf_threshold : float
    Palindromic SNPs and indels with reference MAF above this are not inferred.
maf_threshold : float
    Palindromic SNPs and indels with sumstats MAF above this are not inferred.
daf_tolerance : float
    Maximum allele-frequency difference accepted for strand inference.
overwrite : {"empty", "invalid", "all"}
    Which existing rsIDs are replaced: missing only, non-``rs`` values, or all.
threads : int
    Number of threads.
extract_threads : int, optional
    Worker count for VCF/BCF lookup extraction (1 when omitted).
remove : bool
    Remove bad and duplicated variants.
verbose : bool
    Write progress to the log.

Examples
--------
>>> mysumstats.harmonize(ref_seq=gl.get_path("ucsc_genome_hg19"), ref_infer=gl.get_path("1kg_eas_hg19"))
"""
        saved_kwargs = {k: (str(v) if isinstance(v, Path) else v) for k, v in locals().items() if k != "self"}
        from gwaslab.harmonize.assign_rsid import _assign_rsid
        from gwaslab.harmonize.check_ref import _check_ref
        from gwaslab.harmonize.harmonize import _prepare_rsid_overwrite
        from gwaslab.qc.fix_sumstats import fix_id, remove_dup as remove_dup_variants
        from gwaslab.qc.flip import flip_allele_stats
        from gwaslab.qc.sort import sort_column, sort_coordinate
        from gwaslab.qc.pipeline import _run_qc_core
        from gwaslab.harmonize.infer_af import _infer_strand_with_annotation
        from gwaslab.harmonize.plan_report import write_compute_profile, write_run_plan
        from gwaslab.harmonize.run_plan import detect_compute_profile, plan_harmonize_reference_steps
        from gwaslab.sumstats.meta import _append_meta_record

        refs = self.meta["gwaslab"]["references"]
        if basic_check is True:
            self.data, qc_report = _run_qc_core(
                self.data,
                chromosomes=getattr(self, "chromosomes", None),
                log=self.log,
                remove=remove,
                remove_dup=False,
                normalize=True,
                threads=threads,
                include_consistency=True,
                verbose=verbose,
            )
            self._update_mapper_from_data()
            _set_qc_status(self, saved_kwargs, qc_report=qc_report)
            gc.collect()

        # reference run plan (before heavy I/O)
        if ref_seq is not None or ref_infer is not None or ref_rsid_vcf is not None:
            n_rows = len(self.data)
            n_chr = int(self.data["CHR"].nunique()) if "CHR" in self.data.columns else 22
            write_compute_profile(self.log, detect_compute_profile(), verbose=verbose)
            ref_plan = plan_harmonize_reference_steps(
                ref_seq=None if ref_seq is None else str(ref_seq),
                ref_infer=None if ref_infer is None else str(ref_infer),
                ref_rsid_vcf=None if ref_rsid_vcf is None else str(ref_rsid_vcf),
                threads=threads,
                extract_threads=extract_threads,
                sumstats_rows=n_rows,
                target_infer=n_rows,
                target_rsid=n_rows,
                variants_check_ref=n_rows,
                chroms_in_sumstats=n_chr,
            )
            write_run_plan(self.log, ref_plan, verbose=verbose)

        if ref_seq is not None:
            self.data = _check_ref(self.data, ref_seq=ref_seq, mapper=self.mapper,
                                   log=self.log, verbose=verbose, log_run_plan=False)
            refs["ref_seq"] = _append_meta_record(refs.get("ref_seq", "Unknown"), str(ref_seq))
            self.data = flip_allele_stats(self.data, log=self.log, verbose=verbose)
            _update_harmonize_step(self, "flip_allele_stats", {}, True)
            gc.collect()

        if ref_infer is not None:
            self.data = _infer_strand_with_annotation(
                self.data,
                path=ref_infer,
                assign_cols=(ref_alt_freq,),
                mapper=self.mapper,
                threads=threads,
                extract_threads=extract_threads,
                maf_threshold=maf_threshold,
                ref_maf_threshold=ref_maf_threshold,
                daf_tolerance=daf_tolerance,
                log=self.log,
                verbose=verbose,
                log_run_plan=False,
            )
            refs["ref_infer"] = _append_meta_record(refs.get("ref_infer", "Unknown"), str(ref_infer))
            self.data = flip_allele_stats(self.data, log=self.log, verbose=verbose)
            _update_harmonize_step(self, "flip_allele_stats", {}, True)
            gc.collect()

        if (ref_seq is not None or ref_infer is not None) and ref_rsid_vcf is not None:
            self.data = fix_id(self.data, log=self.log, verbose=verbose, fixid=True, fixsep=True, overwrite=True)
            _update_qc_step(self, "id", {"fixid": True, "fixsep": True, "overwrite": True}, True)
            gc.collect()

        if ref_rsid_vcf is not None:
            self.data = _prepare_rsid_overwrite(self.data, overwrite=overwrite, log=self.log, verbose=verbose)
            self.data = _assign_rsid(
                self.data,
                path=ref_rsid_vcf,
                threads=threads,
                extract_threads=extract_threads,
                overwrite="empty",
                mapper=self.mapper,
                log=self.log,
                verbose=verbose,
                log_run_plan=False,
            )
            refs["ref_rsid_vcf"] = _append_meta_record(refs.get("ref_rsid_vcf", "Unknown"), str(ref_rsid_vcf))
            gc.collect()

        if remove is True:
            self.data = remove_dup_variants(self.data, log=self.log, verbose=verbose)
            _update_qc_step(self, "remove_dup", {}, True)

        self.data = sort_coordinate(self.data, log=self.log, verbose=verbose)
        self.data = sort_column(self.data, log=self.log, verbose=verbose)
        gc.collect()
        self.meta["is_sorted"] = True
        self.meta["is_harmonised"] = True
        _set_harmonization_status(self, saved_kwargs)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", topic="harmonize")
    def align_to_template(self, *, template: Path, fmt: str = "auto", verbose: bool = True) -> "Sumstats":
        """Align summary statistics to a template study by CHR, POS and alleles.

        Variants are matched to the template, columns follow the template layout and allele
        statistics are flipped where the allele order differs from the template.

Parameters
----------
template : Path
    Template sumstats file (loaded with ``fmt``); the Python API also accepts a loaded
    ``Sumstats`` or a DataFrame.
fmt : str
    Format of the template file ("auto" detects it, "gsf" reads a GSF file).
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.casting import _align_with_mold, _merge_mold_with_sumstats_by_chrpos

        from gwaslab.sumstats.sumstats import Sumstats, load_gsf

        if isinstance(template, pd.DataFrame):
            mold = template
        elif hasattr(template, "data"):
            mold = template.data
        elif fmt == "gsf":
            mold = load_gsf(template, verbose=False).data
        else:
            mold = Sumstats(str(template), fmt=fmt, verbose=False).data
        molded_sumstats, _ = _merge_mold_with_sumstats_by_chrpos(
            mold,
            self.data,
            log=self.log,
            verbose=verbose,
            suffixes=("_MOLD", ""),
            return_not_matched_mold=True,
        )
        self.data = _align_with_mold(molded_sumstats, log=self.log, verbose=verbose)
        from gwaslab.qc.flip import flip_allele_stats
        self.data = flip_allele_stats(self.data, log=self.log, verbose=verbose)
        _update_harmonize_step(self, "flip_allele_stats", {}, True)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", topic="harmonize")
    def check_ref(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        remove: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Check EA and NEA against the reference genome and record the result in STATUS.

Parameters
----------
ref_path : Path, optional
    Reference genome FASTA (plain or gzipped). Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference FASTA (``gl.check_available_ref()``).
remove : bool
    Remove variants that match neither allele order or are not on the reference.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.check_ref import _check_ref
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record, _update_harmonize_step

        ref_seq = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        self.data = _check_ref(self.data, ref_seq=ref_seq, mapper=self.mapper, remove=remove,
                               log=self.log, verbose=verbose)
        refs = self.meta["gwaslab"]["references"]
        refs["ref_seq"] = _append_meta_record(refs.get("ref_seq", "Unknown"), ref_seq)
        _update_harmonize_step(self, "check_ref", {"ref_seq": ref_seq, "remove": remove}, True)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", requires=["tool:bcftools"], topic="harmonize")
    def infer_strand(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        ref_alt_freq: str = "AF",
        maf_threshold: float = 0.4,
        ref_maf_threshold: float = 0.4,
        daf_tolerance: float = 0.2,
        threads: int = 6,
        extract_threads: Optional[int] = None,
        reuse_lookup: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Infer the strand of palindromic SNPs and indels from reference allele frequencies.

        Reference allele frequencies are looked up in one sweep of the VCF/BCF with bcftools;
        STATUS digit 7 records the result. Allele statistics are not flipped here (see
        ``flip_allele_stats``).

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
ref_alt_freq : str
    INFO field with the ALT allele frequency.
maf_threshold : float
    Variants with sumstats MAF above this are not inferred.
ref_maf_threshold : float
    Variants with reference MAF above this are not inferred.
daf_tolerance : float
    Maximum allele-frequency difference accepted for strand inference.
threads : int
    Number of bcftools threads.
extract_threads : int, optional
    Worker count for lookup extraction (1 when omitted).
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.infer_af import _infer_strand_with_annotation
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record, _update_harmonize_step

        ref_infer = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        self.data = _infer_strand_with_annotation(
            self.data,
            path=ref_infer,
            assign_cols=(ref_alt_freq,),
            mapper=self.mapper,
            threads=threads,
            extract_threads=extract_threads,
            reuse_lookup=reuse_lookup,
            maf_threshold=maf_threshold,
            ref_maf_threshold=ref_maf_threshold,
            daf_tolerance=daf_tolerance,
            log=self.log,
            verbose=verbose,
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer"] = _append_meta_record(refs.get("ref_infer", "Unknown"), ref_infer)
        _update_harmonize_step(self, "infer_strand", {"ref_infer": ref_infer, "ref_alt_freq": ref_alt_freq,
                                                      "maf_threshold": maf_threshold,
                                                      "ref_maf_threshold": ref_maf_threshold}, True)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", topic="harmonize")
    def annotate_sumstats(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        lookup_path: Optional[Path] = None,
        fields: Optional[List[str]] = None,
        threads: int = 6,
        extract_threads: Optional[int] = None,
        reuse_lookup: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Add fields (ID, INFO tags) from a reference VCF/BCF by CHR, POS and alleles.

        Matching is allele-aware in both orders; ALLELE_FLIPPED marks variants matched with
        swapped alleles. Only missing values are filled.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF, or a lookup table (TSV or Parquet) built from one.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
lookup_path : Path, optional
    Precomputed lookup table for ``ref_path``; extraction is skipped when it exists.
fields : list of str, optional
    Fields to add ("rsID" takes the VCF ID column; other names are INFO tags). Default
    ``["rsID"]``.
threads : int
    Number of bcftools threads.
extract_threads : int, optional
    Worker count for lookup extraction (1 when omitted).
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.assign_rsid import _annotate_sumstats
        from gwaslab.harmonize.steps import resolve_reference

        path = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose, required=lookup_path is None)
        if path is None:
            path = str(lookup_path)
        self.data = _annotate_sumstats(
            self.data,
            path=path,
            lookup_path=lookup_path,
            assign_cols=tuple(fields) if fields else ("rsID",),
            mapper=self.mapper,
            threads=threads,
            extract_threads=extract_threads,
            reuse_lookup=reuse_lookup,
            log=self.log,
            verbose=verbose,
        )
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["rsID"], topic="harmonize")
    def assign_rsid(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        lookup_path: Optional[Path] = None,
        overwrite: Literal["empty", "invalid", "all"] = "empty",
        threads: int = 6,
        extract_threads: Optional[int] = None,
        reuse_lookup: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Assign rsIDs from a reference VCF/BCF by CHR, POS and alleles.

        Only variants whose STATUS marks them as standardized and normalized are assigned.
        The VCF is read in one sweep with bcftools; a lookup table built from it can be given
        instead.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with rsIDs in the ID column, or a lookup table (TSV or Parquet)
    built from one.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
lookup_path : Path, optional
    Precomputed lookup table for ``ref_path``; extraction is skipped when it exists. Alone,
    it is used as the reference.
overwrite : {"empty", "invalid", "all"}
    Which existing rsIDs are replaced: missing only, non-``rs`` values, or all.
threads : int
    Number of bcftools threads.
extract_threads : int, optional
    Worker count for lookup extraction (1 when omitted).
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.assign_rsid import _assign_rsid
        from gwaslab.io.formats.vcf import is_vcf_file
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record, _update_harmonize_step

        path = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose, required=lookup_path is None)
        if path is None:
            path = str(lookup_path)
            lookup_path = None
        self.data = _assign_rsid(
            self.data,
            path=path,
            lookup_path=lookup_path,
            overwrite=overwrite,
            threads=threads,
            extract_threads=extract_threads,
            reuse_lookup=reuse_lookup,
            mapper=self.mapper,
            log=self.log,
            verbose=verbose,
        )
        refs = self.meta["gwaslab"]["references"]
        if is_vcf_file(path):
            refs["ref_rsid_vcf"] = _append_meta_record(refs.get("ref_rsid_vcf", "Unknown"), path)
        else:
            refs["ref_rsid_tsv"] = path
        _update_harmonize_step(self, "assign_rsid", {"ref_path": path, "overwrite": overwrite}, True)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["CHR", "POS"], topic="harmonize")
    def rsid_to_chrpos(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        threads: int = 4,
        verbose: bool = True,
    ) -> "Sumstats":
        """Assign CHR and POS from rsIDs using per-chromosome HDF5 lookup files.

        The HDF5 files are built from a VCF with ``process_vcf_to_hfd5()`` and named
        ``<vcf>.chr<N>.rsID_CHR_POS_mod10.h5``.

Parameters
----------
ref_path : Path, optional
    HDF5 file, directory of HDF5 files, or the VCF/BCF they were built from (its directory
    is searched). Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference (``gl.check_available_ref()``).
threads : int
    Number of worker processes.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.rsid_to_chrpos import _parallelize_rsid_to_chrpos
        from gwaslab.io.formats.vcf import is_vcf_file
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _update_harmonize_step

        path = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        if is_vcf_file(path):
            kwargs = {"ref_rsid_to_chrpos_vcf": path}
        else:
            kwargs = {"path": path}
        from gwaslab.schema.build import _process_build

        build = _process_build(self.meta["gwaslab"]["genome_build"], log=self.log, verbose=verbose)
        self.data = _parallelize_rsid_to_chrpos(self.data, build=build, threads=threads, log=self.log,
                                                verbose=verbose, **kwargs)
        self.meta["is_sorted"] = False
        _update_harmonize_step(self, "rsid_to_chrpos", {"ref_path": path, "threads": threads}, True)
        self._update_mapper_from_data()
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["DAF"], requires=["tool:bcftools"], topic="harmonize")
    def check_af(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        ref_alt_freq: str = "AF",
        threads: int = 6,
        reuse_lookup: bool = True,
        force: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Compute DAF, the difference between sumstats EAF and reference allele frequency.

        Reference frequencies are looked up in one sweep of the VCF/BCF with bcftools. By
        default only variants with STATUS digit 4 = 0 (standardized and normalized) are compared.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
ref_alt_freq : str
    INFO field with the ALT allele frequency.
threads : int
    Number of bcftools threads.
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
force : bool
    Compare all variants regardless of STATUS.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.check_af import _check_af_with_annotation
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record

        ref = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        self.data = _check_af_with_annotation(
            self.data,
            path=ref,
            ref_alt_freq=ref_alt_freq,
            mapper=self.mapper,
            threads=threads,
            reuse_lookup=reuse_lookup,
            force=force,
            log=self.log,
            verbose=verbose,
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer_daf"] = _append_meta_record(refs.get("ref_infer_daf", "Unknown"), ref)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["EAF"], requires=["tool:bcftools"], topic="harmonize")
    def infer_af(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        ref_alt_freq: str = "AF",
        threads: int = 6,
        reuse_lookup: bool = True,
        force: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Fill missing EAF with the reference allele frequency of the effect allele.

        Reference frequencies are looked up in one sweep of the VCF/BCF with bcftools. By
        default only variants with STATUS digit 4 = 0 (standardized and normalized) are filled.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
ref_alt_freq : str
    INFO field with the ALT allele frequency.
threads : int
    Number of bcftools threads.
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
force : bool
    Fill all variants with missing EAF regardless of STATUS.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.check_af import _infer_af_with_annotation
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record

        ref = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        self.data = _infer_af_with_annotation(
            self.data,
            path=ref,
            ref_alt_freq=ref_alt_freq,
            mapper=self.mapper,
            threads=threads,
            reuse_lookup=reuse_lookup,
            force=force,
            log=self.log,
            verbose=verbose,
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer_af"] = _append_meta_record(refs.get("ref_infer_af", "Unknown"), ref)
        return self
