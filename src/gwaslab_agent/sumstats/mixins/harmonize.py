"""HarmonizeMixin: ``harmonize`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

import gc
from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.sumstats import Sumstats


def _cite_harmonize(ref_infer: Any, basic_check: bool, ref_rsid_vcf: bool) -> Any:
    """Record the references of the harmonize steps that run (``cite_when`` of harmonize);
    return ``ref_infer`` unchanged."""
    from gwaslab_agent.common.registry import record_citation

    keys = (["vt_normalize"] if basic_check else []) + (["bcftools"] if ref_infer is not None else [])
    record_citation(*keys, *(["bcftools"] if ref_rsid_vcf and ref_infer is None else []))
    return ref_infer


class HarmonizeMixin:
    """``harmonize`` ops; mixed into ``Sumstats``."""

    @op(group="harmonize", input="sumstats", output="sumstats", needs=["CHR", "POS", "STATUS"], produces=["CHR", "POS"], requires=["network:optional"], topic="harmonize", cite=("ucsc_liftover", "kent2003"))
    def liftover(
        self,
        *,
        to_build: str,
        from_build: Optional[str] = None,
        chain_path: Optional[Path] = None,
        bridge_chain: bool = False,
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
bridge_chain : bool
    For GRCh37 → GRCh38, retry positions without an accepted primary mapping
    using the UCSC bridge chain. Download it when needed.
remove : bool
    Remove variants that do not map to the target build.
filter_by_status : bool
    Lift only variants whose STATUS marks CHR and POS as valid.
verbose : bool
    Write progress to the log.
"""
        from gwaslab_agent.harmonize.liftover import _liftover_variant

        if from_build is None:
            from_build = self.build
        result = _liftover_variant(
            self.data,
            from_build=from_build,
            to_build=to_build,
            chain_path=chain_path,
            bridge_chain=bridge_chain,
            remove=remove,
            filter_by_status=filter_by_status,
            mapper=self.mapper,
            log=self.log,
        )
        if result.data is self.data:
            return self
        self.data = result.data
        if result.build is not None:
            self.build = result.build
        self.meta["is_sorted"] = False
        self.meta["is_harmonised"] = False
        self._update_mapper_from_data()
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", topic="harmonize", cite_when={"bcftools": "ref_infer or ref_rsid_vcf given", "vt_normalize": "basic_check=True (default; normalizes indels)", "kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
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

        Steps: basic check (optional); ``check_ref`` and flipping with ``ref_seq``; strand inference
        with ``ref_infer``; rsIDs from ``ref_rsid_vcf``; duplicate removal (``remove``); sorting.

Parameters
----------
basic_check : bool
    Run the basic QC pipeline first (fix_id, fix_chr, fix_pos, fix_allele, check_sanity,
    normalize_allele, sorting).
ref_seq : Path, optional
    Reference genome FASTA for allele alignment and flipping.
ref_infer : Path, optional
    AF reference VCF/BCF for strand inference (bcftools); ``"auto"``: the study's 1000 Genomes panel.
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
>>> mysumstats.harmonize(ref_seq=gl.get_path("ucsc_genome_hg19"), ref_infer="auto")
"""
        ref_infer = _cite_harmonize(self._panel(ref_infer), basic_check is True, ref_rsid_vcf is not None)
        from gwaslab_agent.harmonize.assign_rsid import _assign_rsid
        from gwaslab_agent.harmonize.check_ref import _check_ref
        from gwaslab_agent.harmonize.harmonize import _prepare_rsid_overwrite
        from gwaslab_agent.qc.fix_sumstats import fix_id, remove_dup as remove_dup_variants
        from gwaslab_agent.qc.flip import flip_allele_stats
        from gwaslab_agent.qc.sort import sort_column, sort_coordinate
        from gwaslab_agent.qc.pipeline import _run_qc_core, run_substep
        from gwaslab_agent.harmonize.infer_af import _infer_strand_with_annotation
        from gwaslab_agent.harmonize.plan_report import write_compute_profile, write_run_plan
        from gwaslab_agent.harmonize.run_plan import detect_compute_profile, plan_harmonize_reference_steps
        from gwaslab_agent.sumstats.meta import _append_meta_record

        refs = self.meta["gwaslab"]["references"]
        if basic_check is True:
            self.data = _run_qc_core(
                self.data,
                chromosomes=getattr(self, "chromosomes", None),
                log=self.log,
                remove=remove,
                remove_dup=False,
                normalize=True,
                threads=threads,
                include_consistency=True,
            )
            self._update_mapper_from_data()
            gc.collect()

        # reference run plan (before heavy I/O)
        if ref_seq is not None or ref_infer is not None or ref_rsid_vcf is not None:
            n_rows = len(self.data)
            n_chr = int(self.data["CHR"].nunique()) if "CHR" in self.data.columns else 22
            write_compute_profile(self.log, detect_compute_profile())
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
            write_run_plan(self.log, ref_plan)

        allele_cols = ("CHR", "POS", "EA", "NEA", "STATUS")

        def sub(key: str, title: str, needs: tuple, fn: Callable[[pd.DataFrame], pd.DataFrame], run: bool = True) -> bool:
            before = self.data
            self.data = run_substep(self.data, key, title, needs, fn, log=self.log, run=run)
            return self.data is not before

        if ref_seq is not None:
            if sub("check_ref", "check alleles against the reference genome", allele_cols,
                   lambda t: _check_ref(t, ref_seq=ref_seq, mapper=self.mapper, log=self.log, log_run_plan=False)):
                refs["ref_seq"] = _append_meta_record(refs.get("ref_seq", "Unknown"), str(ref_seq))
                sub("flip_allele_stats", "flip allele-specific statistics", ("STATUS",),
                    lambda t: flip_allele_stats(t, log=self.log))
            gc.collect()

        if ref_infer is not None:
            if sub("infer_strand", "infer strand from reference allele frequencies", allele_cols + ("EAF",),
                   lambda t: _infer_strand_with_annotation(
                       t, path=ref_infer, assign_cols=(ref_alt_freq,), mapper=self.mapper, threads=threads,
                       extract_threads=extract_threads, maf_threshold=maf_threshold,
                       ref_maf_threshold=ref_maf_threshold, daf_tolerance=daf_tolerance, log=self.log,
                       log_run_plan=False)):
                refs["ref_infer"] = _append_meta_record(refs.get("ref_infer", "Unknown"), str(ref_infer))
                sub("flip_allele_stats", "flip allele-specific statistics", ("STATUS",),
                    lambda t: flip_allele_stats(t, log=self.log))
            gc.collect()

        if ref_rsid_vcf is not None:
            sub("fix_id", "rebuild SNPID from CHR, POS and alleles", (),
                lambda t: fix_id(t, log=self.log, fixid=True, fixsep=True, overwrite=True),
                run=ref_seq is not None or ref_infer is not None)
            if sub("assign_rsid", "assign rsID from the reference VCF/BCF", allele_cols,
                   lambda t: _assign_rsid(_prepare_rsid_overwrite(t, overwrite=overwrite, log=self.log),
                                          path=ref_rsid_vcf, threads=threads, extract_threads=extract_threads,
                                          overwrite="empty", mapper=self.mapper, log=self.log, log_run_plan=False)):
                refs["ref_rsid_vcf"] = _append_meta_record(refs.get("ref_rsid_vcf", "Unknown"), str(ref_rsid_vcf))
            gc.collect()

        sub("remove_dup", "remove duplicated/multiallelic variants", (),
            lambda t: remove_dup_variants(t, log=self.log), run=remove is True)
        sub("sort_coord", "sort the genome coordinates", ("CHR", "POS"),
            lambda t: sort_coordinate(t, log=self.log))
        sub("sort_column", "reorder the columns", (), lambda t: sort_column(t, log=self.log))
        gc.collect()
        self.meta["is_sorted"] = True
        self.meta["is_harmonised"] = True
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", topic="harmonize")
    def align_to_template(self, *, template: Path, fmt: str = "auto", verbose: bool = True) -> "Sumstats":
        """Align summary statistics to a template study by CHR, POS and alleles.

        Keep matching variants in template order. Statistics are oriented to the template's
        current EA and NEA.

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
        from gwaslab_agent.ops.merge import align_study_to_template
        from gwaslab_agent.sumstats.sumstats import Sumstats, load_gsf

        if isinstance(template, pd.DataFrame):
            mold = template
        elif hasattr(template, "data"):
            mold = template.data
        else:
            path = Path(template)
            if fmt == "gsf" or (fmt == "auto" and (path.suffix.lower() == ".gsf" or path.is_dir())):
                mold = load_gsf(path, verbose=False).data
            else:
                mold = Sumstats(str(path), fmt=fmt, verbose=False).data
        self.data = align_study_to_template(self.data, template=mold, log=self.log)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", needs=["CHR", "POS", "EA", "NEA", "STATUS"], topic="harmonize")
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
        from gwaslab_agent.harmonize.check_ref import _check_ref
        from gwaslab_agent.harmonize.steps import resolve_reference
        from gwaslab_agent.sumstats.meta import _append_meta_record

        ref_seq = resolve_reference(ref_path, ref_name, log=self.log)
        self.data = _check_ref(self.data, ref_seq=ref_seq, mapper=self.mapper, remove=remove,
                               log=self.log)
        refs = self.meta["gwaslab"]["references"]
        refs["ref_seq"] = _append_meta_record(refs.get("ref_seq", "Unknown"), ref_seq)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", needs=["CHR", "POS", "EA", "NEA", "EAF", "STATUS"], requires=["tool:bcftools"], topic="harmonize", cite=("bcftools",), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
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
        STATUS ``strand`` and ``panel`` (for indels also ``align`` by ``panel_af``) record the result. Allele statistics are not flipped here (see
        ``flip_allele_stats``).

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``);
    ``"auto"``: the 1000 Genomes panel of the study's ancestry and build.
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
        if ref_name == "auto":
            ref_path, ref_name = self._panel("auto"), None
        from gwaslab_agent.harmonize.infer_af import _infer_strand_with_annotation
        from gwaslab_agent.harmonize.steps import resolve_reference
        from gwaslab_agent.sumstats.meta import _append_meta_record

        ref_infer = resolve_reference(ref_path, ref_name, log=self.log)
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
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer"] = _append_meta_record(refs.get("ref_infer", "Unknown"), ref_infer)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", needs=["CHR", "POS", "EA", "NEA"], topic="harmonize")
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
        from gwaslab_agent.harmonize.assign_rsid import _annotate_sumstats
        from gwaslab_agent.harmonize.steps import resolve_reference

        path = resolve_reference(ref_path, ref_name, log=self.log, required=lookup_path is None)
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
        )
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", needs=["CHR", "POS", "EA", "NEA", "STATUS"], produces=["rsID"], topic="harmonize")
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
        from gwaslab_agent.harmonize.assign_rsid import _assign_rsid
        from gwaslab_agent.io.formats.vcf import is_vcf_file
        from gwaslab_agent.harmonize.steps import resolve_reference
        from gwaslab_agent.sumstats.meta import _append_meta_record

        path = resolve_reference(ref_path, ref_name, log=self.log, required=lookup_path is None)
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
        )
        refs = self.meta["gwaslab"]["references"]
        if is_vcf_file(path):
            refs["ref_rsid_vcf"] = _append_meta_record(refs.get("ref_rsid_vcf", "Unknown"), path)
        else:
            refs["ref_rsid_tsv"] = path
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", needs=["rsID"], produces=["CHR", "POS"], topic="harmonize")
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
        from gwaslab_agent.harmonize.rsid_to_chrpos import _parallelize_rsid_to_chrpos
        from gwaslab_agent.io.formats.vcf import is_vcf_file
        from gwaslab_agent.harmonize.steps import resolve_reference

        path = resolve_reference(ref_path, ref_name, log=self.log)
        if is_vcf_file(path):
            kwargs = {"ref_rsid_to_chrpos_vcf": path}
        else:
            kwargs = {"path": path}
        from gwaslab_agent.schema.build import _process_build

        build = _process_build(self.meta["gwaslab"]["genome_build"], log=self.log)
        self.data = _parallelize_rsid_to_chrpos(self.data, build=build, threads=threads, log=self.log,
                                                **kwargs)
        self.meta["is_sorted"] = False
        self._update_mapper_from_data()
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", needs=["CHR", "POS", "EA", "NEA", "EAF", "STATUS"], produces=["DAF"], requires=["tool:bcftools"], topic="harmonize", cite=("bcftools",), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def check_af(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        ref_alt_freq: str = "AF",
        threads: int = 6,
        reuse_lookup: bool = True,
        force: bool = False,
        daf_tolerance: float = 0.2,
        verbose: bool = True,
    ) -> "Sumstats":
        """Compute DAF, the difference between sumstats EAF and reference allele frequency.

        Reference frequencies are looked up in one sweep of the VCF/BCF with bcftools. By
        default only variants with STATUS ``coords_ok`` are compared.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``);
    ``"auto"``: the 1000 Genomes panel of the study's ancestry and build.
ref_alt_freq : str
    INFO field with the ALT allele frequency.
threads : int
    Number of bcftools threads.
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
force : bool
    Compare all variants regardless of STATUS.
daf_tolerance : float
    STATUS ``panel`` is ``concordant`` when |DAF| <= this, else ``discordant``
    (``af_missing`` without EAF, ``not_found`` without a panel AF).
verbose : bool
    Write progress to the log.
"""
        if ref_name == "auto":
            ref_path, ref_name = self._panel("auto"), None
        from gwaslab_agent.harmonize.check_af import _check_af_with_annotation
        from gwaslab_agent.harmonize.steps import resolve_reference
        from gwaslab_agent.sumstats.meta import _append_meta_record

        ref = resolve_reference(ref_path, ref_name, log=self.log)
        self.data = _check_af_with_annotation(
            self.data,
            path=ref,
            ref_alt_freq=ref_alt_freq,
            mapper=self.mapper,
            threads=threads,
            reuse_lookup=reuse_lookup,
            force=force,
            daf_tolerance=daf_tolerance,
            log=self.log,
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer_daf"] = _append_meta_record(refs.get("ref_infer_daf", "Unknown"), ref)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", needs=["CHR", "POS", "EA", "NEA", "STATUS"], produces=["EAF"], requires=["tool:bcftools"], topic="harmonize", cite=("bcftools",), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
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
        default only variants with STATUS ``coords_ok`` are filled.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``);
    ``"auto"``: the 1000 Genomes panel of the study's ancestry and build.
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
        if ref_name == "auto":
            ref_path, ref_name = self._panel("auto"), None
        from gwaslab_agent.harmonize.check_af import _infer_af_with_annotation
        from gwaslab_agent.harmonize.steps import resolve_reference
        from gwaslab_agent.sumstats.meta import _append_meta_record

        ref = resolve_reference(ref_path, ref_name, log=self.log)
        self.data = _infer_af_with_annotation(
            self.data,
            path=ref,
            ref_alt_freq=ref_alt_freq,
            mapper=self.mapper,
            threads=threads,
            reuse_lookup=reuse_lookup,
            force=force,
            log=self.log,
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer_af"] = _append_meta_record(refs.get("ref_infer_af", "Unknown"), ref)
        return self
