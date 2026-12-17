"""OpsMixin: ``ops`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from gwaslab_agent.common.registry import op
import numpy as np

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.sumstats import Sumstats


class OpsMixin:
    """``ops`` ops; mixed into ``Sumstats``."""

    @op(group="ops", input="sumstats", output="sumstats", topic="harmonize", cite=("hapmap3",))
    def infer_build(self, *, verbose: bool = True) -> "Sumstats":
        """Infer the genome build (19 or 38) from the positions of HapMap3 variants.

        Sets ``self.build`` and the STATUS ``build`` field (rows whose build is unknown or
        unchecked). When both builds match equally many variants nothing is inferred and the
        current build (``99`` if unknown) is kept; fewer than 10,000 matches give a build with
        ``low`` confidence.

        Parameters
        ----------
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``.
        """
        from gwaslab_agent.ops.infer_build import infer_build
        from gwaslab_agent.schema.chromosomes import require_human
        from gwaslab_agent.sumstats.meta import _sync_build
        require_human(self.species, "ops.infer_build")
        self.data, build, confidence = infer_build(self.data, log=self.log)
        if build == "99" and self._build != "99":
            self.log.warning(f"Build not inferred; keeping build {self._build}.", verbose=verbose)
            return self
        _sync_build(self, build, update_status=False, source="infer", confidence=confidence,
                    log=self.log, verbose=verbose and build != "99")
        return self

    # filter series ######################################################################
    @op(group="ops", input="sumstats", output="sumstats", needs=["CHR", "POS"], topic="select")
    def filter_region(self, *, region: Optional[str] = None, bed: Optional[Path] = None, keep: bool = True,
                      verbose: bool = True) -> "Sumstats":
        """Keep (or drop) the variants inside a region or the intervals of a BED file.

        Parameters
        ----------
        region : str, optional
            ``CHR:START-END`` (1-based, inclusive), e.g. ``6:25000000-34000000``.
        bed : Path, optional
            BED file of intervals (0-based, half-open). Give exactly one of ``region`` and ``bed``.
        keep : bool
            Keep the variants inside (``True``) or drop them (``False``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab_agent.ops.filter import filter_region
        self.data = filter_region(self.data, region=region, bed=bed, keep=keep, species=self.species,
                                  log=self.log)
        return self

    @op(group="ops", input="sumstats", output="sumstats", needs=["CHR", "POS"], topic="select")
    def filter_flanking(self, *, variant_ids: List[str], window_kb: int = 500, verbose: bool = True) -> "Sumstats":
        """Keep the variants within ``window_kb`` of the given variants.

        Parameters
        ----------
        variant_ids : list of str
            Variant ids (SNPID or rsID) defining the window centres; a missing id is an error.
        window_kb : int
            Half-width of each window in kb.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab_agent.ops.filter import filter_flanking
        self.data = filter_flanking(self.data, variant_ids=variant_ids, window_kb=window_kb,
                                    log=self.log)
        return self

    @op(group="ops", input="sumstats", output="sumstats", topic="select")
    def filter_value(self, *, expr: str, verbose: bool = True) -> "Sumstats":
        """Keep the variants for which a SQL boolean expression is true.

        Parameters
        ----------
        expr : str
            SQL WHERE-clause expression over column names, e.g. ``P < 5e-8 AND EAF > 0.01``.
            Use ``NOT (...)`` to exclude; rows where the expression is NULL are dropped.
            ``status_<field>`` reads a STATUS field as value names (``status_align = 'match'``;
            bit fields joined by ``|``: ``status_fixed LIKE '%swapped%'``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab_agent.ops.filter import filter_value
        self.data = filter_value(self.data, expr=expr, log=self.log)
        return self

    @op(group="ops", input="sumstats", output="sumstats", topic="select", cite_when={"hapmap3": "kind=\"hapmap3\""})
    def filter_variants(self, *, kind: Literal['snp', 'indel', 'palindromic', 'hla', 'hapmap3'],
                        keep: bool = True, build: Optional[str] = None, verbose: bool = True) -> "Sumstats":
        """Keep (or drop) the variants of one kind: SNPs, indels, palindromic SNPs, HLA or HapMap3.

        Parameters
        ----------
        kind : {"snp", "indel", "palindromic", "hla", "hapmap3"}
            Variant kind. ``hla`` is chr6:25,000,000-34,000,000; ``hapmap3`` matches the
            built-in HapMap3 list by rsID (CHR:POS for a missing rsID) and alleles.
        keep : bool
            Keep the variants of that kind (``True``) or drop them (``False``).
        build : str, optional
            Genome build for ``hapmap3`` (``19`` or ``38``); defaults to the build of the sumstats.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab_agent.ops.filter import filter_variants
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "filter_variants", kind=kind if kind in ("hla", "hapmap3") else None)
        if kind == "hapmap3" and build is None:
            build = self._build
        if kind == "hapmap3":
            from gwaslab_agent.common.registry import record_citation

            record_citation("hapmap3")
        self.data = filter_variants(self.data, kind=kind, keep=keep, build=build, log=self.log)
        return self

    @op(group="ops", input="sumstats", output="sumstats", needs=["STATUS"], topic="select")
    def filter_status(self, *, preset: Optional[str] = None,
                      fields: Optional[Dict[str, Union[str, List[str]]]] = None, keep: bool = True,
                      verbose: bool = True) -> "Sumstats":
        """Keep (or drop) the variants whose STATUS matches a preset and field conditions.

        Parameters
        ----------
        preset : str, optional
            STATUS preset that must hold: ``coords_ok``, ``alleles_ok``, ``harmonised``,
            ``switched`` (docs/StatusCode.md); several joined by ``,`` must all hold.
        fields : dict, optional
            ``field -> value`` conditions that must all hold, e.g. ``{"align": "match"}``; a
            value may be a list of names or names joined by ``|`` (``"match|flip"``).
        keep : bool
            Keep the matching variants (``True``) or drop them (``False``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab_agent.ops.filter import filter_status
        self.data = filter_status(self.data, preset=preset, fields=fields, keep=keep, log=self.log)
        return self

    @op(group="ops", input="sumstats", output="sumstats", topic="select")
    def search(self, *, variant_ids: List[str], verbose: bool = True) -> "Sumstats":
        """Keep the variants matching the given ids.

        Parameters
        ----------
        variant_ids : list of str
            rsIDs, SNPIDs, ``CHR:POS`` or ``CHR:POS:A1:A2`` (either allele order).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab_agent.ops.filter import search_variants
        self.data = search_variants(self.data, variant_ids=variant_ids, species=self.species, log=self.log)
        return self

    @op(group="ops", input="sumstats", output="sumstats", topic="select")
    def random_variants(self, *, n_variants: Optional[int] = None, frac: Optional[float] = None,
                        seed: Optional[int] = None, verbose: bool = True) -> "Sumstats":
        """Keep a random sample of variants.

        Parameters
        ----------
        n_variants : int, optional
            Number of variants to keep.
        frac : float, optional
            Fraction of variants to keep. Give exactly one of ``n_variants`` and ``frac``.
        seed : int, optional
            Random seed; drawn when not given, then logged and kept in the step record.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab_agent.ops.filter import sample_variants
        self.data = sample_variants(self.data, n=n_variants, frac=frac, seed=seed, log=self.log)
        return self

    @op(requires=["network:optional"], group="ops", input="sumstats", output="table", topic="select", needs=("CHR", "POS", "MLOG10P|P"), cite=("gbmi_lead",), cite_when={"zhong_prentice2008": "winners_curse=True"})
    def get_lead(self, *, sig_level: float = 5e-8, window_kb: int = 500, use_p: bool = False,
                 anno: bool = False, wc_correction: bool = False, build: Optional[str] = None,
                 source: Literal['ensembl', 'refseq'] = "ensembl", gtf_path: Optional[Path] = None,
                 out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Return the lead variants of the significant loci.

        Parameters
        ----------
        sig_level : float
            Genome-wide significance threshold on P. A row is significant when P ≤ ``sig_level``;
            MLOG10P decides only where P is missing or 0 (underflow). No significant variant
            gives an empty table with the same columns.
        window_kb : int
            Significant variants more than this distance (kb) apart start a new locus; a locus
            can be longer than this when significant variants keep following each other.
        use_p : bool
            Rank by P instead of MLOG10P.
        anno : bool
            Add the nearest gene (LOCATION, GENE).
        wc_correction : bool
            Add winner's-curse-corrected effects (BETA_WC). A lead with missing BETA or SE ≤ 0
            gets a missing BETA_WC with a warning; ``sig_level`` below about 1e-16 raises
            ``InputError``.
        build : str, optional
            Genome build for ``anno``; defaults to the build of the sumstats.
        source : {"ensembl", "refseq"}
            Gene annotation source for ``anno``.
        gtf_path : Path, optional
            Custom GTF for ``anno``.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            One row per locus.
        """
        from gwaslab_agent.ops.signals import get_lead
        from gwaslab_agent.io.table import write_table
        output = get_lead(self.data, sig_level=sig_level, window_kb=window_kb, use_p=use_p, anno=anno,
                          wc_correction=wc_correction, build=build if build is not None else self.build,
                          source=source, gtf_path=gtf_path, log=self.log)
        write_table(output, out, log=self.log)
        return output

    @op(requires=["network:optional"], group="ops", input="sumstats", output="table", needs=["CHR", "POS"], topic="select", cite_when={"yengo2022": "by=\"DENSITY\" (default)"})
    def get_top(self, *, by: str = "DENSITY", min_value: Optional[float] = None, window_kb: int = 500,
                density_window_kb: int = 100, anno: bool = False, build: Optional[str] = None,
                source: Literal['ensembl', 'refseq'] = "ensembl", gtf_path: Optional[Path] = None,
                out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Return the top variant of each locus ranked by a numeric score (signal density by default).

        Parameters
        ----------
        by : str
            Score column to maximise; ``DENSITY`` is computed when absent.
        min_value : float, optional
            Only variants with a score of at least this value are considered.
        window_kb : int
            Variants within this distance (kb) of a higher-scoring variant belong to its locus.
        density_window_kb : int
            Window (kb) for computing DENSITY.
        anno : bool
            Add the nearest gene (LOCATION, GENE).
        build : str, optional
            Genome build for ``anno``; defaults to the build of the sumstats.
        source : {"ensembl", "refseq"}
            Gene annotation source for ``anno``.
        gtf_path : Path, optional
            Custom GTF for ``anno``.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            One row per locus.
        """
        from gwaslab_agent.ops.signals import get_top
        from gwaslab_agent.io.table import write_table
        if by == "DENSITY":
            from gwaslab_agent.common.registry import record_citation

            record_citation("yengo2022")
        output = get_top(self.data, by=by, min_value=min_value, window_kb=window_kb,
                         density_window_kb=density_window_kb, anno=anno,
                         build=build if build is not None else self.build, source=source, gtf_path=gtf_path,
                         log=self.log)
        write_table(output, out, log=self.log)
        return output

    @op(group="ops", input="sumstats", output="sumstats", needs=["CHR", "POS"], produces=["DENSITY"], topic="stats", cite=("yengo2022",))
    def get_density(self, *, window_kb: int = 100, verbose: bool = True) -> "Sumstats":
        """Add DENSITY: the number of other variants within ``window_kb`` of each variant.

        Parameters
        ----------
        window_kb : int
            Half-width of the window in kb.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, with DENSITY and rows sorted by CHR and POS.
        """
        from gwaslab_agent.ops.density import get_density
        self.data = get_density(self.data, window_kb=window_kb, log=self.log)
        return self

    @op(group="ops", input="sumstats", output="table", topic="annotation")
    def check_cis(self, *, known: Path, group_key: str, window_kb: int = 500, out: Optional[Path] = None,
                  verbose: bool = True) -> pd.DataFrame:
        """Label variants as cis or trans relative to the gene region of their group.

        Parameters
        ----------
        known : Path
            Table with ``group_key``, CHR, START and END (one region per group).
        group_key : str
            Column present in both tables that links a variant to its gene (e.g. GENE).
        window_kb : int
            Window in kb added to START and END.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The variants with CIS/TRANS (``Cis``, ``Trans`` or ``NoReference``), REF_CHR,
            REF_START and REF_END.
        """
        from gwaslab_agent.ops.signals import check_cis
        from gwaslab_agent.io.table import write_table
        output = check_cis(self.data, known=known, group_key=group_key, window_kb=window_kb,
                           log=self.log)
        write_table(output, out, log=self.log)
        return output

    @op(group="ops", input="sumstats", output="table", topic="annotation")
    def check_novel_set(self, *, known: Path, group_key: str, set_key: str = "SNPSET",
                        out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Mark whether each variant set overlaps a known variant set of the same group.

        Parameters
        ----------
        known : Path
            Table with SNPID (or rsID), ``group_key`` and ``set_key``.
        group_key : str
            Column shared by the sumstats and ``known`` that defines the groups.
        set_key : str
            Column holding the variant-set label.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The variants with KNOWN_SET, OVERLAP_VARIANT, KNOWN_SET_VARIANT, KNOWN_SET_SIZE,
            SUMSTATS_SET_VARIANT and SUMSTATS_SET_SIZE (one row per overlapping known set).
        """
        from gwaslab_agent.ops.signals import check_novel_set
        from gwaslab_agent.io.table import write_table
        output = check_novel_set(self.data, known=known, group_key=group_key, set_key=set_key,
                                 log=self.log)
        write_table(output, out, log=self.log)
        return output

    @op(group="ops", input="sumstats", output="table", topic="finemap", see_also="annotation")
    def check_cs_overlap(self, *, known: Path, group_key: str, set_key: str = "SNPSET",
                         out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Mark whether each credible set (``self.pipcs``) overlaps a known variant set.

        Parameters
        ----------
        known : Path
            Table with SNPID (or rsID), ``group_key`` and ``set_key``.
        group_key : str
            Column shared by the credible sets and ``known`` that defines the groups.
        set_key : str
            Column holding the variant-set label.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The credible-set variants with the overlap annotation.
        """
        from gwaslab_agent.ops.signals import check_novel_set
        from gwaslab_agent.io.table import write_table
        output = check_novel_set(self.pipcs, known=known, group_key=group_key, set_key=set_key,
                                 log=self.log)
        write_table(output, out, log=self.log)
        return output

    @op(requires=["network:optional"], group="ops", input="sumstats", output="table", topic="annotation")
    def annotate_genes(self, *, build: Optional[str] = None, source: Literal['ensembl', 'refseq'] = "ensembl",
                       gtf_path: Optional[Path] = None, out: Optional[Path] = None,
                       verbose: bool = True) -> pd.DataFrame:
        """Return the variants annotated with their nearest gene (LOCATION, GENE).

        Parameters
        ----------
        build : str, optional
            Genome build; defaults to the build of the sumstats.
        source : {"ensembl", "refseq"}
            Gene annotation source.
        gtf_path : Path, optional
            Custom GTF instead of the built-in annotation.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The variants with LOCATION and GENE. LOCATION is 0 inside a gene, otherwise the
            distance in bp to the nearest gene, negative when the variant lies before the gene's
            start and positive after its end (genomic coordinates, not the gene's strand); with no
            gene within 1 Mb, or CHR/POS missing, LOCATION = 1000000 and GENE = "Unknown".
        """
        from gwaslab_agent.ops.signals import annotate_genes
        from gwaslab_agent.io.table import write_table
        if gtf_path is None:
            from gwaslab_agent.schema.chromosomes import require_human
            require_human(self.species, "annotate_genes without gtf_path")
        output = annotate_genes(self.data, build=build if build is not None else self.build, source=source,
                                gtf_path=gtf_path, log=self.log)
        write_table(output, out, log=self.log)
        return output

    @op(group="ops", input="sumstats", output="sumstats", produces=["SNPR2", "F"], topic="stats", cite_when={"shim2015": "mode=\"q\" (quantitative trait)", "lee2012": "mode=\"b\" (liability-scale R² of a binary trait)"})
    def get_per_snp_r2(self, *, mode: Literal['q', 'b'] = "q", var_y: float = 1.0,
                       estimate_var_y: bool = False, n_case: Optional[int] = None,
                       n_control: Optional[int] = None, prevalence: Optional[float] = None,
                       k: Optional[int] = 1, adjusted: bool = False, verbose: bool = True) -> "Sumstats":
        """Add per-variant variance explained (SNPR2) and the F statistic (F).

        Parameters
        ----------
        mode : {"q", "b"}
            ``q``: quantitative trait; ``b``: binary trait (liability-scale R²).
        var_y : float
            Phenotype variance for ``q``.
        estimate_var_y : bool
            Estimate the phenotype variance from SE, N and EAF instead of ``var_y``.
        n_case : int, optional
            Cases for ``b`` when there is no N_CASE column.
        n_control : int, optional
            Controls for ``b`` when there is no N_CONTROL column.
        prevalence : float, optional
            Population prevalence for ``b``.
        k : int, optional
            Number of instruments in the F statistic; ``None`` uses the number of variants.
        adjusted : bool
            Also add ADJUSTED_SNPR2 and use it for F.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, with SNPR2 (and F when N is present).
        """
        from gwaslab_agent.common.registry import record_citation
        from gwaslab_agent.ops.h2 import get_per_snp_r2

        record_citation({"q": "shim2015", "b": "lee2012"}.get(mode, "shim2015"))
        self.data = get_per_snp_r2(self.data, mode=mode, var_y=var_y, estimate_var_y=estimate_var_y,
                                   n_case=n_case, n_control=n_control, prevalence=prevalence, k=k,
                                   adjusted=adjusted, log=self.log)
        return self

    @op(group="ops", input="sumstats", output="sumstats", produces=["N_EFF"], topic="stats", cite=("metal",))
    def get_ess(self, *, value: Optional[float] = None, verbose: bool = True) -> "Sumstats":
        """Add the effective sample size N_EFF of a case-control study.

        Parameters
        ----------
        value : float, optional
            Fixed N_EFF (> 0) for every variant; computed as 4 / (1/N_CASE + 1/N_CONTROL) when not given.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, with N_EFF.
        """
        from gwaslab_agent.ops.ess import get_ess
        self.data = get_ess(self.data, value=value, log=self.log)
        return self

    @op(group="ops", input="sumstats", output="value", topic="stats", cite=("genomic_control",))
    def get_gc(self, *, mode: Optional[Literal['P', 'MLOG10P', 'Z', 'CHISQ']] = None, level: float = 0.5,
               include_xymt: bool = True, verbose: bool = True) -> float:
        """Return the genomic inflation factor lambda GC (also stored in ``meta``).

        Parameters
        ----------
        mode : {"P", "MLOG10P", "Z", "CHISQ"}, optional
            Statistic to use. The first available of P, Z, CHISQ and MLOG10P is used when omitted.
        level : float
            Quantile of the observed and of the null chi-square distribution (0.5 = median), in (0, 1).
        include_xymt : bool
            Include chromosomes X, Y and MT.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        float
            Lambda GC.
        """
        from gwaslab_agent.ops.gc import get_gc
        output = get_gc(self.data, mode=mode, level=level, include_xymt=include_xymt,
                        species=self.species, log=self.log)
        self.meta["Genomic inflation factor"] = output
        return output

    @op(group="ops", input="sumstats", output="table", topic="finemap", cite=("abf",))
    def run_abf_finemapping(self, *, region: Optional[str] = None, variant_ids: Optional[List[str]] = None,
                            window_kb: int = 500, w: float = 0.2, coverage: float = 0.95,
                            out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Run approximate Bayes factor (ABF) fine-mapping of one locus, assuming one causal variant.

        Parameters
        ----------
        region : str, optional
            Locus as ``CHR:START-END``.
        variant_ids : list of str, optional
            Locus as the ``window_kb`` flanks of these variants. Give exactly one of ``region``
            and ``variant_ids``.
        window_kb : int
            Flank half-width (kb) for ``variant_ids``.
        w : float
            Prior standard deviation W of the effect size (> 0). Variants with a missing BETA or
            an SE that is not finite and > 0 are left out with a warning (PIP NaN).
        coverage : float
            Coverage of the credible set marked in CREDIBLE_SET.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The locus variants with log_ABF, PIP, log_PIP and CREDIBLE_SET.
        """
        from gwaslab_agent.common.errors import UsageError
        from gwaslab_agent.ops.abf_finemapping import run_abf_finemapping
        from gwaslab_agent.ops.filter import filter_flanking, filter_region
        from gwaslab_agent.io.table import write_table
        if (region is None) == (variant_ids is None):
            raise UsageError("give exactly one of region and variant_ids")
        if region is not None:
            locus = filter_region(self.data, region=region, species=self.species, log=self.log)
        else:
            locus = filter_flanking(self.data, variant_ids=variant_ids, window_kb=window_kb,
                                    log=self.log)
        output = run_abf_finemapping(locus, w=w, coverage=coverage, log=self.log)
        write_table(output, out, log=self.log)
        return output

    @op(group="ops", input="sumstats", output="files", topic="finemap", cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def get_ld_matrix_from_vcf(self, *, vcf_path: Path, region: str, tabix: Optional[str] = None,
                               out: Optional[Path] = None,
                               verbose: bool = True) -> Tuple[pd.DataFrame, np.ndarray]:
        """Compute the r² matrix of the variants of a region from a VCF reference panel.

        Parameters
        ----------
        vcf_path : Path
            Reference panel VCF/BCF (tabix-indexed);
            ``"auto"``: the 1000 Genomes panel of the study's ancestry and build.
        region : str
            ``CHR:START-END`` (1-based, inclusive).
        tabix : str, optional
            Path of the tabix binary; looked up on PATH when not given.
        out : Path, optional
            Directory to write ``chr<CHR>_<START>_<END>_sumstats.tsv.gz`` and ``..._ldmatrix.npy``.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        tuple of (pd.DataFrame, np.ndarray)
            The region's variants found in the panel (in matrix order) and their r² matrix.
            r is computed over samples with complete calls, so on chrX haploid (male) calls are
            treated as missing.
        """
        from gwaslab_agent.ops.ld import get_ld_matrix_from_vcf
        vcf_path = self._panel(vcf_path)
        return get_ld_matrix_from_vcf(self.data, vcf_path=vcf_path, region=region, tabix=tabix,
                                      export_path=out, species=self.species, log=self.log)
