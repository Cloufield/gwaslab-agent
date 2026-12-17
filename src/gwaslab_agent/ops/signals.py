"""L2 ops: lead and top variants in sliding windows, nearest-gene annotation, and
cis/trans and known-set checks of lead variants."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.core.gene_intervals import (
    index_gene_intervals,
    locate_gene_intervals,
)
from gwaslab_agent.algorithm.finemapping.winners_curse import winners_curse_correct
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.io.formats.gtf import (
    gtf_to_all_gene,
    gtf_to_protein_coding,
    read_gtf,
)
from gwaslab_agent.io.formats.tabular import read_delimited
from gwaslab_agent.ops.density import get_density
from gwaslab_agent.ops.filter import chrom_as_number, pos_as_number
from gwaslab_agent.reference.download import check_and_download
from gwaslab_agent.schema.build import _process_build
from gwaslab_agent.schema.chromosomes import get_chr_to_NC, get_number_to_chr

_GTF_REFERENCES = {
    ("ensembl", "19"): ("ensembl_hg19_gtf", "GRCh37"),
    ("ensembl", "38"): ("ensembl_hg38_gtf", "GRCh38"),
    ("refseq", "19"): ("refseq_hg19_gtf", "GRCh37"),
    ("refseq", "38"): ("refseq_hg38_gtf", "GRCh38"),
}


def _numeric_coordinates(sumstats: pd.DataFrame) -> pd.DataFrame:
    """CHR as Int64 chromosome numbers and POS as Int64 (a new frame; the input is unchanged)."""
    return sumstats.assign(CHR=chrom_as_number(sumstats["CHR"]), POS=pos_as_number(sumstats["POS"]))


def get_lead(
    sumstats: pd.DataFrame,
    *,
    sig_level: float = 5e-8,
    window_kb: int = 500,
    use_p: bool = False,
    anno: bool = False,
    wc_correction: bool = False,
    build: Optional[str] = None,
    source: Literal["ensembl", "refseq"] = "ensembl",
    gtf_path: Optional[Path] = None,
    p_col: str = "P",
    mlog10p_col: str = "MLOG10P",
    log: Log,
) -> pd.DataFrame:
    """Extract lead variants: the most significant variant of each cluster of significant variants.

    Significant variants at most ``window_kb`` apart are clustered; the variant with the
    largest MLOG10P (or smallest P) of each cluster is its lead. With a ``TRAIT`` column
    (QTL tables: one molecular phenotype per row) clusters are formed per TRAIT.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR, POS and MLOG10P or P.
    sig_level : float
        Significance threshold on the P scale (``P <= sig_level``). On the MLOG10P path a
        variant with MLOG10P and a finite, non-zero P is significant when its P passes, so a
        Float32 MLOG10P near the threshold gives the same leads as P; MLOG10P (in float64)
        decides when P is absent, missing or underflowed to 0.
    window_kb : int
        Two significant variants more than this distance (kb) apart, with no significant
        variant between them, are in different loci; a locus can be longer than ``window_kb``.
    use_p : bool
        Use P even when MLOG10P exists.
    anno : bool
        Add the nearest gene (columns LOCATION and GENE).
    wc_correction : bool
        Add winner's-curse-corrected effects as BETA_WC; NaN, with a warning, for a lead
        whose BETA or SE is missing, SE is not positive, or the correction has no solution.
    build : str, optional
        Genome build (``19`` or ``38``); needed only with ``anno``.
    source : {"ensembl", "refseq"}
        Gene annotation source for ``anno``.
    gtf_path : Path, optional
        Custom GTF for ``anno``.
    p_col : str
        P column; only internal callers on multi-study tables (``P_MIN``) change it.
    mlog10p_col : str
        MLOG10P column; see ``p_col``.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        Lead variants with the input columns (CHR and POS as integers, plus LOCATION and
        GENE with ``anno`` and BETA_WC with ``wc_correction``); the same columns and
        dtypes with no rows when no variant reaches ``sig_level``.
    """
    if not 0 < sig_level <= 1:
        raise InputError(f"get_lead: sig_level must be in (0, 1], got {sig_level}")
    if window_kb < 0:
        raise InputError(f"get_lead: window_kb must be >= 0, got {window_kb}")
    if wc_correction and not {"BETA", "SE"} <= set(sumstats.columns):
        raise InputError("get_lead with wc_correction needs columns BETA and SE", hint_op="qc.fill_data")
    if wc_correction and 1.0 - sig_level == 1.0:
        raise InputError(f"get_lead: sig_level {sig_level} is too small for the winner's curse correction "
                         "(the selection threshold is not finite in float64)")
    log.write(f" -Processing {len(sumstats)} variants...")
    log.write(f" -Significance threshold : {sig_level}")
    data = _numeric_coordinates(sumstats)
    data = data.assign(__ID=np.arange(len(data)))
    if not use_p and mlog10p_col in data.columns:
        log.write(f" -Using {mlog10p_col} for extracting lead variants...")
        score = pd.to_numeric(data[mlog10p_col], errors="coerce").astype("float64")
        data = data.assign(__SCORE=-score)
        sig = data.loc[_mlog10p_significant(data, score, sig_level, p_col)]
    elif p_col in data.columns:
        log.write(f" -Using {p_col} for extracting lead variants...")
        score = pd.to_numeric(data[p_col], errors="coerce")
        data = data.assign(__SCORE=score)
        sig = data.loc[score <= sig_level]
    else:
        raise InputError(f"get_lead needs {mlog10p_col} or {p_col}", hint_op="qc.fill_data")
    no_coord = sig["CHR"].isna() | sig["POS"].isna()
    if no_coord.any():
        log.warning(f" -Skipped {int(no_coord.sum())} significant variants without a valid CHR or POS")
        sig = sig.loc[~no_coord]
    log.write(f" -Found {len(sig)} significant variants in total...")
    sig = sig.sort_values(["CHR", "POS"])
    if len(sig) == 0:
        log.write(" -No lead snps at given significance threshold!")
        empty = sig.drop(columns=["__SCORE", "__ID"])
        if anno:
            empty = empty.assign(LOCATION=pd.Series(dtype="int64"), GENE=pd.Series(dtype="object"))
        return empty.assign(BETA_WC=pd.Series(dtype="float64")) if wc_correction else empty
    log.write(f" -Grouping into loci: a new locus starts where significant variants are more than "
              f"{window_kb} kb apart" + (" (per TRAIT)" if "TRAIT" in sig.columns else ""))
    groups = sig.groupby("TRAIT", sort=False, dropna=False) if "TRAIT" in sig.columns else [(None, sig)]
    ids = [i for _, g in groups for i in _collect_leads_generic(g, "CHR", "POS", window_kb, "__SCORE", "__ID",
                                                                 maximize=False)]
    log.write(f" -Identified {len(ids)} lead variants!")
    output = sig.loc[sig["__ID"].isin(ids)].drop(columns=["__SCORE", "__ID"])
    if anno and len(output) > 0:
        output = annotate_genes(output, build=build, source=source, gtf_path=gtf_path, log=log)
    if wc_correction:
        from gwaslab_agent.common.registry import record_citation

        log.write(" -Conducting Winner's Curse correction for BETA...")
        record_citation("zhong_prentice2008")
        output = output.assign(BETA_WC=_correct_winners_curse_rows(output["BETA"], output["SE"],
                                                                  sig_level=sig_level, log=log))
    return output


def _mlog10p_significant(data: pd.DataFrame, score: pd.Series, sig_level: float, p_col: str) -> pd.Series:
    """MLOG10P >= -log10(sig_level) in float64; where MLOG10P is present, a finite non-zero P decides.

    A Float32 MLOG10P cannot separate P = 5e-8 from P = 5.0000001e-8 (both round to the same
    value), so the P column, when there is one, keeps the threshold identical to the P path.
    """
    sig = score >= -np.log10(sig_level)
    if p_col in data.columns:
        p = pd.to_numeric(data[p_col], errors="coerce").astype("float64")
        usable = score.notna() & p.notna() & np.isfinite(p) & (p > 0)
        sig = sig.where(~usable, p <= sig_level)
    return sig.fillna(False).astype(bool)


def _correct_winners_curse_rows(beta: pd.Series, se: pd.Series, *, sig_level: float, log: Log) -> np.ndarray:
    """Winner's-curse-corrected BETA per row; NaN with a warning where the correction is undefined.

    A row gets NaN when BETA or SE is missing, SE is not positive, or the bias equation has
    no root in its search interval; the other rows are corrected as usual.
    """
    b = pd.to_numeric(beta, errors="coerce").to_numpy(dtype="float64", na_value=np.nan)
    s = pd.to_numeric(se, errors="coerce").to_numpy(dtype="float64", na_value=np.nan)
    out = np.full(len(b), np.nan)
    for i in np.flatnonzero(np.isfinite(b) & np.isfinite(s) & (s > 0)):
        try:
            out[i] = winners_curse_correct(b[i], s[i], sig_level=sig_level)
        except (ValueError, RuntimeError, ZeroDivisionError):
            continue
    n_missing = int(np.isnan(out).sum())
    if n_missing:
        log.warning(f" -Winner's curse correction undefined for {n_missing} variant(s) "
                    "(missing BETA/SE, SE <= 0 or no solution); BETA_WC set to NaN")
    return out


def get_top(
    sumstats: pd.DataFrame,
    *,
    by: str = "DENSITY",
    min_value: Optional[float] = None,
    window_kb: int = 500,
    density_window_kb: int = 100,
    anno: bool = False,
    build: Optional[str] = None,
    source: Literal["ensembl", "refseq"] = "ensembl",
    gtf_path: Optional[Path] = None,
    log: Log,
) -> pd.DataFrame:
    """Extract top variants: the variant with the largest ``by`` value in each window cluster
    (per TRAIT when the table has a TRAIT column, as in QTL formats).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR and POS.
    by : str
        Column whose maximum selects the top variant; DENSITY is computed when missing.
    min_value : float, optional
        Only variants with ``by >= min_value`` are considered; default is the median of
        the per-chromosome maxima.
    window_kb : int
        Distance in kb that separates two clusters.
    density_window_kb : int
        Window in kb for computing DENSITY when it is missing.
    anno : bool
        Add the nearest gene (columns LOCATION and GENE).
    build : str, optional
        Genome build (``19`` or ``38``); needed only with ``anno``.
    source : {"ensembl", "refseq"}
        Gene annotation source for ``anno``.
    gtf_path : Path, optional
        Custom GTF for ``anno``.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        Top variants; empty when none passes ``min_value``.
    """
    log.write(f" -Sliding window size for extracting top: {window_kb} kb")
    data = _numeric_coordinates(sumstats)
    if by == "DENSITY" and "DENSITY" not in data.columns:
        data = get_density(data, window_kb=density_window_kb, log=log)
    if by not in data.columns:
        raise InputError(f"get_top needs column {by}")
    data = data.assign(__ID=np.arange(len(data)), __BYNUM=pd.to_numeric(data[by], errors="coerce"))
    sig = data.loc[data["__BYNUM"].notna()]
    if min_value is None:
        chr_max = sig.groupby("CHR", sort=False)["__BYNUM"].max()
        min_value = float(chr_max.median()) if len(chr_max) > 0 else None
    if min_value is not None:
        sig = sig.loc[sig["__BYNUM"] >= min_value]
        log.write(f" -Using {by} threshold: {min_value}")
    sig = sig.sort_values(["CHR", "POS"])
    if len(sig) == 0:
        log.write(f" -No variants passing {by} threshold or valid metric")
        return data.iloc[0:0].drop(columns=["__ID", "__BYNUM"])
    groups = sig.groupby("TRAIT", sort=False, dropna=False) if "TRAIT" in sig.columns else [(None, sig)]
    ids = [i for _, g in groups for i in _collect_leads_generic(g, "CHR", "POS", window_kb, "__BYNUM", "__ID",
                                                                 maximize=True)]
    log.write(f" -Identified {len(ids)} top variants" + (" (per TRAIT)!" if "TRAIT" in sig.columns else "!"))
    output = sig.loc[sig["__ID"].isin(ids)].drop(columns=["__BYNUM", "__ID"])
    if anno and len(output) > 0:
        output = annotate_genes(output, build=build, source=source, gtf_path=gtf_path, log=log)
    return output


def _collect_leads_generic(
    df: pd.DataFrame,
    chrom: str,
    pos: str,
    window_kb: int,
    score_col: str,
    id_col: str,
    maximize: bool = True,
) -> list[Any]:
    """Return ``id_col`` of the best-scoring row of every window cluster (rows sorted by CHR, POS)."""
    if len(df) == 0:
        return []
    df = df.loc[df[chrom].notna() & df[pos].notna()]
    if len(df) == 0 or df[score_col].notna().sum() == 0:
        return []
    from gwaslab_agent.algorithm.leads.window import cluster_ids_from_positions

    cluster_id = cluster_ids_from_positions(df[chrom].to_numpy(), df[pos].to_numpy(), window_kb * 1000)
    grouped = df.assign(__CLUSTER_ID=cluster_id).groupby("__CLUSTER_ID", sort=False)[score_col]
    idx = (grouped.idxmax() if maximize else grouped.idxmin()).dropna()
    if len(idx) == 0:
        return []
    return df.loc[idx.values, id_col].tolist()


class SimpleGenome:
    """Simple replacement for pyensembl.Genome that uses local GTF files.
    Provides gene_names_at_locus and gene_ids_at_locus methods.
"""
    def __init__(self, gtf_path_or_url, reference_name=None, annotation_name=None):
        """Initialize with a GTF file path.
        
Parameters
----------
gtf_path_or_url : str
    Path to GTF file (can be gzipped)
reference_name : str, optional
    Reference name (for compatibility, not used)
annotation_name : str, optional
    Annotation name (for compatibility, not used)
"""
        self.gtf_path = gtf_path_or_url
        self._genes_df = None
        self._indexed = False
        self._gene_rows = {}
        self._gene_intervals = {}
    
    def index(self):
        """Load and index the GTF file. This is called automatically on first query.
"""
        if not self._indexed:
            # Load GTF file and filter to gene features
            self._genes_df = read_gtf(
                self.gtf_path,
                features={'gene'},
                usecols=['seqname', 'start', 'end', 'gene_id', 'gene_name'],
                expand_attribute_column=True
            )
            # Ensure seqname is string for consistent matching
            self._genes_df['seqname'] = self._genes_df['seqname'].astype("string")
            usable = self._genes_df["start"].le(self._genes_df["end"]).fillna(False)
            rows = np.flatnonzero(usable)
            contigs = self._genes_df["seqname"].iloc[rows]
            groups = contigs.groupby(contigs, sort=False).indices
            self._gene_rows = {contig: rows[members] for contig, members in groups.items()}
            self._indexed = True
    
    def _ensure_indexed(self):
        """Ensure the GTF is loaded and indexed.
"""
        if not self._indexed:
            self.index()
    
    def _normalize_contig(self, contig):
        """Normalize chromosome/contig name for matching.
"""
        # Use ChromosomeMapper for normalization
        # Normalize to string format (preserves NC format, converts numeric to string)
        # Default to human species if not specified
        mapper = ChromosomeMapper(species="homo sapiens", log=Log(verbose=False))
        # Detect format and convert to string
        mapper.detect_sumstats_format(pd.Series([contig]))
        normalized = mapper.to_string(contig)
        return str(normalized)
    
    def gene_names_at_locus(self, contig, position):
        """Get gene names at a specific genomic position.
        
Parameters
----------
contig : str
    Chromosome/contig name (e.g., "1", "X", "chr1")
position : int
    Genomic position (1-based)
Returns
-------
        list
            List of gene names at the position (empty if none)
"""
        self._ensure_indexed()
        contig_norm = self._normalize_contig(contig)
        
        # Filter genes that overlap this position
        mask = (
            (self._genes_df['seqname'] == contig_norm) &
            (self._genes_df['start'] <= position) &
            (self._genes_df['end'] >= position)
        )
        matching_genes = self._genes_df[mask]
        
        if len(matching_genes) == 0:
            return []
        
        # Get unique gene names, filtering out None/NaN
        gene_names = matching_genes['gene_name'].dropna().unique().tolist()
        # Filter out empty strings
        gene_names = [g for g in gene_names if g and str(g).strip()]
        return gene_names
    
    def gene_ids_at_locus(self, contig, position):
        """Get gene IDs at a specific genomic position.
        
Parameters
----------
contig : str
    Chromosome/contig name (e.g., "1", "X", "chr1")
position : int
    Genomic position (1-based)
Returns
-------
        list
            List of gene IDs at the position (empty if none)
"""
        self._ensure_indexed()
        contig_norm = self._normalize_contig(contig)
        
        # Filter genes that overlap this position
        mask = (
            (self._genes_df['seqname'] == contig_norm) &
            (self._genes_df['start'] <= position) &
            (self._genes_df['end'] >= position)
        )
        matching_genes = self._genes_df[mask]
        
        if len(matching_genes) == 0:
            return []
        
        # Get unique gene IDs, filtering out None/NaN
        gene_ids = matching_genes['gene_id'].dropna().unique().tolist()
        # Filter out empty strings
        gene_ids = [g for g in gene_ids if g and str(g).strip()]
        return gene_ids
    
    def closest_gene(self, chrom, pos, use_gene_id=False, max_distance=1000000):
        """Find the closest gene to a given chromosome and position.
        
Parameters
----------
chrom : str or int
    Chromosome number or name (e.g., "1", "X", 23, or NC_ format for RefSeq)
pos : int
    Genomic position (1-based)
use_gene_id : bool, default False
    If True, use gene_id instead of gene_name (for RefSeq)
max_distance : int, default 1000000
    Maximum distance to search for genes (1Mb default)
Returns
-------
        tuple
            (distance, gene_names) where:
            - distance: int, distance to gene (0 if within gene, negative if upstream, positive if downstream)
            - gene_names: str, comma-separated gene names (or "intergenic" if no gene found)
"""
        self._ensure_indexed()
        
        # Normalize chromosome name
        contig_norm = self._normalize_contig(str(chrom))
        
        # Filter genes on this chromosome
        chr_genes = self._genes_df[self._genes_df['seqname'] == contig_norm].copy()
        
        if len(chr_genes) == 0:
            return max_distance, "intergenic"
        
        # Check if position is within any gene
        within_genes = chr_genes[
            (chr_genes['start'] <= pos) & (chr_genes['end'] >= pos)
        ]
        
        if len(within_genes) > 0:
            # Position is within gene(s)
            if use_gene_id:
                gene_col = 'gene_id'
            else:
                gene_col = 'gene_name'
            gene_names = within_genes[gene_col].dropna().unique().tolist()
            gene_names = [str(g).strip() for g in gene_names if g and str(g).strip()]
            if gene_names:
                return 0, ",".join(gene_names)
        
        # Calculate distances to all genes
        # Distance is negative if upstream, positive if downstream
        # If position is before gene start: distance = start - pos (positive = downstream)
        # If position is after gene end: distance = pos - end (positive = downstream)
        # We want the minimum absolute distance
        distances = []
        for _, gene in chr_genes.iterrows():
            if pos < gene['start']:
                # Position is upstream of gene
                dist = gene['start'] - pos
            elif pos > gene['end']:
                # Position is downstream of gene
                dist = pos - gene['end']
            else:
                # Shouldn't happen (we checked above), but handle it
                dist = 0
            
            if dist <= max_distance:
                distances.append((dist, gene))
        
        if not distances:
            return max_distance, "intergenic"
        
        # Find the closest gene(s)
        min_dist = min(d[0] for d in distances)
        closest_genes = [d[1] for d in distances if d[0] == min_dist]
        
        # Get gene names
        if use_gene_id:
            gene_col = 'gene_id'
        else:
            gene_col = 'gene_name'
        
        gene_names = [str(g[gene_col]).strip() for g in closest_genes 
                     if g[gene_col] and str(g[gene_col]).strip()]
        
        if not gene_names:
            return min_dist, "intergenic"
        
        # Determine if upstream or downstream
        # Check the first closest gene to determine direction
        first_gene = closest_genes[0]
        if pos < first_gene['start']:
            # Upstream
            distance = -min_dist
        else:
            # Downstream
            distance = min_dist
        
        return distance, ",".join(gene_names)
    
    def closest_genes_vectorized(self, chrom, positions, use_gene_id=False, max_distance=1000000):
        """Find closest genes for multiple positions on the same chromosome (vectorized).
        
Parameters
----------
chrom : str or int
    Chromosome number or name
positions : array-like
    Array of genomic positions (1-based)
use_gene_id : bool, default False
    If True, use gene_id instead of gene_name
max_distance : int, default 1000000
    Maximum distance to search for genes
Returns
-------
        pandas.DataFrame
            DataFrame with columns ['distance', 'gene_names'] and same index as positions
"""
        self._ensure_indexed()
        
        contig = self._normalize_contig(str(chrom))
        distances = np.full(len(positions), max_distance, dtype=np.int64)
        names = np.full(len(positions), "intergenic", dtype=object)

        if contig in self._gene_rows and len(positions):
            genes = self._genes_df.iloc[self._gene_rows[contig]]
            if contig not in self._gene_intervals:
                self._gene_intervals[contig] = index_gene_intervals(
                    genes["start"].to_numpy(dtype=np.int64), ends=genes["end"].to_numpy(dtype=np.int64),
                )
            intervals = self._gene_intervals[contig]
            gene_col = "gene_id" if use_gene_id else "gene_name"
            labels = genes[gene_col].fillna("").astype("string").str.strip().tolist()
            span_names = np.array([
                ",".join(labels[row] for row in span if labels[row]) for span in intervals.genes
            ], dtype=object)

            selected, signed, ties = locate_gene_intervals(
                np.asarray(positions, dtype=np.int64), intervals=intervals, max_distance=max_distance,
            )
            matched = np.flatnonzero((selected >= 0) & ~ties)
            matched_names = span_names[selected[matched]]
            has_names = matched_names != ""
            names[matched[has_names]] = matched_names[has_names]
            keep_distance = has_names | (signed[matched] == 0)
            distances[matched[keep_distance]] = signed[matched[keep_distance]]

            if ties.any():
                rows = np.flatnonzero(ties)
                gaps, inverse = np.unique(selected[rows], return_inverse=True)
                gap_names, signs = [], []
                for left_span in gaps:
                    left, right = intervals.genes[left_span:left_span + 2]
                    # Use reference order for the labels and for the distance sign, even if
                    # the first equidistant gene has no name.
                    gap_names.append(",".join(labels[row] for row in sorted((*left, *right)) if labels[row]))
                    signs.append(1 if left[0] < right[0] else -1)
                tied_names = np.asarray(gap_names, dtype=object)[inverse]
                named = tied_names != ""
                names[rows[named]] = tied_names[named]
                distances[rows[named]] = np.asarray(signs)[inverse[named]] * signed[rows[named]]

        return pd.DataFrame({"distance": distances, "gene_names": names})


Genome = SimpleGenome

# LOCATION of a variant with no gene within the search distance (1 Mb).
_NO_GENE_DISTANCE = 1_000_000


def annotate_genes(
    sumstats: pd.DataFrame,
    *,
    build: Optional[str] = None,
    source: Literal["ensembl", "refseq"] = "ensembl",
    gtf_path: Optional[Path] = None,
    log: Log,
) -> pd.DataFrame:
    """Annotate variants with the nearest gene (protein-coding genes of the default GTF).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Variants with CHR and POS.
    build : str
        Genome build, ``"19"`` or ``"38"``; required (an unknown build raises).
    source : {"ensembl", "refseq"}
        Annotation source of the default GTF (downloaded on first use).
    gtf_path : Path, optional
        Custom GTF; all its genes are used.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The input with LOCATION and GENE added. LOCATION is the distance in bp to the
        nearest gene: 0 inside it, negative when the variant lies at a smaller genomic
        coordinate than the gene (before its start), positive after its end; the sign follows
        genomic coordinates, not the gene's strand. Equidistant genes are joined with commas.
        When no gene lies within 1 Mb on the
        chromosome, or CHR or POS is missing, LOCATION is the sentinel 1000000 and GENE is
        ``Unknown``.
    """
    build = None if build is None else _process_build(build, log=log)
    if build in (None, "99", "Unknown"):
        raise InputError("gene annotation needs the genome build (19 or 38); run infer_build() or "
                         "set_build(), or pass build=", hint_op="ops.infer_build")
    if (source, build) not in _GTF_REFERENCES:
        raise InputError(f"no {source} gene annotation for build {build!r}; use build 19 or 38")
    ref_name, reference_name = _GTF_REFERENCES[(source, build)]
    if gtf_path is None:
        log.write(f" -Assigning gene names using {ref_name} for protein coding genes")
        gtf = gtf_to_protein_coding(check_and_download(ref_name), log=log)
    else:
        log.write(f" -Using user-provided gtf: {gtf_path}")
        gtf = gtf_to_all_gene(str(gtf_path), log=log)
    if len(sumstats) == 0:
        return sumstats.assign(LOCATION=pd.Series(dtype="int64"), GENE=pd.Series(dtype="object"))
    genome = Genome(reference_name=reference_name, annotation_name=source.capitalize(), gtf_path_or_url=gtf)
    log.write(" -Loading and indexing GTF file...")
    genome.index()
    location = pd.Series(_NO_GENE_DISTANCE, index=sumstats.index, dtype="int64")
    gene = pd.Series("Unknown", index=sumstats.index, dtype="object")
    located = (sumstats["CHR"].notna() & sumstats["POS"].notna()).to_numpy(dtype=bool)
    if not located.all():
        log.warning(f" -Skipped {int((~located).sum())} variants without CHR or POS (GENE=Unknown)")
    chroms = sumstats.loc[located, "CHR"].unique()
    for chrom in chroms:
        on_chr = located & (sumstats["CHR"] == chrom).to_numpy(dtype=bool, na_value=False)
        if not on_chr.any():
            continue
        if source == "refseq":
            query_chrom = get_chr_to_NC(build=build)[get_number_to_chr()[chrom]]
        else:
            query_chrom = chrom
        result = genome.closest_genes_vectorized(query_chrom, sumstats.loc[on_chr, "POS"].values,
                                                 use_gene_id=(source == "refseq"))
        location[on_chr] = result["distance"].values
        gene[on_chr] = result["gene_names"].values
        if len(chroms) > 1:
            log.write(f"   -Processed {int(on_chr.sum())} variants on chromosome {chrom}")
    gene = gene.replace({"": "Unknown", "intergenic": "Unknown"})
    return sumstats.assign(LOCATION=location, GENE=gene)


def _read_known(known: Path | pd.DataFrame) -> pd.DataFrame:
    if isinstance(known, pd.DataFrame):
        return known
    path = Path(known)
    if not path.is_file():
        raise InputError(f"known table not found: {path}")
    return read_delimited(path, sep=r"\s+", dtype={"CHR": "string", "POS": "Int64"})


def check_cis(
    sumstats: pd.DataFrame,
    *,
    known: Path | pd.DataFrame,
    group_key: str,
    window_kb: int = 500,
    log: Log,
) -> pd.DataFrame:
    """Label variants as cis or trans relative to the gene of their group.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Variants (usually lead variants) with CHR, POS and the ``group_key`` column.
    known : Path or pd.DataFrame
        Table with ``group_key``, CHR, START and END (one region per group). CHR may be a
        number or text (``X``, ``chr1``); both tables are compared as chromosome numbers.
    group_key : str
        Column present in both tables that links a variant to its gene (e.g. GENE).
    window_kb : int
        Window in kb added to START and END.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The input with CIS/TRANS (``Cis``, ``Trans`` or ``NoReference``), REF_CHR (chromosome
        number), REF_START and REF_END.
    """
    reference = _read_known(known)
    if len(reference) < 1:
        raise InputError("known must list GENE, CHR, START and END")
    if group_key not in reference.columns or group_key not in sumstats.columns:
        raise InputError(f"group_key {group_key!r} must be a column of both the sumstats and the known table")
    reference = reference.assign(CHR=chrom_as_number(reference["CHR"])).astype(
        {"START": "Int64", "END": "Int64"}).drop_duplicates(subset=group_key)
    log.write(f" -Number of groups in sumstats: {sumstats[group_key].nunique()}")
    log.write(f" -Number of groups in reference: {reference[group_key].nunique()}")
    log.write(f" -Window size in kb adding to start and end: {window_kb}...")
    ref = reference.set_index(group_key)[["CHR", "START", "END"]]
    joined = ref.reindex(sumstats[group_key].to_numpy())
    joined.index = sumstats.index
    has_ref = joined["CHR"].notna().to_numpy(dtype=bool)
    missing = sumstats.loc[~has_ref, group_key].unique()
    if len(missing) > 0:
        log.write(f" -Groups not in reference: {','.join(map(str, missing))}")
    window = window_kb * 1000
    pos = pd.to_numeric(sumstats["POS"], errors="coerce")
    is_cis = (
        (joined["CHR"] == chrom_as_number(sumstats["CHR"]))
        & (joined["START"] - window <= pos)
        & (joined["END"] + window >= pos)
    ).fillna(False).to_numpy(dtype=bool)
    label = np.where(~has_ref, "NoReference", np.where(is_cis, "Cis", "Trans"))
    out = sumstats.assign(**{"CIS/TRANS": label, "REF_CHR": joined["CHR"], "REF_START": joined["START"],
                             "REF_END": joined["END"]})
    for name in ("Cis", "Trans", "NoReference"):
        log.write(f" -Number of {name} variants: {int((label == name).sum())}")
    return out


def check_novel_set(
    sumstats: pd.DataFrame,
    *,
    known: Path | pd.DataFrame,
    group_key: str,
    set_key: str = "SNPSET",
    log: Log,
) -> pd.DataFrame:
    """Compare variant sets (loci, credible sets) of each group with known variant sets.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Variants with SNPID (or rsID), ``group_key`` and ``set_key``.
    known : Path or pd.DataFrame
        Table with SNPID (or rsID), ``group_key`` and ``set_key``.
    group_key : str
        Column present in both tables that groups sets (e.g. a trait or gene). Variant ids
        and group keys are compared as text, so integer keys in one table match the same
        keys read as text in the other.
    set_key : str
        Column naming the variant set within a group.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The input with KNOWN_SET, OVERLAP_VARIANT, KNOWN_SET_VARIANT, KNOWN_SET_SIZE,
        SUMSTATS_SET_VARIANT and SUMSTATS_SET_SIZE (one row per overlapping known set).
    """
    id_col = "SNPID" if "SNPID" in sumstats.columns else "rsID"
    if id_col not in sumstats.columns:
        raise InputError("check_novel_set needs SNPID or rsID", hint_op="qc.fix_id")
    reference = _read_known(known)
    if len(reference) < 1:
        raise InputError("known must list variant ids, group_key and set_key")
    for col in (id_col, group_key, set_key):
        if col not in reference.columns or col not in sumstats.columns:
            raise InputError(f"{col!r} must be a column of both the sumstats and the known table")
    reference = reference.astype({id_col: "string", set_key: "string", group_key: "string"})
    log.write(f" -Number of groups in sumstats: {sumstats[group_key].nunique()}")
    log.write(f" -Number of groups in reference: {reference[group_key].nunique()}")
    known_sets: dict[Any, dict[Any, set]] = {}
    for g, s, v in reference[[group_key, set_key, id_col]].itertuples(index=False):
        known_sets.setdefault(g, {}).setdefault(s, set()).add(v)
    keys = sumstats[[id_col, group_key]].astype("string")
    missing = sumstats.loc[~keys[group_key].isin(list(known_sets)).to_numpy(dtype=bool), group_key].unique()
    if len(missing) > 0:
        log.write(f" -Groups not in reference: {','.join(map(str, missing))}")
    log.write(" -Checking if variants are in reference variant sets...")
    rows = []
    rows_in = zip(sumstats[id_col], sumstats[group_key], sumstats[set_key], keys[id_col], keys[group_key])
    for v, g, s, v_key, g_key in rows_in:
        matched = [(v, g, s, key, v_key, members) for key, members in known_sets.get(g_key, {}).items()
                   if v_key in members]
        rows.extend(matched or [(v, g, s, pd.NA, pd.NA, pd.NA)])
    overlap = pd.DataFrame(rows, columns=[id_col, group_key, set_key, "KNOWN_SET", "OVERLAP_VARIANT",
                                          "KNOWN_SET_VARIANT"])
    out = sumstats.merge(overlap, on=[id_col, group_key, set_key], how="left")
    is_overlapped = out["KNOWN_SET"].notna()
    size = pd.Series(0, index=out.index)
    size[is_overlapped] = out.loc[is_overlapped, "KNOWN_SET_VARIANT"].map(len)
    members = out.groupby([group_key, set_key], sort=False)[id_col].agg(lambda x: set(map(str, x)))
    set_variant = pd.Series(list(zip(out[group_key], out[set_key])), index=out.index).map(members)
    return out.assign(KNOWN_SET_SIZE=size, SUMSTATS_SET_VARIANT=set_variant,
                      SUMSTATS_SET_SIZE=set_variant.map(len))
