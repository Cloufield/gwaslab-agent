"""L1 io: chromosome notation detection for ``ChromosomeMapper`` (sumstats values and VCF/BCF, GTF, FASTA, chain, PLINK, BED reference files)."""

import pandas as pd
import numpy as np
from typing import Union, Any, Tuple
import re
import os
from itertools import islice

from gwaslab.common.errors import DependencyError
from gwaslab.io.formats.contigs import contig_format, open_variant_file, read_contigs

# What reading a sample of a reference file can raise: a missing optional reader (pysam,
# zstandard), I/O and decompression errors, undecodable or unparsable content.
_READ_ERRORS: tuple = (DependencyError, ImportError, OSError, ValueError, EOFError)
try:  # a corrupt .zst stream raises zstandard's own error class
    from zstandard import ZstdError as _ZstdError
    _READ_ERRORS += (_ZstdError,)
except ImportError:
    pass


class ChromosomeFormatDetectionMixin:
    """Format detection methods of ``ChromosomeMapper``."""

    # ============================================================================
    # Format Detection
    # ============================================================================
    
    def detect_format(self, data: Union[pd.Series, list, Any], sample_size: int = 100) -> str:
        """Detect chromosome format from data (species-aware).
        
Parameters
----------
data : pd.Series, list, or single value
    Chromosome data to analyze.
sample_size : int, default 100
    Number of samples to check for format detection.
Returns
-------
        str
            Detected format: "nc", "chr", "numeric", or "string".
"""
        # Handle single value
        if not isinstance(data, (pd.Series, list)):
            if isinstance(data, (int, np.integer)):
                return "numeric"
            data_str = str(data).strip()
            if self._NCBI_PATTERN.match(data_str):
                return "nc"
            if self._CHR_PREFIX_PATTERN.match(data_str):
                return "chr"
            # Check if it matches species-specific sex chromosomes
            data_upper = data_str.upper()
            if data_upper in [c.upper() for c in self.sex_chromosomes]:
                return "string"
            if self.mitochondrial and data_upper == self.mitochondrial.upper():
                return "string"
            return "string"
        
        # Handle Series or list
        if isinstance(data, pd.Series):
            series = data.dropna()
        else:
            series = pd.Series(data).dropna()
        
        if len(series) == 0:
            return "string"  # Default
        
        # Sample for efficiency
        sample = series.head(min(sample_size, len(series)))
        
        # Check for NCBI RefSeq IDs
        sample_str = sample.astype("string").str.strip()
        # Convert compiled pattern to string for pandas str.match
        nc_pattern_str = self._NCBI_PATTERN.pattern
        if sample_str.str.match(nc_pattern_str, case=False, na=False).any():
            return "nc"
        
        # Check for chr prefix
        chr_pattern_str = self._CHR_PREFIX_PATTERN.pattern
        if sample_str.str.match(chr_pattern_str, case=False, na=False).any():
            return "chr"
        
        # Check if values match species-specific chromosomes (case-insensitive)
        # This helps identify string format, but we continue to numeric check
        series_upper = sample_str.str.upper()
        for chrom in self.all_chromosomes:
            if series_upper.str.contains(f"^{re.escape(chrom.upper())}$", case=False, na=False).any():
                # Found species-specific chromosome, likely string format
                break
        
        # Check if numeric
        if pd.api.types.is_integer_dtype(sample):
            return "numeric"
        
        # Try to convert to numeric
        try:
            numeric_sample = pd.to_numeric(sample_str, errors='coerce')
            if numeric_sample.notna().all():
                return "numeric"
        except (ValueError, TypeError):
            pass
        
        # Default to string
        return "string"

    
    def detect_sumstats_format(self, data: Union[pd.Series, list, Any], sample_size: int = 100) -> str:
        """Detect sumstats chromosome format and build sumstats layer mappings.
        
Parameters
----------
data : pd.Series, list, or single value
    Sumstats chromosome data to analyze.
sample_size : int, default 100
    Number of samples to check for format detection.
Returns
-------
        str
            Detected format: "nc", "chr", "numeric", or "string".
"""
        format_type = self.detect_format(data, sample_size)
        self._build_sumstats_layer(format_type)
        return format_type

    
    def detect_reference_format(self, reference_file: str) -> Tuple[str, str]:
        """Detect reference file chromosome format and build reference layer mappings.
        
Parameters
----------
reference_file : str
    Path to reference file (VCF, GTF, FASTA, chain file).
Returns
-------
        tuple[str, str]
            Tuple of (format_type, prefix) where format_type is "nc", "chr", "numeric", or "string",
            and prefix is the chr prefix (e.g., "chr", "Chr", "") if format is "chr".
"""
        # Check cache
        if reference_file in self._reference_cache:
            format_type, prefix = self._reference_cache[reference_file]
            self._build_reference_layer(format_type, prefix, reference_file=reference_file)
            return format_type, prefix
        
        # Detect file type and sample chromosomes
        format_type, prefix = self._detect_reference_format_from_file(reference_file)
        
        # Cache result
        self._reference_cache[reference_file] = (format_type, prefix)
        
        # Build reference layer (pass reference_file for NCBI format to extract contigs)
        self._build_reference_layer(format_type, prefix, reference_file=reference_file)
        
        return format_type, prefix

    
    def _detect_reference_format_from_file(self, reference_file: str) -> Tuple[str, str]:
        if not os.path.exists(reference_file):
            if self.verbose:
                self.log.warning(f"Reference file not found: {reference_file}. Using default format.")
            return "string", ""
        kind = contig_format(reference_file)
        if kind == "vcf":
            return self._detect_vcf_format(reference_file)
        if kind == "plink":
            return self._detect_plink_format(reference_file)
        return self._detect_contigs(reference_file, kind)

    def _extract_contigs_from_file(self, reference_file: str) -> list:
        kind = contig_format(reference_file)
        if kind == "generic":
            return []
        try:
            return read_contigs(reference_file, kind, unique=True)
        except _READ_ERRORS as error:
            if self.verbose:
                self.log.warning(f"Could not extract contigs from {reference_file}: {error}")
            return []

    def _detect_contigs(self, path: str, kind: str) -> Tuple[str, str]:
        try:
            return self._contig_notation(read_contigs(path, kind, limit=100))
        except _READ_ERRORS as error:
            if self.verbose:
                self.log.warning(f"Could not sample contigs from {path}: {error}")
            return "string", ""

    def _contig_notation(self, contigs: list[str]) -> Tuple[str, str]:
        notation = self.detect_format(contigs)
        prefix = next((p for name in contigs if (p := self._extract_prefix(name))), "") if notation == "chr" else ""
        return notation, prefix

    def _detect_vcf_format(self, vcf_path: str) -> Tuple[str, str]:
        try:
            with open_variant_file(vcf_path) as vcf:
                contigs = list(islice(vcf.header.contigs, 100))
                notation, prefix = self._contig_notation(contigs)
                if contigs and notation != "numeric":
                    return notation, prefix
                records = [record.contig for record in islice(vcf, 100)]
                return self._contig_notation(records or contigs)
        except _READ_ERRORS:
            return self._detect_contigs(vcf_path, "generic")

    def _detect_gtf_format(self, path: str) -> Tuple[str, str]:
        return self._detect_contigs(path, "gtf")

    def _detect_fasta_format(self, path: str) -> Tuple[str, str]:
        return self._detect_contigs(path, "fasta")

    def _detect_chain_format(self, path: str) -> Tuple[str, str]:
        return self._detect_contigs(path, "chain")

    def _detect_plink_format(self, path: str) -> Tuple[str, str]:
        return "numeric", ""

    def _detect_bed_format(self, path: str) -> Tuple[str, str]:
        return self._detect_contigs(path, "bed")

    def _detect_generic_format(self, path: str) -> Tuple[str, str]:
        return self._detect_contigs(path, "generic")

    def _extract_prefix(self, chrom: str) -> str:
        """Extract chr prefix from chromosome string.
"""
        match = self._CHR_PREFIX_PATTERN.match(chrom)
        if match:
            return match.group(1)
        return ""
