"""L1 io: chromosome notation detection for ``ChromosomeMapper`` (sumstats values and VCF/BCF, GTF, FASTA, chain, PLINK, BED reference files)."""

import pandas as pd
import numpy as np
from typing import Union, Any, Tuple
import re
import os

# What reading a sample of a reference file can raise: a missing optional reader (pysam,
# zstandard), I/O and decompression errors, undecodable or unparsable content.
_READ_ERRORS: tuple = (ImportError, OSError, ValueError, EOFError)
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
        """Detect chromosome format from reference file.
"""
        if not os.path.exists(reference_file):
            if self.verbose:
                self.log.warning(f"Reference file not found: {reference_file}. Using default format.")
            return "string", ""
        
        # Lazy imports to avoid circular dependency
        from gwaslab.io.formats.vcf import VCF_BCF_SUFFIXES
        from gwaslab.io.formats.gtf import GTF_GFF_SUFFIXES
        from gwaslab.io.formats.fasta import FASTA_SUFFIXES
        from gwaslab.io.formats.chain import CHAIN_SUFFIXES
        from gwaslab.io.formats.plink import PLINK_SUFFIXES
        from gwaslab.io.formats.bed import BED_SUFFIXES
        
        # Sample chromosomes from file based on file type
        # Handle double extensions like .vcf.gz, .gtf.gz, etc.
        file_ext_lower = reference_file.lower()
        
        # Optimized file type detection using tuple checks
        if file_ext_lower.endswith(VCF_BCF_SUFFIXES):
            return self._detect_vcf_format(reference_file)
        elif file_ext_lower.endswith(GTF_GFF_SUFFIXES):
            return self._detect_gtf_format(reference_file)
        elif file_ext_lower.endswith(FASTA_SUFFIXES):
            return self._detect_fasta_format(reference_file)
        elif file_ext_lower.endswith(CHAIN_SUFFIXES):
            return self._detect_chain_format(reference_file)
        elif file_ext_lower.endswith(PLINK_SUFFIXES):
            return self._detect_plink_format(reference_file)
        elif file_ext_lower.endswith(BED_SUFFIXES):
            return self._detect_bed_format(reference_file)
        else:
            # Default: try to detect from first few lines
            return self._detect_generic_format(reference_file)

    
    def _extract_contigs_from_file(self, reference_file: str) -> list:
        """Extract contig/chromosome names from reference file.
"""
        # Lazy imports to avoid circular dependency
        from gwaslab.io.formats.vcf import VCF_BCF_SUFFIXES
        from gwaslab.io.formats.gtf import GTF_GFF_SUFFIXES
        from gwaslab.io.formats.fasta import FASTA_SUFFIXES
        from gwaslab.io.formats.plink import PLINK_SUFFIXES
        from gwaslab.io.formats.bed import BED_SUFFIXES
        
        contigs = []
        file_ext_lower = reference_file.lower()
        
        if file_ext_lower.endswith(VCF_BCF_SUFFIXES):
            try:
                import pysam
                with pysam.VariantFile(reference_file) as vcf:
                    contigs = list(vcf.header.contigs)
            except _READ_ERRORS as e:
                if self.verbose:
                    self.log.warning(f"Could not extract contigs from VCF: {e}")
                pass
        elif file_ext_lower.endswith(GTF_GFF_SUFFIXES):
            try:
                import gzip
                open_func = gzip.open if file_ext_lower.endswith('.gz') else open
                with open_func(reference_file, 'rt') as f:
                    for i, line in enumerate(f):
                        if i >= 1000:
                            break
                        if line.startswith('#'):
                            continue
                        chrom = line.split('\t', 1)[0].strip()
                        if chrom and chrom not in contigs:
                            contigs.append(chrom)
            except _READ_ERRORS:
                pass
        elif file_ext_lower.endswith(FASTA_SUFFIXES):
            try:
                import pysam
                with pysam.FastaFile(reference_file) as fasta:
                    contigs = list(fasta.references)
            except _READ_ERRORS:
                pass
        elif file_ext_lower.endswith(BED_SUFFIXES):
            # Extract chromosomes from BED files
            try:
                from gwaslab.io.formats.bed import read_bed
                bed_df = read_bed(reference_file)
                if len(bed_df) > 0 and 'chrom' in bed_df.columns:
                    contigs = bed_df['chrom'].unique().tolist()
            except _READ_ERRORS:
                pass
        elif file_ext_lower.endswith(PLINK_SUFFIXES):
            # Extract chromosomes from PLINK files
            try:
                import gzip
                import zstandard as zstd
                
                if file_ext_lower.endswith('.zst'):
                    try:
                        with zstd.open(reference_file, 'rt') as f:
                            for line in f:
                                if line.startswith('#'):
                                    continue
                                parts = line.strip().split()
                                if parts:
                                    chrom = parts[0]
                                    if chrom not in contigs:
                                        contigs.append(chrom)
                    except ImportError:
                        pass
                elif file_ext_lower.endswith('.gz'):
                    open_func = gzip.open
                    mode = 'rt'
                else:
                    open_func = open
                    mode = 'r'
                
                if not file_ext_lower.endswith('.zst'):
                    with open_func(reference_file, mode) as f:
                        for line in f:
                            if line.startswith('#'):
                                continue
                            parts = line.strip().split()
                            if parts:
                                chrom = parts[0]
                                if chrom not in contigs:
                                    contigs.append(chrom)
            except _READ_ERRORS:
                pass
        
        return contigs

    
    def _detect_vcf_format(self, vcf_path: str) -> Tuple[str, str]:
        """Detect chromosome format from VCF file.
"""
        try:
            import pysam
            with pysam.VariantFile(vcf_path) as vcf:
                # First try to detect from header contigs (more reliable)
                contigs = list(vcf.header.contigs)
                if contigs:
                    # Sample up to 100 contigs
                    sample_contigs = contigs[:min(100, len(contigs))]
                    format_type = self.detect_format(sample_contigs)
                    prefix = self._extract_prefix(sample_contigs[0]) if format_type == "chr" else ""
                    if format_type in ["nc", "chr", "string"]:
                        return format_type, prefix
                
                # Fallback: read from records
                chromosomes = []
                count = 0
                for record in vcf:
                    chrom = record.chrom
                    chromosomes.append(str(chrom))
                    count += 1
                    if count >= 100:
                        break
                
                if chromosomes:
                    format_type = self.detect_format(chromosomes)
                    prefix = self._extract_prefix(chromosomes[0]) if format_type == "chr" else ""
                    return format_type, prefix
                if contigs:  # no records: the header contigs decide (here numeric)
                    return format_type, prefix
        except _READ_ERRORS as e:
            if self.verbose:
                self.log.warning(f"Could not read VCF file with pysam: {e}. Trying alternative method.")
        
        # Fallback: read as text
        try:
            import gzip
            open_func = gzip.open if vcf_path.endswith('.gz') else open
            mode = 'rt' if vcf_path.endswith('.gz') else 'r'
            with open_func(vcf_path, mode) as f:
                chromosomes = []
                contigs = []
                for line in f:
                    if line.startswith('##contig=<'):
                        m = re.search(r'[<,]ID=([^,>]+)', line)
                        if m:
                            contigs.append(m.group(1))
                        continue
                    if line.startswith('#'):
                        continue
                    parts = line.split('\t')
                    if len(parts) > 0:
                        chromosomes.append(parts[0])
                        if len(chromosomes) >= 100:
                            break
                
                chromosomes = chromosomes or contigs[:100]  # no records: the header contigs decide
                if chromosomes:
                    format_type = self.detect_format(chromosomes)
                    prefix = self._extract_prefix(chromosomes[0]) if format_type == "chr" else ""
                    return format_type, prefix
        except _READ_ERRORS as e:
            if self.verbose:
                self.log.warning(f"Could not read VCF file: {e}.")
        
        return "string", ""

    
    def _detect_gtf_format(self, gtf_path: str) -> Tuple[str, str]:
        """Detect chromosome format from GTF file.
"""
        try:
            import gzip
            open_func = gzip.open if gtf_path.endswith('.gz') else open
            mode = 'rt' if gtf_path.endswith('.gz') else 'r'
            with open_func(gtf_path, mode) as f:
                chromosomes = []
                for line in f:
                    if line.startswith('#'):
                        continue
                    parts = line.split('\t')
                    if len(parts) > 0:
                        chromosomes.append(parts[0])
                        if len(chromosomes) >= 100:
                            break
                
                if chromosomes:
                    format_type = self.detect_format(chromosomes)
                    prefix = self._extract_prefix(chromosomes[0]) if format_type == "chr" else ""
                    return format_type, prefix
        except _READ_ERRORS as e:
            if self.verbose:
                self.log.warning(f"Could not read GTF file: {e}.")
        
        return "string", ""

    
    def _detect_fasta_format(self, fasta_path: str) -> Tuple[str, str]:
        """Detect chromosome format from FASTA file.
"""
        try:
            import gzip
            open_func = gzip.open if fasta_path.endswith('.gz') or fasta_path.endswith('.bgz') else open
            mode = 'rt' if (fasta_path.endswith('.gz') or fasta_path.endswith('.bgz')) else 'r'
            with open_func(fasta_path, mode) as f:
                chromosomes = []
                for line in f:
                    if line.startswith('>'):
                        chrom = line[1:].strip().split()[0]  # Get first word after >
                        chromosomes.append(chrom)
                        if len(chromosomes) >= 100:
                            break
                
                if chromosomes:
                    format_type = self.detect_format(chromosomes)
                    prefix = self._extract_prefix(chromosomes[0]) if format_type == "chr" else ""
                    return format_type, prefix
        except _READ_ERRORS as e:
            if self.verbose:
                self.log.warning(f"Could not read FASTA file: {e}.")
        
        return "string", ""

    
    def _detect_chain_format(self, chain_path: str) -> Tuple[str, str]:
        """Detect chromosome format from chain file.
"""
        try:
            import gzip
            open_func = gzip.open if chain_path.endswith('.gz') else open
            mode = 'rt' if chain_path.endswith('.gz') else 'r'
            with open_func(chain_path, mode) as f:
                chromosomes = []
                for line in f:
                    if line.startswith('chain'):
                        parts = line.split()
                        if len(parts) >= 3:
                            chromosomes.append(parts[2])  # Target chromosome
                            if len(chromosomes) >= 100:
                                break
                
                if chromosomes:
                    format_type = self.detect_format(chromosomes)
                    prefix = self._extract_prefix(chromosomes[0]) if format_type == "chr" else ""
                    return format_type, prefix
        except _READ_ERRORS as e:
            if self.verbose:
                self.log.warning(f"Could not read chain file: {e}.")
        
        return "string", ""

    
    def _detect_plink_format(self, plink_path: str) -> Tuple[str, str]:
        """Detect chromosome format from PLINK files (BIM, MAP, PVAR, PVAR.ZST).
        
        PLINK files use numeric chromosome codes stored as strings:
        - 1-22: Autosomes
        - 23: X chromosome
        - 24: Y chromosome
        - 25: XY (pseudo-autosomal region)
        - 26: MT (mitochondrial)
        
        Format:
        - BIM files: space/tab-delimited, column 0 is chromosome
        - MAP files: space/tab-delimited, column 0 is chromosome
        - PVAR files: space/tab-delimited, column 0 is chromosome, may have comment lines starting with #
        - PVAR.ZST files: compressed with zstd
        
Parameters
----------
plink_path : str
    Path to PLINK file (.bim, .map, .pvar, or .pvar.zst)
Returns
-------
        tuple[str, str]
            Tuple of (format_type, prefix) where format_type is "numeric" for PLINK files
            and prefix is empty string.
        
References
----------
        PLINK 2.0 file formats: https://www.cog-genomics.org/plink/2.0/formats
"""
        try:
            import gzip
            import zstandard as zstd
            
            # Determine file type and open function
            file_ext_lower = plink_path.lower()
            
            # Handle compressed files
            if file_ext_lower.endswith('.zst'):
                # PVAR.ZST file - use zstandard
                try:
                    with zstd.open(plink_path, 'rt') as f:
                        chromosomes = []
                        for i, line in enumerate(f):
                            if i >= 100:
                                break
                            # Skip comment lines in PVAR files
                            if line.startswith('#'):
                                continue
                            parts = line.strip().split()
                            if parts:
                                chromosomes.append(parts[0])
                except ImportError:
                    if self.verbose:
                        self.log.warning("zstandard library not available. Cannot read .pvar.zst files.")
                    return "numeric", ""
            elif file_ext_lower.endswith('.gz'):
                # Gzipped file
                open_func = gzip.open
                mode = 'rt'
            else:
                # Uncompressed file
                open_func = open
                mode = 'r'
            
            # Read chromosomes from file
            if not file_ext_lower.endswith('.zst'):
                chromosomes = []
                with open_func(plink_path, mode) as f:
                    for i, line in enumerate(f):
                        if i >= 100:
                            break
                        # Skip comment lines in PVAR files
                        if line.startswith('#'):
                            continue
                        # Split by whitespace (handles both space and tab)
                        parts = line.strip().split()
                        if parts:
                            # Column 0 is chromosome in all PLINK formats
                            chromosomes.append(parts[0])
            
            if chromosomes:
                # PLINK uses numeric codes as strings (e.g., "1", "23", "24", "25", "26")
                # Check if they're all numeric strings
                format_type = self.detect_format(chromosomes)
                # PLINK always uses numeric format, so return "numeric"
                return "numeric", ""
            else:
                if self.verbose:
                    self.log.warning(f"No chromosomes found in PLINK file: {plink_path}")
                return "numeric", ""
                
        except _READ_ERRORS as e:
            if self.verbose:
                self.log.warning(f"Could not read PLINK file: {e}. Defaulting to numeric format.")
            # PLINK files always use numeric format, so default to numeric
            return "numeric", ""

    
    def _detect_bed_format(self, bed_path: str) -> Tuple[str, str]:
        """Detect chromosome format from UCSC BED files.
        
        BED files use 0-based, half-open intervals [chromStart, chromEnd).
        The chrom field (column 0) can use various chromosome notations:
        - Numeric: "1", "2", "23", "24", "25"
        - String: "1", "2", "X", "Y", "MT"
        - Chr-prefixed: "chr1", "chr2", "chrX", "chrY", "chrMT"
        - NCBI RefSeq: "NC_000001.11", "NC_000023.11"
        
        Format:
        - BED files: tab/space-delimited, column 0 is chromosome
        - Required fields: chrom, chromStart, chromEnd
        - May have header lines starting with "browser" or "track"
        - Supports uncompressed (.bed) and gzipped (.bed.gz) files
        
Parameters
----------
bed_path : str
    Path to BED file (.bed or .bed.gz)
Returns
-------
        tuple[str, str]
            Tuple of (format_type, prefix) where format_type is detected format
            ("numeric", "string", "chr", or "nc") and prefix is "chr" if chr-prefixed.
        
References
----------
        UCSC BED format: https://genome.ucsc.edu/FAQ/FAQformat.html#format1
"""
        try:
            from gwaslab.io.formats.bed import read_bed
            
            # Read BED file (sample first 100 lines for format detection)
            bed_df = read_bed(bed_path)
            
            if len(bed_df) == 0:
                if self.verbose:
                    self.log.warning(f"BED file is empty: {bed_path}")
                return "string", ""
            
            # Extract chromosomes from chrom column
            chromosomes = bed_df['chrom'].dropna().head(100).tolist()
            
            if chromosomes:
                # Detect format from chromosome names
                format_type = self.detect_format(pd.Series(chromosomes))
                prefix = self._extract_prefix(chromosomes[0]) if format_type == "chr" else ""
                return format_type, prefix
            else:
                if self.verbose:
                    self.log.warning(f"No valid chromosomes found in BED file: {bed_path}")
                return "string", ""
                
        except _READ_ERRORS as e:
            if self.verbose:
                self.log.warning(f"Could not read BED file: {e}. Defaulting to string format.")
            return "string", ""

    
    def _detect_generic_format(self, file_path: str) -> Tuple[str, str]:
        """Generic format detection from file.
"""
        try:
            import gzip
            open_func = gzip.open if file_path.endswith('.gz') else open
            mode = 'rt' if file_path.endswith('.gz') else 'r'
            with open_func(file_path, mode) as f:
                chromosomes = []
                for i, line in enumerate(f):
                    if i >= 100:
                        break
                    # Try to extract chromosome from first column
                    parts = line.strip().split()
                    if parts:
                        chromosomes.append(parts[0])
                
                if chromosomes:
                    format_type = self.detect_format(chromosomes)
                    prefix = self._extract_prefix(chromosomes[0]) if format_type == "chr" else ""
                    return format_type, prefix
        except _READ_ERRORS as e:
            if self.verbose:
                self.log.warning(f"Could not read file: {e}.")
        
        return "string", ""

    
    def _extract_prefix(self, chrom: str) -> str:
        """Extract chr prefix from chromosome string.
"""
        match = self._CHR_PREFIX_PATTERN.match(chrom)
        if match:
            return match.group(1)
        return ""
