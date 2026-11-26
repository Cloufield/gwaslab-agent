"""L1 io: sumstats/reference mapping layers of ``ChromosomeMapper`` and conversions to and from the numeric middle layer."""

import pandas as pd
import numpy as np
from typing import Union, Optional
import os

from gwaslab_agent.io.formats.contigs import contig_format, read_contigs
from gwaslab_agent.schema.chromosomes import refseq_build_codes


class ChromosomeLayerMixin:
    """Layer-building and numeric conversion methods of ``ChromosomeMapper``."""

    # ============================================================================
    # Layer Building
    # ============================================================================
    
    def _build_sumstats_layer(self, format_type: str):
        """Build sumstats layer mappings based on format type using species-specific chromosomes.
"""
        self._sumstats_format = format_type
        self._sumstats_to_num = {}
        self._num_to_sumstats = {}
        self._sumstats_to_num_lower = {}  # Clear case-insensitive cache
        
        if format_type == "numeric":
            # Direct numeric mapping - use species-specific max_chr
            # Use dict comprehension for better performance
            self._sumstats_to_num = {num: num for num in range(1, self._max_chr + 1)}
            self._num_to_sumstats = {num: num for num in range(1, self._max_chr + 1)}
        elif format_type == "string":
            # String to number mapping - use dict comprehension
            self._sumstats_to_num = dict(self._str_to_num)
            self._num_to_sumstats = self._canonical_labels("")
        elif format_type == "chr":
            # Chr-prefixed to number mapping
            # Pre-compute prefixes once
            prefixes = ["chr", "Chr", "CHR"]
            for chrom_str, num in self._str_to_num.items():
                # Build chr-prefixed versions
                for prefix in prefixes:
                    chr_key = prefix + chrom_str
                    self._sumstats_to_num[chr_key] = num
                    self._sumstats_to_num[chr_key.lower()] = num
            self._num_to_sumstats = self._canonical_labels("chr")
        elif format_type == "nc":
            # NCBI RefSeq ID to number mapping
            if self._nc_to_num:
                self._sumstats_to_num = dict(self._nc_to_num)
                self._num_to_sumstats = {num: nc_id for nc_id, num in self._nc_to_num.items()}

    
    def _build_reference_layer(self, format_type: str, prefix: str = "", reference_file: Optional[str] = None):
        """Build reference layer mappings based on format type and prefix using species-specific chromosomes.
"""
        self._reference_format = format_type
        self._reference_prefix = prefix
        self._reference_to_num = {}
        self._num_to_reference = {}
        self._reference_to_num_lower = {}  # Clear case-insensitive cache
        
        # Dispatch to format-specific builders
        builders = {
            "numeric": self._build_reference_numeric,
            "string": self._build_reference_string,
            "chr": self._build_reference_chr,
            "nc": self._build_reference_nc,
        }
        
        builder = builders.get(format_type)
        if builder:
            builder(prefix, reference_file)
        else:
            if self.verbose:
                self.log.warning(f"Unknown format type: {format_type}. Using default string format.")
            self._build_reference_string(prefix, reference_file)

    
    def _build_reference_numeric(self, prefix: str, reference_file: Optional[str]):
        """Build numeric format reference layer.
"""
        # Direct numeric mapping - use species-specific max_chr
        # Use dict comprehension for better performance
        self._reference_to_num = {num: num for num in range(1, self._max_chr + 1)}
        self._num_to_reference = {num: num for num in range(1, self._max_chr + 1)}

    
    def _build_reference_string(self, prefix: str, reference_file: Optional[str]):
        """Build string format reference layer.
"""
        # String to number mapping - use dict comprehension
        self._reference_to_num = dict(self._str_to_num)
        self._num_to_reference = self._canonical_labels("")
        self._use_reference_labels(reference_file)

    
    def _build_reference_chr(self, prefix: str, reference_file: Optional[str]):
        """Build chr-prefixed format reference layer.
"""
        # Use provided prefix or default to "chr"
        actual_prefix = prefix if prefix else "chr"
        for chrom_str, num in self._str_to_num.items():
            chr_key = actual_prefix + chrom_str
            self._reference_to_num[chr_key] = num
            self._reference_to_num[chr_key.lower()] = num
        self._num_to_reference = self._canonical_labels(actual_prefix)
        self._use_reference_labels(reference_file)

    def _canonical_labels(self, prefix: str) -> dict:
        """Map each chromosome number to its canonical label (e.g. 25 -> MT), not the last alias."""
        numbers = set(self._str_to_num.values())
        return {num: prefix + str(self._num_to_str.get(num, num)) for num in numbers}

    def _use_reference_labels(self, reference_file: str | None):
        """Write numbers back with the labels the reference file actually uses (chrM vs chrMT)."""
        for label in self._reference_labels(reference_file):
            num = self._reference_to_num.get(label, self._reference_to_num.get(label.lower()))
            if num is not None and not pd.isna(num):
                self._num_to_reference[num] = label

    def _reference_labels(self, reference_file: str | None) -> list:
        """Contig labels of a reference: all from a VCF header or FASTA index, else a bounded sample."""
        if not reference_file or not os.path.exists(reference_file):
            return []
        cache = self._reference_label_cache
        if reference_file not in cache:
            kind = contig_format(reference_file)
            indexed = kind == "vcf" or (kind == "fasta" and os.path.isfile(f"{reference_file}.fai"))
            cache[reference_file] = self._sample_reference_labels(reference_file, kind, None if indexed else 100_000)
        return cache[reference_file]

    def _sample_reference_labels(self, reference_file: str, kind: str, limit: int | None) -> list:
        if kind in ("generic", "plink"):
            return []
        try:
            return list(dict.fromkeys(read_contigs(reference_file, kind, limit=limit)))
        except self._READ_ERRORS:  # set by ChromosomeMapper from the detection mixin
            return []

    
    def _build_reference_nc(self, prefix: str, reference_file: Optional[str]):
        """Build NCBI RefSeq ID format reference layer.
"""
        if self._nc_to_num:
            # Use pre-built mappings if available (requires build)
            self._reference_to_num = dict(self._nc_to_num)
            self._num_to_reference = {num: nc_id for nc_id, num in self._nc_to_num.items()}
        else:
            # Build mappings from actual contigs if build not provided
            self._build_reference_nc_from_file(reference_file)

    
    def _build_reference_nc_from_file(self, reference_file: Optional[str]):
        """Build NCBI mappings from reference file contigs.
        
        If build is not set, this method will attempt to auto-detect the build
        by matching contigs against known NCBI RefSeq IDs for different builds.
"""
        if not reference_file or not os.path.exists(reference_file):
            if self.verbose:
                self.log.warning(
                    "NCBI format detected but could not build mappings. "
                    "Specify build parameter or ensure reference file is accessible."
                )
            return
        
        try:
            contigs = self._extract_contigs_from_file(reference_file)
            if not contigs:
                if self.verbose:
                    self.log.warning(
                        "NCBI format detected but no contigs found in reference file. "
                        "Specify build parameter or ensure reference file is accessible."
                    )
                return
            
            # If build is not set, or is "99" (unknown), or NC mappings are not available,
            # try to auto-detect it from the contigs
            build_is_invalid = (self.build is None or 
                               self.build == "99" or 
                               self.build == "Unknown" or
                               not self._nc_to_num)
            
            if build_is_invalid:
                detected_build = self._detect_build_from_nc_contigs(contigs)
                if detected_build:
                    if self.verbose:
                        self.log.write(f" -Auto-detected build {detected_build} from NC notation in reference file...")
                    self.build = detected_build
                    self._build_nc_mappings()
                    # Now use the pre-built mappings
                    self._reference_to_num = dict(self._nc_to_num)
                    self._num_to_reference = {num: nc_id for nc_id, num in self._nc_to_num.items()}
                    return
                else:
                    if self.verbose:
                        self.log.warning(
                            "NCBI format detected but could not auto-detect build. "
                            "Specify build parameter for proper NC mappings."
                        )
                    return
            
            # If build is set and valid, use the pre-built mappings
            if self._nc_to_num:
                self._reference_to_num = dict(self._nc_to_num)
                self._num_to_reference = {num: nc_id for nc_id, num in self._nc_to_num.items()}
            else:
                # Fallback: parse NCBI IDs directly (may not work for all species)
                for nc_id in contigs:
                    chrom_num = self._parse_ncbi_id_to_number(nc_id)
                    if chrom_num is not None:
                        self._reference_to_num[nc_id] = chrom_num
                        # Only set reverse mapping if not already set (prefer first seen)
                        if chrom_num not in self._num_to_reference:
                            self._num_to_reference[chrom_num] = nc_id
        except (OSError, ValueError, KeyError) as e:
            if self.verbose:
                self.log.warning(f"Could not extract contigs from {reference_file}: {e}")

    
    def _detect_build_from_nc_contigs(self, contigs: list) -> Optional[str]:
        """Auto-detect genome build from NCBI RefSeq contig IDs.
        
Parameters
----------
contigs : list
    List of contig/chromosome names from the reference file.
Returns
-------
        str or None
            Detected build (e.g., "19", "38") if found, None otherwise.
"""
        
        builds = refseq_build_codes(contigs, self.species)
        return next(iter(builds)) if builds and len(builds) == 1 else None

    def _parse_ncbi_id_to_number(self, nc_id: str) -> Optional[int]:
        """Parse NCBI RefSeq ID to chromosome number using species-specific mapping.
        
        This function uses the species-specific NCBI mapping (from _nc_to_num)
        to correctly convert NCBI RefSeq IDs to chromosome numbers for all species.
        Direct parsing is not used because the numeric part of NCBI IDs does not
        correspond to chromosome numbers for non-human species. For example:
        - Human: NC_000001.10 -> 1 (numeric part happens to match)
        - Mouse: NC_000067.7 -> 1 (numeric part is 67, but chromosome is 1)
        
Parameters
----------
nc_id : str
    NCBI RefSeq ID (e.g., "NC_000001.10", "NC_000067.7")
Returns
-------
        int or None
            Chromosome number if valid mapping exists, None otherwise
"""
        # Validate format with regex
        if not self._NCBI_PATTERN.match(nc_id):
            return None
        
        # Use species-specific mapping (required for correct conversion across all species)
        if self._nc_to_num and nc_id in self._nc_to_num:
            chrom_num = self._nc_to_num[nc_id]
            if 1 <= chrom_num <= self._max_chr:
                return chrom_num
        
        # No mapping available - return None
        # This ensures we don't incorrectly parse IDs for non-human species
        return None

    
    # ============================================================================
    # Core Mapping Methods: Middle Layer
    # ============================================================================
    
    def _to_number(self, chromosome: Union[str, int], layer: str = "sumstats") -> Union[int, float]:
        """Convert chromosome to number (middle layer).
        
Parameters
----------
chromosome : str or int
    Chromosome identifier.
layer : str, default "sumstats"
    Which layer to use: "sumstats" or "reference".
Returns
-------
        int or float
            Chromosome number, or pd.NA if conversion fails.
"""
        if isinstance(chromosome, (int, np.integer)):
            return int(chromosome)
        
        chrom_str = str(chromosome).strip()
        
        # Use appropriate layer mapping
        if layer == "sumstats":
            mapping = self._sumstats_to_num
        else:
            mapping = self._reference_to_num
        
        # Try direct lookup
        if chrom_str in mapping:
            return mapping[chrom_str]
        
        # Try case-insensitive lookup using cache
        chrom_lower = chrom_str.lower()
        if layer == "sumstats":
            lower_cache = self._sumstats_to_num_lower
        else:
            lower_cache = self._reference_to_num_lower
        
        # Build cache if needed (lazy initialization)
        # Only build if cache is empty but mapping has items
        if len(lower_cache) == 0 and len(mapping) > 0:
            for key, value in mapping.items():
                if isinstance(key, str):
                    lower_cache[key.lower()] = value
        
        # Use cache for fast lookup
        if chrom_lower in lower_cache:
            return lower_cache[chrom_lower]
        
        # Try to parse as number
        try:
            num = int(chrom_str)
            if 1 <= num <= self._max_chr:
                return num
        except (ValueError, TypeError):
            pass
        
        # Try NCBI RefSeq ID
        if self._nc_to_num and self._NCBI_PATTERN.match(chrom_str):
            if chrom_str in self._nc_to_num:
                return self._nc_to_num[chrom_str]
        
        # Default: try string to number mapping
        if chrom_str in self._str_to_num:
            return self._str_to_num[chrom_str]
        
        # If all else fails, return pd.NA instead of raising error
        return pd.NA

    
    def _from_number(self, number: int, layer: str = "sumstats") -> Union[str, int]:
        """Convert number (middle layer) to chromosome format.
        
Parameters
----------
number : int
    Chromosome number.
layer : str, default "sumstats"
    Which layer to use: "sumstats" or "reference".
Returns
-------
        str or int
            Chromosome identifier in the specified layer format.
"""
        if number is None or pd.isna(number):
            return pd.NA
        if not (1 <= number <= self._max_chr):
            raise ValueError(
                f"Invalid chromosome number for {self.species}: {number}. "
                f"Valid range: 1-{self._max_chr}"
            )
        
        # Use appropriate layer mapping
        if layer == "sumstats":
            mapping = self._num_to_sumstats
        else:
            mapping = self._num_to_reference
        
        if number in mapping:
            return mapping[number]
        
        # Fallback to middle layer
        if number in self._num_to_str:
            return self._num_to_str[number]
        
        # Ultimate fallback
        return number
