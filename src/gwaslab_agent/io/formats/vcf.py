from gwaslab_agent.schema.chromosomes import get_number_to_chr
from gwaslab_agent.schema.chromosomes import contig_number, get_number_to_NC, refseq_build_codes
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
import re
import pandas as pd
from gwaslab_agent.common.log import Log

# VCF/BCF file suffix definitions
from gwaslab_agent.io.formats.contigs import VCF_BCF_SUFFIXES as VCF_BCF_SUFFIXES
from gwaslab_agent.io.formats.contigs import open_variant_file, read_contigs

def auto_check_vcf_chr_dict(
    vcf_path: str | None, 
    vcf_chr_dict: dict | None,
    log: "Log",
    species: str | None = None,
) -> dict:
    """Automatically determine chromosome naming convention used in VCF/BCF files.

    This function checks the chromosome naming convention used in VCF/BCF files and
    returns an appropriate chromosome dictionary mapping. It first checks if the
    chromosome IDs match RefSeq IDs (for hg19 or hg38 builds), then checks for
    common prefixes like "chr", and finally defaults to standard numeric chromosomes.

Parameters
----------
vcf_path : str or None
    Path to the VCF/BCF file to check. If None, the function returns vcf_chr_dict.
vcf_chr_dict : dict or None
    Optional pre-defined chromosome dictionary. If None, the function will
    attempt to determine the appropriate dictionary.
log : gwaslab_agent.g_Log.Log
    Logging object for recording process information.
Returns
-------
dict
    A chromosome dictionary mapping that matches the chromosome naming
    convention used in the VCF/BCF file. This dictionary maps standard
    chromosome numbers to the format used in the VCF/BCF file.

Notes
-----
    The function checks for chromosome naming conventions in the following order:
    1. RefSeq IDs (for hg19 or hg38 builds)
    2. Chromosome prefixes (e.g., "chr1", "Chr1", "CHR1")
    3. Standard numeric chromosomes (e.g., 1, 2, 3, ...)

    If no specific convention is detected, it defaults to standard numeric
    chromosomes without any prefix.
"""
    species = species or "homo sapiens"
    if vcf_path is None:
        return vcf_chr_dict or get_number_to_chr(species=species)
    contigs = read_contigs(vcf_path, "vcf")
    if vcf_chr_dict is not None:
        present = set(contigs)
        return {k: v for k, v in vcf_chr_dict.items() if v in present} or vcf_chr_dict

    builds = refseq_build_codes(contigs, species)
    build = next(iter(builds)) if builds and len(builds) == 1 else None
    mapping = {}
    for contig in contigs:
        number = contig_number(contig, species, build)
        if number is not None:
            mapping.setdefault(number, contig)
    return mapping or get_number_to_chr(species=species)

def check_vcf_chr_prefix(
    vcf_bcf_path: str, 
    log: "Log"
) -> str | None:
    """Check for chromosome prefix in VCF/BCF file headers.

Parameters
----------
vcf_bcf_path : str
    Path to VCF/BCF file.
log : gwaslab_agent.g_Log.Log
    Logging object.
Returns
-------
str or None
    Detected chromosome prefix (e.g., "chr", "Chr", "CHR") if found, otherwise None.
"""
    contigs_list = read_contigs(vcf_bcf_path, "vcf")
    
    # Use ChromosomeMapper to detect format
    if len(contigs_list) > 0:
        contigs_series = pd.Series(contigs_list[:min(10, len(contigs_list))])
        mapper = ChromosomeMapper(log=Log(verbose=False))
        detected_format = mapper.detect_format(contigs_series)
        
        if detected_format == "chr":
            # Extract prefix from first matching contig
            for contig in contigs_list:
                match = re.search(r'(chr|Chr|CHR)([0-9xXyYmM]+)', contig, re.IGNORECASE)
                if match:
                    return match.group(1)
    return None

def is_vcf_file(path: str) -> bool:
    """Check if the given path is a VCF or BCF file by examining headers.
"""
    try:
        with open_variant_file(path):
            return True
    except (OSError, ValueError):
        return False

def check_vcf_chr_NC(
    vcf_bcf_path: str, 
    log: "Log"
) -> dict | None:
    """Check for RefSeq chromosome IDs in VCF/BCF file headers.

Parameters
----------
vcf_bcf_path : str
    Path to VCF/BCF file.
log : gwaslab_agent.g_Log.Log
    Logging object.
Returns
-------
dict or None
    Chromosome mapping dictionary for detected build (hg19/hg38) if found, otherwise None.
"""
    contigs = read_contigs(vcf_bcf_path, "vcf")
    builds = refseq_build_codes(contigs, "homo sapiens")
    if builds and len(builds) == 1:
        build = next(iter(builds))
        log.write(f"  -RefSeq ID detected (hg{build}) in VCF/BCF...")
        return get_number_to_NC(build=build)
    return None


def read_vcf_arrays(path, **options):
    """Read scikit-allel field arrays for callers using the existing array layout."""
    from gwaslab_agent.common.extras import missing_extra

    try:
        from allel import read_vcf
    except ImportError as exc:
        raise missing_extra("allel") from exc
    from gwaslab_agent.io.files import require_input_file

    require_input_file(path, "VCF")
    return read_vcf(path, **options)
