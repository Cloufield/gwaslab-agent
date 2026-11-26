"""Align study variants to PLINK reference sidecar rows."""

from typing import Union

import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.schema.chromosomes import contig_number

#: PLINK labels of the pseudo-autosomal region, read as X.
_PLINK_PAR_LABELS = {"XY", "PAR1", "PAR2"}


def _plink_chr_to_sumstats_chr(plink_chr: Union[str, int, float], 
                                mapper: ChromosomeMapper) -> Union[str, int, None]:
    """Convert PLINK chromosome (from BIM/PVAR file) to sumstats chromosome format using ChromosomeMapper.
    
    PLINK uses numeric codes for chromosomes:
    - 1-22: Autosomes
    - 23: X chromosome
    - 24: Y chromosome
    - 25: XY (pseudo-autosomal region)
    - 26: MT (mitochondrial)
    
    This notation is consistent across both PLINK 1.9 and PLINK 2.0. BIM files (PLINK 1.9)
    and PVAR files (PLINK 2.0) store chromosomes as numeric strings ("1", "23", ..., "26") or,
    with ``--output-chr``, as names: X, Y, XY, MT/M, PAR1/PAR2, optionally prefixed "chr".
    Names are resolved with the project's chromosome mapping (``schema.chromosomes``).
    
    By default, sumstats only have 1-25, and XY (PLINK 25) is treated as X (23).
    MT (PLINK 26) maps to 25 in sumstats.
    
    Note: The pseudo-autosomal region (PAR, PLINK 25) is mapped to chrX/chr23 in sumstats.
    
Parameters
----------
plink_chr : str, int, or float
    PLINK chromosome from BIM/PVAR file (typically string like "1", "23", "24", "25", "26")
mapper : ChromosomeMapper
    ChromosomeMapper instance with detected sumstats format
Returns
-------
str, int, or None
    Chromosome in sumstats format, or None if unconvertible
    
References
----------
    PLINK 1.9 chromosome notation: https://www.cog-genomics.org/plink/1.9/filter#chr
    PLINK 2.0 chromosome notation: https://www.cog-genomics.org/plink/2.0/filter#chr
"""
    # Handle None, NaN, or empty values
    if plink_chr is None or (not isinstance(plink_chr, str) and pd.isna(plink_chr)):
        return None
    label = str(plink_chr).strip()
    if label.upper().startswith("CHR"):
        label = label[3:]
    if label == "":
        return None
    try:
        as_float = float(label)
    except (ValueError, TypeError):
        as_float = None
    if as_float is not None:
        # PLINK numeric codes: 25 (XY) -> 23 (X), 26 (MT) -> 25 (MT)
        if not as_float.is_integer():
            return None
        plink_chr_num = int(as_float)
        if plink_chr_num == 25:
            sumstats_chr_num = 23
        elif plink_chr_num == 26:
            sumstats_chr_num = 25
        elif 1 <= plink_chr_num <= 24:
            sumstats_chr_num = plink_chr_num
        else:
            return None
    elif label.upper() in _PLINK_PAR_LABELS:
        # Pseudo-autosomal region labels (PLINK XY, PLINK 2 PAR1/PAR2) map to X
        sumstats_chr_num = contig_number("X", mapper.species)
    else:
        # Named chromosomes (X, Y, MT, M, chrX, ...) through the project's mapping
        sumstats_chr_num = contig_number(label, mapper.species)
        if sumstats_chr_num is None:
            return None

    # Use mapper to convert numeric code to sumstats format
    return mapper.number_to_sumstats(sumstats_chr_num)


def _allele_pair_keys(keys: pd.DataFrame, ea: pd.Series, nea: pd.Series) -> None:
    """Add case-insensitive, unordered allele pairs to a table of lookup keys."""
    a = ea.astype("string").str.upper()
    b = nea.astype("string").str.upper()
    ordered = a <= b
    keys["first"] = a.where(ordered, b)
    keys["second"] = b.where(ordered, a)


def _match_sumstats_with_ref_bim(sumstats: pd.DataFrame, ref_bim_all: pd.DataFrame,
                                 has_allele_info: bool, log: Log) -> tuple[pd.DataFrame, int]:
    """Return a copy of ``sumstats`` with ``SNPID_bim`` (the first compatible reference ID per
    study row) and the match count; ``sumstats`` is not modified.

    Match chromosome and position, plus the unordered allele pair when available.
    Rows without a match keep their study ID. Reference order breaks ties.
    """
    sumstats = sumstats.copy(deep=False)  # SNPID_bim and POS are written below
    sumstats["SNPID_bim"] = sumstats["SNPID"].copy()
    if ref_bim_all.empty:
        log.write(" -Warning: ref_bim is empty. Using original SNPIDs.")
        return sumstats, 0

    mapper = ChromosomeMapper(species="homo sapiens", log=log)
    notation = mapper.detect_sumstats_format(sumstats["CHR"])
    log.write(f" -Detected sumstats chromosome format: {notation}")
    chrom = ref_bim_all["CHR_bim"]
    codes = {c: _plink_chr_to_sumstats_chr(c, mapper) for c in chrom.dropna().unique()}
    mapped = chrom.map(codes)
    invalid = mapped.isna().sum()
    if invalid:
        log.write(f" -Warning: {invalid} BIM variants have unconvertible chromosome notation.")
    if invalid == len(mapped):
        log.write(" -Error: No valid chromosomes found in BIM after conversion.")
        return sumstats, 0

    study_chr = sumstats["CHR"].dropna()
    if not study_chr.empty and isinstance(study_chr.iloc[0], str):
        # A study may store numeric chromosome codes as strings.
        mapped = chrom.map({code: str(value) for code, value in codes.items() if value is not None})
    if not pd.api.types.is_integer_dtype(sumstats["POS"]):
        sumstats["POS"] = sumstats["POS"].astype("Int64" if sumstats["POS"].hasnans else int)
    query = sumstats[["CHR", "POS"]].copy()
    ref_pos = pd.to_numeric(ref_bim_all["POS_bim"])
    # A small study may overlap only a tiny fraction of a whole-genome panel.
    candidate = mapped.notna() & ref_pos.isin(query["POS"].dropna())
    ref = ref_bim_all.loc[candidate]
    reference = pd.DataFrame({"CHR": mapped[candidate], "POS": ref_pos[candidate]})
    if has_allele_info:
        _allele_pair_keys(query, sumstats["EA"], sumstats["NEA"])
        _allele_pair_keys(reference, ref["EA_bim"], ref["NEA_bim"])

    # Deduplicate before lookup so repeated study rows cannot multiply reference hits.
    reference["SNPID"] = ref["SNPID"]
    keys = list(query.columns)
    unique = reference.dropna(subset=keys).drop_duplicates(keys, keep="first").set_index(keys)
    positions = unique.index.get_indexer(pd.MultiIndex.from_frame(query))
    matched = positions >= 0
    count = int(matched.sum())
    if count:
        ids = sumstats["SNPID"].array.copy()
        ids[matched] = unique["SNPID"].array.take(positions[matched])
        sumstats["SNPID_bim"] = ids
    elif not has_allele_info:
        log.write(" -No matching CHR/POS found in reference BIM.")
    fields = "CHR, POS, EA, NEA" if has_allele_info else "CHR, POS"
    log.write(f" -Matched {count} variants using {fields}.")
    return sumstats, count
