"""L1 loader for genomic track files drawn by plots (GTF/GFF, BED, bigBed, bigWig, BEDPE).

ARCHITECTURE.md §3 L3 viz rule 2: plots never read files. The op layer (or, until the §8
step 8b.2 ``plot_panels`` op exists, the panel loading step of ``plot_panels``) calls
:func:`read_track` / :func:`read_arcs` and hands the loaded data to the plot.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab.common.log import Log
from gwaslab.io.formats.bed import read_bed
from gwaslab.io.formats.bedpe import read_bedpe
from gwaslab.io.formats.bigwig_bigbed import (
    BIGBED_SUFFIXES,
    BIGWIG_SUFFIXES,
    PYBigWig_AVAILABLE,
    read_bigbed,
    read_bigwig,
)
from gwaslab.io.formats.gtf import read_gtf
from gwaslab.schema.chromosomes import get_number_to_chr

RegionTuple = Tuple[int, int, int]


@dataclass
class TrackData:
    """A track file loaded for one region.

    Attributes
    ----------
    format : str
        ``"gtf"``, ``"bed"``, ``"bigbed"`` or ``"bigwig"``.
    source : str
        Path the data was read from (for log messages).
    table : pandas.DataFrame, optional
        Rows of a GTF/BED/bigBed file (GTF: the queried chromosome only; bigBed: the
        flanked region only; BED: the whole file). ``None`` for bigWig.
    values : numpy.ndarray, optional
        bigWig per-base values from ``start_0based``; ``None`` for feature files or when
        the query failed.
    start_0based : int, optional
        0-based start of the bigWig/bigBed query.
    """

    format: str
    source: str
    table: Optional[pd.DataFrame] = None
    values: Optional[np.ndarray] = None
    start_0based: Optional[int] = None


def detect_track_format(path: str, log: Log = Log()) -> str:
    """File format from the extension: gtf, bed, bigwig or bigbed (GTF when unknown)."""
    lower = str(path).lower()
    if lower.endswith((".gtf", ".gtf.gz", ".gff", ".gff.gz")):
        return "gtf"
    if lower.endswith((".bed", ".bed.gz")):
        return "bed"
    if lower.endswith(BIGWIG_SUFFIXES):
        return "bigwig"
    if lower.endswith(BIGBED_SUFFIXES):
        return "bigbed"
    log.warning(f"Could not auto-detect file format from {path}. Assuming GTF.")
    return "gtf"


def _flanked_0based(region: RegionTuple, region_flank_factor: float) -> Tuple[int, int]:
    flank = region_flank_factor * (region[2] - region[1])
    return max(0, region[1] - 1 - int(flank)), region[2] - 1 + int(flank)


def read_track(
    path: str,
    region: RegionTuple,
    *,
    file_format: Optional[str] = None,
    region_flank_factor: float = 0.05,
    chr_dict: Optional[Dict] = None,
    verbose: bool = True,
    log: Log = Log(),
) -> TrackData:
    """Read the part of a track file needed to draw ``region``.

    Parameters
    ----------
    path : str
        GTF/GFF, BED, bigBed or bigWig file.
    region : tuple of int
        ``(chromosome number, start, end)``, 1-based.
    file_format : str, optional
        ``gtf``, ``gff``, ``bed``, ``bigwig``/``bw`` or ``bigbed``/``bb``; detected from
        the extension when omitted.
    region_flank_factor : float
        Flank added on both sides, as a fraction of the region length.
    chr_dict : dict, optional
        Chromosome number to file chromosome name; ``get_number_to_chr()`` by default.

    Returns
    -------
    TrackData
    """
    fmt = (file_format or detect_track_format(path, log=log)).lower()
    chr_dict = chr_dict if chr_dict is not None else get_number_to_chr()
    chrom = chr_dict[region[0]]
    if fmt in ("gtf", "gff"):
        log.write(f" -Processing GTF from: {path}", verbose=verbose)
        log.write(f"  -Loading GTF for chromosome {chrom}", verbose=verbose)
        return TrackData("gtf", str(path), table=read_gtf(path, chrom=chrom))
    if fmt == "bed":
        log.write(f" -Processing BED from: {path}", verbose=verbose)
        log.write("  -Loading BED file", verbose=verbose)
        return TrackData("bed", str(path), table=read_bed(path, verbose=verbose, log=log))
    if fmt in ("bigwig", "bw"):
        _require_pybigwig()
        start, end = _flanked_0based(region, region_flank_factor)
        log.write(f" -Reading bigWig from: {path}", verbose=verbose)
        log.write(f"  -Querying {chrom}:{start}-{end} (0-based)", verbose=verbose)
        try:
            values = read_bigwig(bw_path=path, chrom=chrom, start=start, end=end, as_dataframe=False,
                                 numpy=True, verbose=verbose, log=log)
        except Exception as e:  # noqa: BLE001  (an unreadable region draws an empty track)
            log.warning(f"  -Error reading bigWig file: {e}")
            values = None
        if isinstance(values, list):
            values = np.array(values)
        return TrackData("bigwig", str(path), values=values, start_0based=start)
    if fmt in ("bigbed", "bb"):
        _require_pybigwig()
        start, end = _flanked_0based(region, region_flank_factor)
        log.write(f" -Processing bigBed from: {path}", verbose=verbose)
        if start >= end:
            log.warning(f"  -Invalid coordinate range after conversion: start={start}, end={end}")
            return TrackData("bigbed", str(path), table=pd.DataFrame(), start_0based=start)
        log.write(f"  -Loading bigBed for chromosome {chrom} (0-based: {start}-{end})", verbose=verbose)
        try:
            table = read_bigbed(bb_path=path, chrom=chrom, start=start, end=end, with_string=True,
                                verbose=verbose, log=log)
        except Exception as e:  # noqa: BLE001
            log.warning(f"  -Error reading bigBed file: {e}")
            try:
                header_df = read_bigbed(path, chrom=None, verbose=False, log=log)
                info = header_df[header_df["chrom"] == chrom] if len(header_df) > 0 else header_df
                if len(info) > 0:
                    log.warning(f"  -Chromosome {chrom} size: {info.iloc[0]['size']}, "
                                f"requested range: {start}-{end}")
            except Exception:  # noqa: BLE001
                pass
            table = pd.DataFrame()
        return TrackData("bigbed", str(path), table=table, start_0based=start)
    raise ValueError(f"Unsupported file format: {fmt}. Use 'gtf', 'bed', 'bigwig', or 'bigbed'.")


def read_arcs(path: Union[str, pd.DataFrame], verbose: bool = True, log: Log = Log()) -> pd.DataFrame:
    """Read a BEDPE contact file for an arc panel (a DataFrame is returned unchanged)."""
    if isinstance(path, pd.DataFrame):
        return path
    log.write(f"Reading BEDPE file: {path}", verbose=verbose)
    return read_bedpe(path, verbose=verbose, log=log)


def _require_pybigwig() -> None:
    if not PYBigWig_AVAILABLE:
        raise ImportError("pyBigWig is not installed. Install it with: pip install pybigwig")
