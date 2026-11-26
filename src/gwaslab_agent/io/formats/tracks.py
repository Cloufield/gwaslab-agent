"""L1 loaders for genomic files drawn by plots (GTF/GFF, BED, bigBed, bigWig, BEDPE,
chromatin-state BED, cytobands).

ARCHITECTURE.md §3 L3 viz rule 2: plots never read files. The plot ops
(``gl.plot_track``, ``gl.plot_arc``, ``gl.plot_panels``, ``Sumstats.plot_phenogram``) call
these readers and hand the loaded data to ``gwaslab_agent.viz``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab_agent.io.formats.tabular import read_delimited

from gwaslab_agent.common.log import Log
from gwaslab_agent.common.package_data import DATA_DIR
from gwaslab_agent.io.formats.bed import BED_SUFFIXES, read_bed
from gwaslab_agent.io.formats.bedpe import read_bedpe
from gwaslab_agent.io.formats.bigwig_bigbed import (
    BIGBED_SUFFIXES,
    BIGWIG_SUFFIXES,
    PYBigWig_AVAILABLE,
    read_bigbed,
    read_bigwig,
)
from gwaslab_agent.io.formats.gtf import read_gtf
from gwaslab_agent.schema.chromosomes import get_number_to_chr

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


def detect_track_format(path: str, log: Optional[Log] = None) -> str:
    """File format from the extension: gtf, bed, bigwig or bigbed (GTF when unknown)."""
    if log is None:
        log = Log()
    lower = str(path).lower()
    if lower.endswith((".gtf", ".gtf.gz", ".gff", ".gff.gz")):
        return "gtf"
    if lower.endswith(BED_SUFFIXES):
        return "bed"
    if lower.endswith(BIGWIG_SUFFIXES):
        return "bigwig"
    if lower.endswith(BIGBED_SUFFIXES):
        return "bigbed"
    log.warning(f"Could not auto-detect file format from {path}. Assuming GTF.")
    return "gtf"


def _flanked_0based(region: RegionTuple, region_flank_factor: float) -> Tuple[int, int]:
    """1-based closed ``(chrom, start, end)`` plus flank -> 0-based half-open ``[start, end)``."""
    flank = int(region_flank_factor * (region[2] - region[1]))
    return max(0, region[1] - 1 - flank), region[2] + flank


def read_track(
    path: str,
    region: RegionTuple,
    *,
    file_format: Optional[str] = None,
    region_flank_factor: float = 0.05,
    chr_dict: Optional[Dict] = None,
    species: Optional[str] = None,
    log: Optional[Log] = None,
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
        Chromosome number to file chromosome name; the names of ``species`` by default.
    species : str, optional
        Species of ``region``'s chromosome number; human by default.

    Returns
    -------
    TrackData
    """
    if log is None:
        log = Log()
    fmt = (file_format or detect_track_format(path, log=log)).lower()
    chr_dict = chr_dict if chr_dict is not None else get_number_to_chr(species=species or "homo sapiens")
    chrom = chr_dict[region[0]]
    if fmt in ("gtf", "gff"):
        log.write(f" -Processing GTF from: {path}")
        log.write(f"  -Loading GTF for chromosome {chrom}")
        return TrackData("gtf", str(path), table=read_gtf(path, chrom=chrom))
    if fmt == "bed":
        log.write(f" -Processing BED from: {path}")
        log.write("  -Loading BED file")
        return TrackData("bed", str(path), table=read_bed(path, log=log))
    if fmt in ("bigwig", "bw"):
        _require_pybigwig()
        start, end = _flanked_0based(region, region_flank_factor)
        log.write(f" -Reading bigWig from: {path}")
        log.write(f"  -Querying {chrom}:{start}-{end} (0-based)")
        try:
            values = read_bigwig(bw_path=path, chrom=chrom, start=start, end=end, as_dataframe=False,
                                 numpy=True, log=log)
        except Exception as e:  # noqa: BLE001  (an unreadable region draws an empty track)
            log.warning(f"  -Error reading bigWig file: {e}")
            values = None
        if isinstance(values, list):
            values = np.array(values)
        return TrackData("bigwig", str(path), values=values, start_0based=start)
    if fmt in ("bigbed", "bb"):
        _require_pybigwig()
        start, end = _flanked_0based(region, region_flank_factor)
        log.write(f" -Processing bigBed from: {path}")
        if start >= end:
            log.warning(f"  -Invalid coordinate range after conversion: start={start}, end={end}")
            return TrackData("bigbed", str(path), table=pd.DataFrame(), start_0based=start)
        log.write(f"  -Loading bigBed for chromosome {chrom} (0-based: {start}-{end})")
        try:
            table = read_bigbed(bb_path=path, chrom=chrom, start=start, end=end, with_string=True,
                                log=log)
        except Exception as e:  # noqa: BLE001
            log.warning(f"  -Error reading bigBed file: {e}")
            try:
                with log.muted():
                    header_df = read_bigbed(path, chrom=None, log=log)
                info = header_df[header_df["chrom"] == chrom] if len(header_df) > 0 else header_df
                if len(info) > 0:
                    log.warning(f"  -Chromosome {chrom} size: {info.iloc[0]['size']}, "
                                f"requested range: {start}-{end}")
            except Exception:  # noqa: BLE001
                pass
            table = pd.DataFrame()
        return TrackData("bigbed", str(path), table=table, start_0based=start)
    raise ValueError(f"Unsupported file format: {fmt}. Use 'gtf', 'bed', 'bigwig', or 'bigbed'.")


def read_arcs(path: Union[str, pd.DataFrame], log: Optional[Log] = None) -> pd.DataFrame:
    """Read a BEDPE contact file for an arc panel (a DataFrame is returned unchanged)."""
    if log is None:
        log = Log()
    if isinstance(path, pd.DataFrame):
        return path
    log.write(f"Reading BEDPE file: {path}")
    return read_bedpe(path, log=log)


def read_chromatin_states(path: str, region: RegionTuple, log: Optional[Log] = None) -> pd.DataFrame:
    """Read a Roadmap chromatin-state BED (``chrN  start  end  N_STATE``) for ``region``.

    Returns
    -------
    pandas.DataFrame
        ``START, END, STATE_i`` of the segments overlapping ``region``.
    """
    if log is None:
        log = Log()
    log.write(f" -Loading chromatin states: {path}")
    df = read_delimited(path, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["ID", "START", "END", "STATE"],
                     comment="#")
    chrom = df["ID"].astype("string").str.extract(r"^(?:chr)?([0-9]+|X|Y)", expand=False)
    want = str(region[0])
    state = df["STATE"].astype("string").str.extract(r"^([0-9]+)", expand=False)
    keep = (chrom == want) & (df["END"] > region[1]) & (df["START"] < region[2]) & state.notna()
    out = pd.DataFrame({"START": df.loc[keep, "START"].astype(int), "END": df.loc[keep, "END"].astype(int),
                        "STATE_i": state[keep].astype(int)})
    log.write(f"  -Segments in region: {len(out)}")
    return out.reset_index(drop=True)


CYTOBAND_COLUMNS = ["CHR", "START", "END", "ARM", "STAIN"]


def default_cytoband_path(build: str) -> Path:
    """Bundled UCSC cytoband table for build ``19`` or ``38``."""
    build = str(build)
    if build not in ("19", "38"):
        raise ValueError(f"no bundled cytoband table for build {build!r}; use 19 or 38, or pass cytoband_path")
    return Path(DATA_DIR) / "cytoband" / f"cytoBand_hg{build}.txt.gz"


def read_cytobands(path: Union[str, Path]) -> pd.DataFrame:
    """Read a UCSC ``cytoBand.txt`` table: ``CHR`` (``chr1``...), ``START``, ``END``, ``ARM``, ``STAIN``."""
    table = read_delimited(path, sep=r"\s+", header=None, compression="infer")
    if table.shape[1] < 5:
        raise ValueError(f"{path}: a cytoband table has 5 columns (chrom, start, end, name, gieStain)")
    table = table.iloc[:, :5]
    table.columns = CYTOBAND_COLUMNS
    return table


def _require_pybigwig() -> None:
    if not PYBigWig_AVAILABLE:
        raise ImportError("pyBigWig is not installed. Install it with: pip install pybigwig")
