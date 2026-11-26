"""Prepare and publish ordered LD inputs for fine-mapping."""

from __future__ import annotations

from pathlib import Path
from shutil import rmtree
from tempfile import TemporaryDirectory
from urllib.parse import quote
from uuid import uuid4

import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.io.files import gzip_file, publish_new_files
from gwaslab_agent.io.formats.matrix import write_matrix
from gwaslab_agent.io.formats.tabular import write_delimited

VARIANT_COLUMNS = ["SNPID", "CHR", "POS", "EA", "NEA"]
_STAT_COLUMNS = ("Z", "BETA", "SE", "EAF", "N")


def ld_statistic(mode):
    parts = mode.split()
    if not parts or parts[0] not in ("r", "r2") or set(parts[1:]) - {"square", "gz"}:
        raise UsageError("mode must select r or r2 for a square LD matrix")
    return parts[0]


def extract_variants_in_locus(sumstats: pd.DataFrame, window_kb: int, locus: tuple[int, int]) -> pd.DataFrame:
    chrom, pos = locus
    half_width = window_kb * 1000
    in_locus = sumstats["CHR"].eq(chrom) & sumstats["POS"].ge(pos - half_width) & sumstats["POS"].lt(pos + half_width)
    return sumstats.loc[in_locus].copy()


def locus_sumstats(variants, suffixes):
    columns = [key + suffix for suffix in suffixes for key in _STAT_COLUMNS if key + suffix in variants]
    return variants[VARIANT_COLUMNS + columns]


def write_ld_filelist(inputs, *, out, label, window_kb, statistic, columns, filelist_name, log):
    """Publish one filelist after writing all its files in an export-specific directory."""
    out = Path(out).absolute()
    out.mkdir(parents=True, exist_ok=True)
    directory = out / f"locus-ld-{uuid4().hex}"
    directory.mkdir()
    records, messages = [], []
    published = False
    try:
        for row, stats, matrix, matrix_study, message in inputs:
            locus = quote(str(row["SNPID"]), safe=":")
            stem = f"{label}_{locus}_{window_kb}"
            order = directory / f"{stem}.snplist.raw"
            substudy = row.get("SUBSTUDY")
            matrix_stem = stem if matrix_study is None else f"{stem}_{matrix_study}"
            if substudy is not None:
                stem = f"{stem}_{substudy}"
            if not order.exists():
                id_column = "SNPID" if substudy is None else "SNP"
                write_delimited(stats[id_column], order, index=False, header=False)
            ld_path = directory / f"{matrix_stem}.ld.gz"
            stats_path = directory / f"{stem}.sumstats"
            compressed = stats_path.with_suffix(".sumstats.gz")
            if matrix is not None:
                write_matrix(ld_path, matrix)
            write_delimited(stats, stats_path, index=False)
            gzip_file(stats_path, compressed)
            records.append({**row, "SNPID_LIST": str(order), "LD_R_MATRIX": str(ld_path),
                            "LOCUS_SUMSTATS": str(compressed if substudy is None else stats_path),
                            "LD_STATISTIC": statistic or "", "LD_ALLELE_CODING": "ea" if statistic else ""})
            messages.append(message)
        table = pd.DataFrame(records, columns=columns)
        if table.empty:
            return None, table, "".join(messages)

        path = out / filelist_name(table)
        with TemporaryDirectory(prefix=".filelist-", dir=directory) as staging:
            staged = Path(staging) / path.name
            write_delimited(table, staged, index=False)
            try:
                publish_new_files([(staged, path)])
            except FileExistsError:
                path = out / f"{directory.name}.filelist"
                publish_new_files([(staged, path)])
            published = True
    finally:
        if not published:
            rmtree(directory)
    log.write(f" -File list is saved to: {path}")
    return str(path), table, "".join(messages)
