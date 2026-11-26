"""Acquisition and read-back checks for the Catalog examples."""

from pathlib import Path
from time import perf_counter
from zlib import error as ZlibError

import pandas as pd

import gwaslab_agent as gl
from gwaslab_agent.common.errors import GwaslabError, InputError

TUTORIAL_GWAS = "GCST90013445"
TUTORIAL_PGS = "PGS000001"


def download_catalog_batch(accessions, directory, **options):
    previous = gl.check_downloaded_ref(verbose=False)
    cached = {key: record["local_path"] for key, record in previous.items()
              if record.get("local_path") and Path(record["local_path"]).is_file()}
    started = perf_counter()
    items = gl.download_datasets(accessions, output_dir=directory, **options)
    elapsed = round(perf_counter() - started, 3)
    registry = gl.check_downloaded_ref(verbose=False)
    for item in items:
        if item["status"] == "ok":
            key = item["key"]
            record = registry[key]
            path = gl.get_path(key, verbose=False)
            item.update(registered_path=path, variant=record.get("variant"), build=record.get("build"),
                        source_url=record.get("url"), md5_verified=record.get("md5_verified"),
                        bytes=Path(path).stat().st_size, cache_hit=cached.get(key) == path)
    return items, elapsed


def check_catalog_sumstats(item, out):
    from gwaslab_agent.io.sumstats.detect import detect_sumstats_format
    from gwaslab_agent.pipeline.outputs import table_checksum

    path = Path(item["registered_path"])
    started = perf_counter()
    try:
        # --8<-- [start:catalog_sumstats]
        if item["build"] != "GRCh38":
            raise InputError(f"{TUTORIAL_GWAS} requires declared GRCh38 coordinates")
        detected = detect_sumstats_format(path)["best_format"]
        fmt = detected if detected != "unknown" else "auto"
        study = gl.load(path, fmt=fmt, build="38", study=TUTORIAL_GWAS, trait="Type 1 diabetes", verbose=False)
        required = {"CHR", "POS", "EA", "NEA", "BETA", "SE", "P"}
        if missing := required - set(study.data):
            raise InputError(f"Missing variant columns: {', '.join(sorted(missing))}")
        before = len(study.data)
        # Keep the reported frequencies, including missing values, through variant QC.
        study.data.rename(columns={"EAF": "reported_eaf"}, inplace=True)
        study.basic_check(remove=True, remove_dup=True, verbose=False)
        if missing := required - set(study.data):
            raise InputError(f"No usable values in required columns: {', '.join(sorted(missing))}")
        study.data = study.data.dropna(subset=sorted(required)).rename(columns={"reported_eaf": "EAF"})
        if study.data.empty:
            raise InputError("No usable Catalog variants after QC")
        if "EAF" not in study.data:
            study.data["EAF"] = pd.Series(pd.NA, index=study.data.index, dtype="Float64")
        study.update_meta(verbose=False)
        checkpoint = out / "results" / f"{TUTORIAL_GWAS}-qc.gsf"
        checkpoint.parent.mkdir(exist_ok=True)
        study.save(fmt="gsf", out=checkpoint, write_log=False, verbose=False)
        saved = gl.load(checkpoint, verbose=False)
        checksum = table_checksum(study)
        if saved.build != "38" or table_checksum(saved) != checksum:
            raise InputError("The Catalog GSF read-back differs from the QC table")
        # --8<-- [end:catalog_sumstats]
    except (GwaslabError, OSError, EOFError, ValueError, ZlibError) as error:
        return {"status": "error", "error": f"{path}: {error}"}
    return {"status": "ok", "formatbook": fmt, "before_qc": before, "after_qc": len(saved.data),
            "missing_eaf": int(saved.data["EAF"].isna().sum()), "gsf": str(checkpoint.relative_to(out)),
            "checksum": checksum, "seconds": round(perf_counter() - started, 3)}
