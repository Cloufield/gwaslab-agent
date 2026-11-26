"""Audit the compatibility of independently published GWAS summary statistics."""

import shutil
import subprocess
import sys
from hashlib import file_digest
from itertools import islice
from pathlib import Path
from time import perf_counter
from zlib import decompressobj
from zlib import error as ZlibError

from _end_to_end_catalog import TUTORIAL_GWAS, download_catalog_batch

import numpy as np
import pandas as pd

import gwaslab_agent as gl
from gwaslab_agent.common.download import http_get, stream_download, verify_md5
from gwaslab_agent.common.errors import DependencyError, GwaslabError, InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.files import stage_output, write_json
from gwaslab_agent.io.sumstats.detect import detect_sumstats_format
from gwaslab_agent.pipeline.outputs import table_checksum
from gwaslab_agent.schema.headers import load_keywords

PAN_REGION = "16:53750000-53850000"
GIANT_FILE = "GIANT_HEIGHT_Wood_et_al_2014_publicrelease_HapMapCeuFreq.txt.gz"
PAN_FILE = "continuous-21001-both_sexes-irnt.tsv.bgz"
CATALOG_FILE = f"{TUTORIAL_GWAS}.h.tsv.gz"
SOURCES = {
    "giant-height": (
        f"https://giant-consortium.web.broadinstitute.org/images/0/01/{GIANT_FILE}",
        GIANT_FILE, "99", "full",
    ),
    "pan-ukb-bmi": (
        f"https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/{PAN_FILE}",
        f"{PAN_FILE.removesuffix('.tsv.bgz')}.chr16.tsv", "19", PAN_REGION,
    ),
    "koges-bmi": (
        "https://koges.leelabsg.org/download/KoGES_BMI", "KoGES_BMI.tsv.gz", "19", "full",
    ),
    "catalog-t1d": (
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
        f"GCST90013001-GCST90014000/{TUTORIAL_GWAS}/harmonised/{CATALOG_FILE}",
        CATALOG_FILE, "38", "full",
    ),
    "opengwas-bmi": (
        "https://opengwas.io/datasets/ieu-a-2", "ieu-a-2.vcf.gz", "19", "full",
    ),
}
DEFAULT_SOURCES = tuple(source for source in SOURCES if source != "opengwas-bmi")
OPENGWAS_STUDY = "ieu-a-2"

REFERENCE_AF = "Freq.Allele1.HapMapCEU"
PAN_QUALITY = "low_confidence_EUR"
SAMPLE_ROWS = 32
SOURCE_COLUMNS = {
    "giant-height": {"rsID": "MarkerName", "EA": "Allele1", "NEA": "Allele2", "BETA": "b",
                     "SE": "SE", "P": "p", "N": "N", REFERENCE_AF: REFERENCE_AF},
    "pan-ukb-bmi": {"CHR": "chr", "POS": "pos", "EA": "alt", "NEA": "ref", "EAF": "af_EUR",
                     "BETA": "beta_EUR", "SE": "se_EUR", "MLOG10P": "neglog10_pval_EUR",
                     PAN_QUALITY: PAN_QUALITY},
    "opengwas-bmi": {"CHR": "CHROM", "POS": "POS", "EA": "ALT", "NEA": "REF", "EAF": "AF",
                     "BETA": "ES", "SE": "SE", "MLOG10P": "LP", "N": "SS"},
    "koges-bmi": {"CHR": "chrom", "POS": "pos", "EA": "alt", "NEA": "ref", "EAF": "af",
                  "BETA": "beta", "SE": "sebeta", "P": "pval", "ac": "ac"},
    "catalog-t1d": {"CHR": "chromosome", "POS": "base_pair_location", "EA": "effect_allele",
                    "NEA": "other_allele", "EAF": "effect_allele_frequency", "BETA": "beta",
                    "SE": "standard_error", "P": "p_value", "rsID": "rsid"},
}
NUMERIC = {"CHR", "POS", "EAF", "BETA", "SE", "P", "MLOG10P", "N", "ac", REFERENCE_AF}
SOURCE_ERRORS = (GwaslabError, OSError, EOFError, ValueError, ZlibError, subprocess.SubprocessError)
REPORT_COLUMNS = [
    "source", "status", "build", "scope", "detected_format", "load_mode", "formatbook",
    "before_qc", "after_qc", "missing_eaf", "input_sha256", "gsf", "checksum", "error",
]


def fetch_pan_region(url, path):
    tabix = shutil.which("tabix")
    if tabix is None:
        raise InputError("Install tabix with HTTPS support to fetch the Pan-UK Biobank region")
    with http_get(url, headers={"Range": "bytes=0-65535"}, stream=True) as response:
        if response.status_code != 206 or not response.headers.get("Content-Range", "").startswith("bytes 0-"):
            raise InputError("Pan-UK Biobank server did not honor the bounded header request")
        header = decompressobj(31).decompress(response.raw.read(65_536)).split(b"\n", 1)[0]
    if not header.startswith(b"chr\tpos\tref\talt\t"):
        raise InputError("Unexpected Pan-UK Biobank file header")
    with stage_output(path) as staged, staged.open("wb") as stream:
        stream.write(header + b"\n")
        stream.flush()
        start = stream.tell()
        subprocess.run([tabix, "-D", url, PAN_REGION], stdout=stream, stderr=subprocess.PIPE,
                       check=True, timeout=120)
        if stream.tell() == start:
            raise InputError(f"No Pan-UK Biobank variants in {PAN_REGION}")


def acquire(source, inputs, allow_download):
    url, name, _, _ = SOURCES[source]
    path = inputs / (TUTORIAL_GWAS if source == "catalog-t1d" else source) / name
    if source == "opengwas-bmi":
        for item in (path, path.with_name(path.name + ".tbi")):
            if not item.is_file():
                raise InputError(f"Missing {item}. Download the VCF and its index from {url} into {path.parent}.")
        return path
    if not path.is_file():
        if not allow_download:
            raise InputError(f"Missing cached input {path}. Run with --download-inputs.")
        path.parent.mkdir(parents=True, exist_ok=True)
        if source == "pan-ukb-bmi":
            fetch_pan_region(url, path)
        elif source == "catalog-t1d":
            items, _ = download_catalog_batch([TUTORIAL_GWAS], inputs)
            item = items[0]
            if item["status"] != "ok":
                raise InputError(item["error"]["message"])
            if item["variant"] != "harmonised" or item["build"] != "GRCh38" or Path(item["path"]) != path:
                raise InputError(f"Expected {path.name} in the GWAS Catalog harmonised GRCh38 release")
        else:
            stream_download(url, str(path), overwrite=False, progress_log=Log())
    return path


def vcf_sample(path):
    try:
        import pysam
    except ImportError as error:
        raise DependencyError("Install GWASLab's ref extra to verify the GWAS-VCF and its index") from error

    records = []
    with pysam.VariantFile(str(path)) as vcf:
        if OPENGWAS_STUDY not in vcf.header.samples:
            raise InputError(f"Missing GWAS-VCF sample {OPENGWAS_STUDY}")
        if not any(record.key == "contig" and record.get("assembly") in {"GRCh37", "HG19/GRCh37"}
                   for record in vcf.header.records):
            raise InputError("The GWAS-VCF input must declare GRCh37")
        if vcf.index is None:
            raise InputError(f"Unreadable GWAS-VCF index {path}.tbi")
        for variant in islice(vcf, SAMPLE_ROWS):
            if not variant.alts or len(variant.alts) != 1:
                raise InputError("Expected biallelic records in the OpenGWAS BMI release")
            sample = variant.samples[OPENGWAS_STUDY]
            row = {"CHROM": variant.chrom, "POS": variant.pos, "ALT": variant.alts[0], "REF": variant.ref}
            for field in ("AF", "ES", "SE", "LP", "SS"):
                value = sample.get(field)
                row[field] = value[0] if isinstance(value, tuple) and value else value
            records.append(row)
        if records:
            first = records[0]
            chrom, pos = first["CHROM"], first["POS"]
            indexed = vcf.fetch(chrom, pos - 1, pos)
            if not any(record.pos == pos and record.ref == first["REF"] and record.alts == (first["ALT"],)
                       for record in indexed):
                raise InputError(f"GWAS-VCF index did not return the variant at {chrom}:{pos}")
    return pd.DataFrame(records)


def expected_sample(source, path):
    raw = vcf_sample(path) if source == "opengwas-bmi" else pd.read_csv(path, sep="\t", nrows=SAMPLE_ROWS)
    if raw.empty:
        raise InputError("No variant rows in input")
    mapping = SOURCE_COLUMNS[source]
    if missing := set(mapping.values()) - set(raw):
        raise InputError(f"Missing source fields: {', '.join(sorted(missing))}")
    return raw[list(mapping.values())].rename(columns={raw: canonical for canonical, raw in mapping.items()})


def verify_fields(study, expected, source):
    if missing := set(expected) - set(study.data):
        raise InputError(f"Missing mapped fields: {', '.join(sorted(missing))}")
    if source == "giant-height" and "EAF" in study.data:
        raise InputError("HapMap CEU reference frequency must remain separate from EAF")
    if source == "koges-bmi" and "N" in study.data:
        raise InputError("KoGES ac is ALT allele count and must not be mapped to N")
    sample = study.data.iloc[:len(expected)]
    if len(sample) != len(expected):
        raise InputError(f"Expected {len(expected)} sample variants, loaded {len(sample)}")
    for name in expected:
        if name in NUMERIC:
            actual = pd.to_numeric(sample[name], errors="raise").to_numpy(dtype=float, na_value=np.nan)
            wanted = pd.to_numeric(expected[name], errors="raise").to_numpy(dtype=float, na_value=np.nan)
            matches = np.allclose(actual, wanted, rtol=1e-6, atol=0, equal_nan=True)
        else:
            actual = sample[name].astype("string").str.lower().reset_index(drop=True)
            wanted = expected[name].astype("string").str.lower().reset_index(drop=True)
            matches = actual.equals(wanted)
        if not matches:
            raise InputError(f"Mapped {name} values differ from source field {SOURCE_COLUMNS[source][name]}")


def explicit_mapping(source):
    keywords = {header: param for param, header in load_keywords().items()}
    mapping = SOURCE_COLUMNS[source]
    return {
        **{keywords[name]: raw for name, raw in mapping.items() if name in keywords},
        "other": [raw for name, raw in mapping.items() if name not in keywords],
        "include": list(mapping),
    }


def loader_options(source, path, build, expected):
    # --8<-- [start:sources_auto]
    common = {"build": build, "study": OPENGWAS_STUDY if source == "opengwas-bmi" else source, "verbose": False}
    try:
        auto = gl.load(path, fmt="auto", nrows=SAMPLE_ROWS, **common)
        verify_fields(auto, expected, source)
    except (GwaslabError, ValueError) as error:
        reason = str(error)
    else:
        return {**common, "fmt": "auto"}, "auto", None

    if source == "opengwas-bmi":
        return {**common, "fmt": "vcf"}, "formatbook", reason
    if source == "koges-bmi":
        return {**common, "fmt": "pheweb", "other": ["ac"]}, "formatbook", reason
    return {**common, "fmt": "auto", "sep": "\t", **explicit_mapping(source)}, "explicit", reason
    # --8<-- [end:sources_auto]


def run_qc(study, source):
    if source == "giant-height":
        study.fix_allele(remove=True, verbose=False)
        study.check_sanity(verbose=False)
        study.remove_dup(mode="r", remove_na=True, verbose=False)
        return

    # Preserve missing reported frequencies. GWAS-VCF defines SS as floating point.
    optional = {"EAF": "reported_eaf"}
    if source == "opengwas-bmi":
        study.data["N"] = pd.to_numeric(study.data["N"], errors="raise")
        optional["N"] = "reported_ss"
    if source == "pan-ukb-bmi":
        study.data[PAN_QUALITY] = study.data[PAN_QUALITY].astype("boolean")
    frequency = study.data["EAF"]
    valid = frequency.isna() | frequency.between(0, 1)
    if not valid.all():
        study.data = study.data.loc[valid]
    study.data.rename(columns=optional, inplace=True)
    study.basic_check(remove=True, remove_dup=True, verbose=False)
    study.data.rename(columns={alias: name for name, alias in optional.items()}, inplace=True)


def catalog_metadata(path):
    key = f"{TUTORIAL_GWAS}:harmonised"
    entry = gl.check_downloaded_ref(verbose=False).get(key, {})
    if entry.get("local_path") != str(path) or entry.get("build") != "GRCh38":
        raise InputError(f"Missing GRCh38 registration for {path}. Restore the sources registry or redownload the file.")
    md5 = entry.get("md5sum")
    if not md5 or not verify_md5(str(path), md5):
        raise InputError(f"GWAS Catalog publisher MD5 could not be verified for {path}")
    metadata = entry.get("meta_yaml", {}).get("local_path")
    return {"key": key, **{field: entry.get(field) for field in ("gcst_id", "variant", "build", "url")},
            "metadata_file": Path(metadata).name if metadata else None,
            "md5sum": md5, "md5_verified": True}


def audit_source(source, path, out, build):
    started = perf_counter()
    catalog = catalog_metadata(path) if source == "catalog-t1d" else None
    with path.open("rb") as stream:
        input_sha256 = file_digest(stream, "sha256").hexdigest()
    detected = detect_sumstats_format(path)["best_format"]
    expected = expected_sample(source, path)
    options, method, reason = loader_options(source, path, build, expected)
    before_load = perf_counter()
    study = gl.load(path, **options)
    before_qc = perf_counter()
    verify_fields(study, expected, source)
    count = len(study.data)
    if source == "pan-ukb-bmi":
        positions = study.data["POS"]
        if not (study.data["CHR"].eq(16) & positions.between(53_750_000, 53_850_000)).fillna(False).all():
            raise InputError(f"Pan-UK Biobank cache contains rows outside {PAN_REGION}")
    run_qc(study, source)
    required = set(expected) - {"rsID", "EAF", "N", "ac", PAN_QUALITY, REFERENCE_AF}
    if missing := required - set(study.data):
        raise InputError(f"No usable values in required fields: {', '.join(sorted(missing))}")
    if study.data.empty or study.data[list(required)].isna().any(axis=None):
        raise InputError("QC left an empty table or missing required statistics")
    study.update_meta(verbose=False)
    after_qc = perf_counter()
    qc_rows = len(study.data)
    missing_eaf = int(study.data["EAF"].isna().sum()) if "EAF" in study.data else None
    quality = None
    if source == "pan-ukb-bmi":
        quality = {str(flag).lower(): int(n) for flag, n in study.data[PAN_QUALITY].value_counts(dropna=False).items()}
    chromosomes = sorted(map(int, study.data["CHR"].dropna().unique())) if "CHR" in study.data else []
    checkpoint = out / "results" / f"{source}-qc.gsf"
    # --8<-- [start:sources_readback]
    checksum = table_checksum(study)
    with stage_output(checkpoint) as staged:
        study.save(fmt="gsf", out=staged, write_log=False, verbose=False)
        del study
        saved = gl.load(staged, verbose=False)
        if saved.meta["gwaslab"]["genome_build"] != build or table_checksum(saved) != checksum:
            raise InputError("GSF read-back differs from the QC table or declared build")
    # --8<-- [end:sources_readback]
    result = {
        "status": "ok", "input": str(path.relative_to(out)), "input_bytes": path.stat().st_size,
        "input_sha256": input_sha256, "detected_format": detected, "load_mode": method,
        "formatbook": options["fmt"], "auto_fallback": reason, "field_mapping": SOURCE_COLUMNS[source],
        "checked_source_rows": len(expected), "before_qc": count, "after_qc": qc_rows,
        "missing_eaf": missing_eaf, "quality_after_qc": quality, "chromosomes_after_qc": chromosomes,
        "gsf": str(checkpoint.relative_to(out)), "checksum": checksum, "registry": catalog,
        "seconds": {"load": round(before_qc - before_load, 3), "qc": round(after_qc - before_qc, 3),
                    "total": round(perf_counter() - started, 3)},
    }
    if source == "opengwas-bmi":
        with path.with_name(path.name + ".tbi").open("rb") as stream:
            result["index_sha256"] = file_digest(stream, "sha256").hexdigest()
    return result


def run_sources(out, selected, allow_download):
    results = []
    for source in selected:
        url, _, build, scope = SOURCES[source]
        result = {"source": source, "url": url, "build": {"19": "GRCh37", "38": "GRCh38", "99": "unknown"}[build],
                  "scope": scope}
        print(f"[{source}] {'Get missing inputs or use the cache' if allow_download else 'Use cached inputs'}", flush=True)
        started = perf_counter()
        path = None
        try:
            path = acquire(source, out / "inputs", allow_download)
            acquisition = perf_counter() - started
            result.update(audit_source(source, path, out, build))
            result["seconds"]["acquisition"] = round(acquisition, 3)
            print(f"[{source}] {result['before_qc']:,} → {result['after_qc']:,} variants", flush=True)
        except SOURCE_ERRORS as error:
            detail = str(error)
            if isinstance(error, subprocess.CalledProcessError) and error.stderr:
                detail = error.stderr.decode(errors="replace").strip() or detail
            message = f"{path}: {detail}" if path else detail
            result.update(status="error", error=message, seconds={"total": round(perf_counter() - started, 3)})
            print(f"[{source}] {message}", file=sys.stderr, flush=True)
        results.append(result)
    summary = out / "compatibility.tsv"
    with stage_output(summary) as staged:
        pd.DataFrame(results).reindex(columns=REPORT_COLUMNS).to_csv(staged, sep="\t", index=False)
    successes = sum(item["status"] == "ok" for item in results)
    status = "ok" if successes == len(results) else "partial_failure" if successes else "error"
    write_json(out / "run.json", {"section": "sources", "status": status, "sources": results}, indent=2)
    print(f"Results: {out / 'run.json'}")
    return 0 if status == "ok" else 5
