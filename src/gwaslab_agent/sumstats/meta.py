from typing import TYPE_CHECKING, Any, Dict, List, Optional, Union
from gwaslab_agent.common.version import gwaslab_info
import numpy as np
from gwaslab_agent.ops.infer_build import match_build_from_hapmap3
from gwaslab_agent.schema.build import _build_to_assembly
from gwaslab_agent.common.log import Log
import time
import pandas as pd

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.sumstats import Sumstats

def _init_meta(object: str = "Sumstats") -> Dict[str, Any]:
    """Initialize the meta information of the Sumstats Object.
"""
    metadata_ssf ={
                        "genotyping_technology":"Unknown", 
                        "gwas_id":"Unknown", 
                        "samples":{
                            "sample_size":"Unknown", 
                            "sample_ancestry":"Unknown", 
                            "ancestry_method":"self-reported|genetically determined", 
                        } ,
                        "trait_description":"Unknown", 
                        "minor_allele_freq_lower_limit":"Unknown", 
                        "data_file_name":"Unknown", 
                        "file_type":"Unknown", 
                        "data_file_md5sum":"Unknown", 
                        "is_harmonised":"Unchecked", 
                        "is_sorted":"Unchecked", 
                        "genome_assembly":"Unknown",
                        "date_last_modified":"Unknown", 
                        "coordinate_system":"1-based",
                        "sex": "M|F|combined"
                    }
    metadata_multi ={
                        "genome_assembly":"Unknown",
                        "date_last_modified":"Unknown", 
                        "coordinate_system":"1-based"
                    }
   
    # Sumstats
    if object=="Sumstats":
        metadata = {"gwaslab":{
                    "gwaslab_version": gwaslab_info()["version"],
                    "gwaslab_object":"gwaslab.Sumstats",
                    "study_name":"Sumstats1",
                    "trait":"Unknown",
                    "study_type":"Unknown",
                    "tissue":"Unknown",
                    "species":"homo sapiens",
                    "genome_build":"99",
                    "genome_build_confidence":"unknown",
                    "genome_build_source":"Unknown",
                    "sample_prevalence":"Unknown",
                    "ancestry":"Unknown",
                    "inferred_ancestry":"Unknown",
                    "population_prevalence":"Unknown",
                    "variants":{
                        "variant_number":"Unknown",
                        "min_P":"Unknown",
                        "number_of_chromosomes":"Unknown",
                    },
                    "samples":{
                        "sample_size":"Unknown",
                        "sample_size_case":"Unknown",
                        "sample_size_control":"Unknown",
                        "sample_size_median":"Unknown",
                        "sample_size_min":"Unknown",
                    },
                    "references":{
                        "ref_rsid_tsv":"Unknown",
                        "ref_rsid_vcf":"Unknown",
                        "ref_seq":"Unknown",
                        "ref_infer":"Unknown",
                        "ref_infer_af":"Unknown",
                        "ref_infer_daf":"Unknown",
                        "ref_rsid_to_chrpos_tsv":"Unknown",
                        "ref_rsid_to_chrpos_vcf":"Unknown"
                    }
                    }}
        metadata |= metadata_ssf
    
    # SumstatsMulti
    elif object=="SumstatsMulti":
        metadata = {"gwaslab":{
                            "gwaslab_version": gwaslab_info()["version"],
                            "gwaslab_object":"gwaslab.SumstatsMulti",
                            "group_name":"Group1",
                            "species":"homo sapiens",
                            "genome_build":"99",
                            "variants":{
                                "variant_number":"Unknown",
                                "min_P":"Unknown",
                                "number_of_chromosomes":"Unknown",
                            },
                            "samples":{
                                "sample_size":"Unknown",
                                "sample_size_case":"Unknown",
                                "sample_size_control":"Unknown",
                                "sample_size_median":"Unknown",
                                "sample_size_min":"Unknown",
                            },
                            "references":{
                                "ref_rsid_tsv":"Unknown",
                                "ref_rsid_vcf":"Unknown",
                                "ref_seq":"Unknown",
                                "ref_infer":"Unknown",
                                "ref_infer_af":"Unknown",
                                "ref_infer_daf":"Unknown",
                                "ref_rsid_to_chrpos_tsv":"Unknown",
                                "ref_rsid_to_chrpos_vcf":"Unknown"
                            }}}
        metadata |= metadata_multi
    return metadata.copy()

def format_study_type(fmt: Optional[str]) -> Optional[str]:
    """``study_type`` of a formatbook format (``QTL`` for tensorQTL and eQTL Catalogue); None if unset."""
    from gwaslab_agent.io.formatbook import _read_formatbook_entry

    try:
        return _read_formatbook_entry(fmt)["meta_data"].get("study_type")
    except (KeyError, TypeError, OSError, ValueError):
        return None


def _append_meta_record(old: str, new: str) -> str:
    if old == "Unknown" or old== "Unchecked":
        return new
    else:
        return "{}, {}".format(old, new)

#: Ops whose record marks a QC or harmonisation step done (the status view, ARCHITECTURE.md §4.9).
_QC_OPS = {"qc.fix_id": "id", "qc.fix_chr": "chr", "qc.fix_pos": "pos", "qc.fix_allele": "allele",
           "qc.check_sanity": "sanity", "qc.check_data_consistency": "consistency",
           "qc.normalize_allele": "normalize", "qc.remove_dup": "remove_dup",
           "qc.sort_coordinate": "sort_coord", "qc.sort_column": "sort_column"}
_HARMONIZE_OPS = {"harmonize.check_ref": "check_ref", "qc.flip_allele_stats": "flip_allele_stats",
                  "harmonize.infer_strand": "infer_strand", "harmonize.assign_rsid": "assign_rsid",
                  "harmonize.rsid_to_chrpos": "rsid_to_chrpos", "harmonize.liftover": "liftover"}


def status_from_steps(steps: List[Dict[str, Any]]) -> Dict[str, Any]:
    """QC and harmonisation status derived from the step records (no second store).

    Returns ``basic_check`` and ``harmonize`` (performed, last_executed, parameters_used of
    the composite ops) and ``qc_and_harmonization_status`` (the same per sub-step), from op
    records and the ``substep`` events of composite ops.
    """
    def entry() -> Dict[str, Any]:
        return {"performed": False, "last_executed": "", "parameters_used": {}}

    view = {"basic_check": entry(), "harmonize": entry(),
            "qc_and_harmonization_status": {"qc": {k: entry() for k in _QC_OPS.values()},
                                            "harmonize": {k: entry() for k in _HARMONIZE_OPS.values()}}}
    qc, harm = view["qc_and_harmonization_status"]["qc"], view["qc_and_harmonization_status"]["harmonize"]

    def done(section: Dict[str, Any], key: str, record: Dict[str, Any], params: Dict[str, Any]) -> None:
        section[key] = {"performed": True, "last_executed": record.get("end", ""), "parameters_used": params}

    for r in steps:
        op, params = r.get("op"), r.get("params", {})
        if op == "qc.basic_check":
            view["basic_check"] = {"performed": True, "last_executed": r.get("end", ""), "parameters_used": params}
        elif op == "harmonize.harmonize":
            view["harmonize"] = {"performed": True, "last_executed": r.get("end", ""), "parameters_used": params}
        if op in _QC_OPS:
            done(qc, _QC_OPS[op], r, params)
        if op in _HARMONIZE_OPS:
            done(harm, _HARMONIZE_OPS[op], r, params)
        for event in r.get("events", []):
            if event.get("kind") == "substep" and event.get("ran"):
                section = qc if event.get("name") in qc else harm if event.get("name") in harm else None
                if section is not None:
                    done(section, event["name"], r, {})
    return view


def _check_sumstats_qc_status(self: 'Sumstats') -> Dict[str, Any]:
    """QC and harmonisation status of the sumstats, derived from its step records.

Returns
-------
dict
    ``basic_check``, ``harmonize`` and ``qc_and_harmonization_status`` (see :func:`status_from_steps`).
"""
    return status_from_steps((self.meta.get("gwaslab") or {}).get("steps") or [])


def _update_meta(meta: Dict[str, Any], sumstats: pd.DataFrame, object: str = "Sumstats", *, log: Log, verbose: bool = True) -> Dict[str, Any]:
    """Update Sumstats Object meta info based on the statistics of the current sumstats.
    Including information on variants, samples.
"""
    meta["gwaslab"]["variants"]["variant_number"] = len(sumstats)
    
    if "CHR" in sumstats.columns:
        meta["gwaslab"]["variants"]["number_of_chromosomes"] = len(sumstats["CHR"].unique())
    
    if  meta["gwaslab"]["gwaslab_object"]=="gwaslab.Sumstats" and len(sumstats):  # no statistics of no variants
        if "P" in sumstats.columns:
            meta["gwaslab"]["variants"]["min_P"]=np.nanmin(sumstats["P"])
        if "EAF" in sumstats.columns:
            meta["gwaslab"]["variants"]["min_minor_allele_freq"]=min (np.min(sumstats["EAF"]) , 1- np.max(sumstats["EAF"]))
        if "N" in sumstats.columns:
            meta["gwaslab"]["samples"]["sample_size"] = int(sumstats["N"].max())
            meta["gwaslab"]["samples"]["sample_size_median"] = sumstats["N"].median()
            meta["gwaslab"]["samples"]["sample_size_min"] = int(sumstats["N"].min())
    
    if  meta["gwaslab"]["gwaslab_object"]=="gwaslab.SumstatsMulti":   
        nstudy = meta["gwaslab"]['number_of_studies']
        for i in range(nstudy):
            i_form_1 = i + 1
            meta["gwaslab"]["variants"][i_form_1]=dict()
            meta["gwaslab"]["samples"][i_form_1] =dict()

            if "P_{}".format(i_form_1) in sumstats.columns:
                p = "P_{}".format(i_form_1)
                
                meta["gwaslab"]["variants"][i_form_1]["min_P"]= np.nanmin(sumstats[p])
            if "N_{}".format(i_form_1) in sumstats.columns:
                n = "N_{}".format(i_form_1)
                meta["gwaslab"]["samples"][i_form_1]["sample_size"] = int(sumstats[n].max())
                meta["gwaslab"]["samples"][i_form_1]["sample_size_median"] = sumstats[n].median()
                meta["gwaslab"]["samples"][i_form_1]["sample_size_min"] = int(sumstats[n].min())
            if "EAF_{}".format(i_form_1) in sumstats.columns:
                eaf="EAF_{}".format(i_form_1)
                meta["gwaslab"]["variants"][i_form_1]["min_minor_allele_freq"]=min (np.min(sumstats[eaf]) , 1- np.max(sumstats[eaf]))

    if meta["gwaslab"]["genome_build"] == "99" and "CHR" in sumstats.columns and "POS" in sumstats.columns:
        inferred, confidence, _, _ = match_build_from_hapmap3(
            sumstats, log=log
        )
        if inferred not in ("Unknown", "99"):
            species = meta["gwaslab"].get("species", "homo sapiens")
            meta["gwaslab"]["genome_build"] = inferred
            meta["genome_assembly"] = _build_to_assembly(species, inferred)
            meta["gwaslab"]["genome_build_confidence"] = confidence
            meta["gwaslab"]["genome_build_source"] = "update_meta"
    
    meta["date_last_modified"] = str(time.strftime('%Y/%m/%d'))
    
    return meta


def _validate_meta(self: 'Sumstats') -> Dict[str, Any]:
    """Validate internal metadata consistency (build fields, QC flags).

Returns
-------
dict
    Structured report with keys ``valid`` (bool), ``issues`` (list), ``build`` (dict).
"""
    from gwaslab_agent.schema.build import _build_to_assembly

    issues: list = []
    gwaslab_meta = self.meta.get("gwaslab", {})
    build_code = getattr(self, "_build", gwaslab_meta.get("genome_build", "99"))
    meta_build = gwaslab_meta.get("genome_build", "99")
    assembly = self.meta.get("genome_assembly", "Unknown")
    species = gwaslab_meta.get("species", "homo sapiens")
    expected_assembly = _build_to_assembly(species, meta_build)

    if str(build_code) != str(meta_build):
        issues.append(
            f"Build mismatch: _build={build_code!r} vs meta genome_build={meta_build!r}"
        )
    if assembly != expected_assembly and not (assembly == "Unknown" and meta_build == "99"):
        issues.append(
            f"genome_assembly={assembly!r} does not match expected {expected_assembly!r} for build {meta_build}"
        )

    status = status_from_steps(gwaslab_meta.get("steps") or [])
    basic = status["basic_check"]
    qc_steps = status["qc_and_harmonization_status"]["qc"]
    if basic.get("performed") and qc_steps:
        any_qc = any(step.get("performed") for step in qc_steps.values())
        if not any_qc:
            issues.append("basic_check.performed=True but no QC sub-steps are marked performed")

    confidence = gwaslab_meta.get("genome_build_confidence", "unknown")
    source = gwaslab_meta.get("genome_build_source", "Unknown")

    return {
        "valid": len(issues) == 0,
        "issues": issues,
        "build": {
            "code": meta_build,
            "assembly": assembly,
            "confidence": confidence,
            "source": source,
        },
    }


def _sync_build(
    sumstats_obj: 'Sumstats',
    build: Union[str, int],
    *,
    update_status: bool = True,
    source: str = "manual",
    confidence: Optional[str] = None,
    log: Log,
    verbose: bool = False,
) -> str:
    """Synchronize the build across ``_build``, meta, SSF genome_assembly, STATUS and the mapper.

Parameters
----------
sumstats_obj : Sumstats
    Target object whose build fields are updated in place.
build : str or int
    Raw or normalized build identifier.
update_status : bool, default True
    If True and a STATUS column exists, write the build into its ``build`` field.
source : str, default "manual"
    Provenance label stored in meta (e.g. manual, infer, load).
confidence : str or None
    Optional confidence level (high, low, unknown) for inferred builds.
log : Log
    Logger passed to build normalisation.
verbose : bool
    Write progress to the log.

Returns
-------
str
    Normalized two-digit build code ("99" when unknown).
"""
    from gwaslab_agent.qc.build import set_build
    from gwaslab_agent.schema.build import _process_build

    if "gwaslab" not in sumstats_obj.meta:
        sumstats_obj.meta["gwaslab"] = {}
    species = sumstats_obj.meta.get("gwaslab", {}).get("species", "homo sapiens")
    processed_build = _process_build(build, log=log, species=species)

    if update_status and getattr(sumstats_obj, "data", None) is not None:
        with log.muted():
            sumstats_obj.data = set_build(sumstats_obj.data, build=processed_build, species=species, log=log)

    sumstats_obj._build = processed_build
    sumstats_obj.meta["gwaslab"]["genome_build"] = processed_build
    sumstats_obj.meta["genome_assembly"] = _build_to_assembly(species, processed_build)
    sumstats_obj.meta["gwaslab"]["genome_build_source"] = source
    if confidence is not None:
        sumstats_obj.meta["gwaslab"]["genome_build_confidence"] = confidence
    elif processed_build == "99":
        sumstats_obj.meta["gwaslab"]["genome_build_confidence"] = "unknown"

    if getattr(sumstats_obj, "mapper", None) is not None:
        sumstats_obj.mapper.build = processed_build
        sumstats_obj.mapper._build_nc_mappings()

    return processed_build


def _check_build(sumstats_obj: 'Sumstats', *, log: Log) -> None:
    """Make ``meta.genome_build`` agree with the build the STATUS rows name.

    One build in the rows that differs from the meta: warn and take the rows' build (meta,
    ``_build``, mapper). Rows naming several builds: warn and leave the meta.
    """
    from gwaslab_agent.schema.status import build_summary

    data = getattr(sumstats_obj, "data", None)
    if data is None or "STATUS" not in data.columns:
        return
    rows = build_summary(data["STATUS"])
    meta_build = str(sumstats_obj.meta.get("gwaslab", {}).get("genome_build", "99"))
    if rows is None or rows == meta_build:
        return
    if rows == "mixed":
        log.warning(f"STATUS rows name more than one genome build; meta genome_build stays {meta_build}.")
        return
    log.warning(f"meta genome_build is {meta_build} but the STATUS rows say {rows}; using {rows}.")
    _sync_build(sumstats_obj, rows, update_status=False, source="status", log=log)
