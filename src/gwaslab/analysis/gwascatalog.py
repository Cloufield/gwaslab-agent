"""GWAS Catalog API v1: reported associations for an EFO trait, as a GWASLab DataFrame (requests: ``reference/gwascatalog``)."""
from typing import Any
import pandas as pd
from gwaslab.common.log import Log
from gwaslab.reference.gwascatalog.client import fetch_trait_associations_v1
from gwaslab.io.sumstats.load import _preformat
from gwaslab.qc.fix_chr_pos import fix_chr, fix_pos
from gwaslab.qc.sort import sort_coordinate

GWASCATALOG_COLUMNS = ["SNPID", "CHR", "POS", "REPORT_GENENAME", "CLOSEST_GENENAMES", "FUNCTION_CLASS",
                       "OR", "BETA", "SE", "P", "TRAIT", "STUDY", "PUBMEDID", "AUTHOR"]
GWASCATALOG_OTHER_COLUMNS = ["REPORT_GENENAME", "CLOSEST_GENENAMES", "TRAIT", "STUDY", "PUBMEDID", "AUTHOR"]
VALID_CHROMOSOMES = [str(i) for i in range(1, 26)] + ["x", "X", "y", "Y", "mt", "MT"]


def _get(record: Any, *keys: Any) -> Any:
    """Nested lookup that returns None when any key or index is missing."""
    for key in keys:
        try:
            record = record[key]
        except (KeyError, IndexError, TypeError):
            return None
    return record


def gwascatalog_trait(efo: str,
                      *,
                      source: str = "NCBI",
                      sig_level: float = 5e-8,
                      show_child_traits: bool = True,
                      use_cache: bool = True,
                      cache_dir: str = "./",
                      log: Log,
                      verbose: bool = True) -> pd.DataFrame:
    """Fetch the associations reported in the GWAS Catalog (API v1) for an EFO trait.

Parameters
----------
efo : str
    EFO trait identifier (for example ``EFO_0001360``).
source : str
    Source of the genomic contexts used for gene names (``NCBI`` or ``Ensembl``).
sig_level : float
    Keep associations with P below this level.
show_child_traits : bool
    Include associations of child traits.
use_cache : bool
    Read a cached response from ``cache_dir`` when available.
cache_dir : str
    Directory of the response cache.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Reported associations with GWASLab columns (SNPID, CHR, POS, ...), CHR and POS fixed
    and sorted. Empty when the request fails.
"""
    log.write("Start to retrieve data from GWASCatalog...", verbose=verbose)
    empty = pd.DataFrame(columns=GWASCATALOG_COLUMNS)
    api_response = fetch_trait_associations_v1(efo, show_child_traits=show_child_traits, use_cache=use_cache,
                                               cache_dir=cache_dir, log=log, verbose=verbose)
    if api_response is None:
        return empty

    log.write(" -Parsing json ...", verbose=verbose)
    records=list()
    log.write(" -Number of reported associations for "+ efo +" in GWASCatalog:",len( api_response["_embedded"]["associations"]), verbose=verbose)

    for association in api_response["_embedded"]["associations"]:
        p=float(association["pvalue"])
        if p >= sig_level:
            continue
        function_class = _get(association, "functionalClass")
        eaf = _get(association, "riskFrequency")
        publication = _get(association, "study", "publicationInfo")
        study = _get(publication, "title")
        pubmedid = _get(publication, "pubmedId")
        author = _get(publication, "author", "fullname")
        if study is None or pubmedid is None or author is None:
            study, pubmedid, author = None, None, None
        gene = _get(association, "loci", 0, "authorReportedGenes", 0, "geneName")
        OR = _get(association, "orPerCopyNum")
        beta = _get(association, "betaNum")
        se = _get(association, "standardError")
        if beta is None or se is None:
            beta, se = None, None
        for snp in association["snps"]:
            for location in snp["locations"]:
                if location["chromosomeName"] not in VALID_CHROMOSOMES:
                    continue
                if len(snp["genomicContexts"]) == 0:
                    continue
                closegenes=set()
                ingene=set()
                for context in snp["genomicContexts"]:
                    if context["source"]!=source:
                        continue
                    if context["distance"] in (0, "0"):
                        ingene.add(context["gene"]["geneName"])
                        continue
                    if context["isClosestGene"] is True:
                        closegenes.add(context["gene"]["geneName"])
                autogenes = ",".join(ingene) if len(ingene) > 0 else ",".join(closegenes)
                records.append([snp["rsId"],
                                location["chromosomeName"],
                                location["chromosomePosition"],
                                gene,
                                autogenes,
                                function_class,
                                OR,
                                beta,
                                se,
                                p,
                                association["study"]["diseaseTrait"]["trait"],
                                study,
                                pubmedid,
                                author])
    gwascatalog_lead_snps = pd.DataFrame(records, columns=GWASCATALOG_COLUMNS)
    if len(gwascatalog_lead_snps) == 0:
        log.write("Finished retrieving data from GWASCatalog...", verbose=verbose)
        return gwascatalog_lead_snps
    known_log = Log()
    known = _preformat(sumstats=gwascatalog_lead_snps, fmt="gwaslab", other=GWASCATALOG_OTHER_COLUMNS,
                       study="Study_1", trait="Trait_1", build="99", verbose=False, log=known_log)
    known = fix_pos(known, verbose=False, log=known_log)
    known = fix_chr(known, verbose=False, log=known_log)
    known = sort_coordinate(known, verbose=False, log=known_log)
    log.write("Finished retrieving data from GWASCatalog...", verbose=verbose)
    return known
