"""GWAS Catalog API v1: reported associations for an EFO trait, as a DataFrame."""
from typing import Any, Union
import json
import pandas as pd
from gwaslab.common.log import Log
from gwaslab.io.sumstats.load import _preformat
from gwaslab.qc.fix_chr_pos import fix_chr, fix_pos
from gwaslab.qc.sort import sort_coordinate
from datetime import datetime
import os

GWASCATALOG_COLUMNS = ["SNPID", "CHR", "POS", "REPORT_GENENAME", "CLOSEST_GENENAMES", "FUNCTION_CLASS",
                       "OR", "BETA", "SE", "P", "TRAIT", "STUDY", "PUBMEDID", "AUTHOR"]
GWASCATALOG_OTHER_COLUMNS = ["REPORT_GENENAME", "CLOSEST_GENENAMES", "TRAIT", "STUDY", "PUBMEDID", "AUTHOR"]
VALID_CHROMOSOMES = [str(i) for i in range(1, 26)] + ["x", "X", "y", "Y", "mt", "MT"]


def find_efo_cache(efo: str, path: str) -> Union[str, bool]:
    for root, dirs, files in os.walk(path):
        for file in files:
            if efo in file:
                return os.path.join(root, file)
    return False


def find_efo_cache_with_child(efo: str, path: str, show_child_traits: bool) -> Union[str, bool]:
    """Find cache file for efo and show_child_traits (legacy API).
"""
    suffix = "childTrue" if show_child_traits else "childFalse"
    for root, dirs, files in os.walk(path):
        for file in files:
            if efo in file and suffix in file and "associationsByTraitSummary" in file:
                return os.path.join(root, file)
    return False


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
    import requests
    #https://www.ebi.ac.uk/gwas/rest/docs/api
    log.write("Start to retrieve data from GWASCatalog...", verbose=verbose)
    empty = pd.DataFrame(columns=GWASCATALOG_COLUMNS)
    base_url = "https://www.ebi.ac.uk/gwas/rest/api/efoTraits/"+efo

    if use_cache==True:
        log.write("searching cache in : {}".format(cache_dir))
        cache = find_efo_cache_with_child(efo, cache_dir, show_child_traits)
        if cache is False:
            cache = find_efo_cache(efo, cache_dir)  # backward compat: no suffix
        if cache is False:
            log.write(" -Cache not found for {}... Downloading from GWASCatalog...".format(efo), verbose=verbose)
    else:
        cache = False

    if cache is False:
        log.write(" -Requesting (GET) trait information through the GWASCatalog API...", verbose=verbose)
        log.write(" -EFO trait api: "+ base_url, verbose=verbose)
        text = requests.get(base_url)

        log.write(" -Status code: {}".format(text.status_code), verbose=verbose)
        if text.status_code!=200:
            log.write(" -Status code is not 200. Access failed. Please check your internet or the GWAS Catalog sever status.", verbose=verbose)
            log.write(" -Message:{}".format(text.text), verbose=verbose)
            return empty

        api_response = json.loads(text.text)
        log.write(" -Trait Name:",api_response["trait"], verbose=verbose)
        log.write(" -Trait URL:",api_response["uri"], verbose=verbose)

        child_param = "true" if show_child_traits else "false"
        base_url = "https://www.ebi.ac.uk/gwas/rest/api/efoTraits/"+efo+"/associations?projection=associationByEfoTrait&show_child_traits="+child_param
        log.write(" -Requesting (GET) GWAS associations through the GWASCatalog API...", verbose=verbose)
        log.write(" -associationsByTraitSummary API: "+ base_url, verbose=verbose)
        log.write(" -Note: this step might take a while...", verbose=verbose)

        raw_data = requests.get(base_url)
        if check_request_status_code(raw_data.status_code, log=log, verbose=verbose) is False:
            return empty

        log.write(" -Loading json ...", verbose=verbose)
        api_response = json.loads(raw_data.text)

        datestring = datetime.now().strftime("%Y%m%d")
        child_suffix = "childTrue" if show_child_traits else "childFalse"
        json_path = cache_dir + "GWASCatalog_{}_associationsByTraitSummary_text_{}_{}.json".format(efo, datestring, child_suffix)

        try:
            log.write(" -Saving json to: {} ...".format(json_path), verbose=verbose)
            with open(json_path, 'w', encoding='utf-8') as f:
                json.dump(api_response, f, ensure_ascii=False, indent=4)
        except OSError as e:
            log.warning(" -Could not save the cache: {}".format(e), verbose=verbose)
    else:
        log.write(" -Loading cache for {}: {} ...".format(efo, cache), verbose=verbose)
        with open(cache) as f:
            api_response = json.load(f)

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


###### helper ##################################################################################################
def check_request_status_code(
    request_code: int,
    *,
    log: Log,
    verbose: bool = True,
) -> bool:

    is_proceed=False

    if request_code == 200:
        log.write(" -Status code 200 OK: Retrieved data from GWASCatalog successffully ...", verbose=verbose)
        is_proceed=True
    elif request_code == 404:
        log.write(" -Status code 404 Not Found: The requested resource did not exist ...", verbose=verbose)
    elif request_code == 301:
        log.write(" -Status code 301 Moved Permanently: The requested resource did not exist ...", verbose=verbose)
    elif request_code == 400:
        log.write(" -Status code 400 Bad Request: The requested resource did not exist ...", verbose=verbose)

    return is_proceed
