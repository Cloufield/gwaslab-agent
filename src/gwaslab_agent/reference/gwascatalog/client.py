"""GWAS Catalog REST API v2 Client

This module provides a comprehensive interface to interact with the GWAS Catalog REST API v2.
It supports querying studies, associations, variants, traits, genes, and other entities.

API Documentation: https://www.ebi.ac.uk/gwas/rest/api/v2/docs/reference
Based on sample notebook examples from the GWAS Catalog API documentation.
"""

import os
import re
import tempfile
import hashlib
import numpy as np
import pandas as pd
import json
import time
from contextlib import suppress
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from urllib.parse import quote, urlsplit
from typing import Optional, Dict, List, Any, Union
from gwaslab_agent.common.download import NetworkError, http_get, http_session
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.chromosomes import get_chr_to_number

_CATALOG_KWARGS_RESERVED = frozenset({"page", "efo_id", "efo_trait", "rs_id", "show_child_trait", "show_child_traits"})
_TRAIT_ID = re.compile(r"[A-Z][A-Z0-9]*_[A-Z0-9]*[0-9]")
_TRANSIENT_STATUS = {408, 429, 500, 502, 503, 504}
_PVALUE_COLUMNS = ("p_value", "pvalue", "p")
_KNOWN_COLUMNS = ["SNPID", "CHR", "POS", "P", "BETA", "SE", "OR", "TRAIT",
                  "REPORT_GENENAME", "PUBMEDID", "AUTHOR", "STUDY", "CATALOG_EA",
                  "OR_TEXT", "OR_PER_COPY_NUM", "CI_LOWER", "CI_UPPER", "CI_TEXT", "RAF_TEXT"]


def _retry_delay(retry_after: str, attempt: int) -> float:
    if retry_after.isdecimal():
        return float(retry_after)
    if retry_after:
        try:
            when = parsedate_to_datetime(retry_after)
            return max(0.0, (when - datetime.now(timezone.utc)).total_seconds())
        except (TypeError, ValueError, OverflowError):
            pass
    return float(2 ** attempt)


def _first_value(row: pd.Series, *columns: str) -> Any:
    for column in columns:
        value = row.get(column)
        if isinstance(value, (list, tuple, np.ndarray)):
            if len(value):
                return value
        elif pd.notna(value) and value != "":
            return value
    return None


def _joined_value(row: pd.Series, *columns: str) -> Optional[str]:
    value = _first_value(row, *columns)
    if isinstance(value, (list, tuple, np.ndarray)):
        return ", ".join(map(str, value))
    return str(value) if value is not None else None



def _merge_catalog_query_params(
    size: int = 200,
    sort: Optional[str] = None,
    direction: Optional[str] = None,
    catalog_kwargs: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Merge explicit pagination/sort args with optional extra API query params."""
    extra = dict(catalog_kwargs or {})
    reserved = _CATALOG_KWARGS_RESERVED & extra.keys()
    if reserved:
        raise ValueError(
            "catalog_kwargs must not include reserved keys for bulk trait download: "
            + ", ".join(sorted(reserved))
        )
    merged = {**extra, "size": size}
    if sort is not None:
        merged["sort"] = sort
        if direction is not None:
            merged["direction"] = direction
    return merged


def _v2_cache_path(
    cache_dir: str,
    efo: str,
    sig_level: float,
    show_child_traits: bool,
    size: int = 200,
    sort: Optional[str] = None,
    direction: Optional[str] = None,
    catalog_kwargs: Optional[Dict[str, Any]] = None,
) -> str:
    """Path for API v2 known-variants cache file, consistent with legacy JSON naming.
"""
    datestring = datetime.now().strftime("%Y%m%d")
    cache_key = json.dumps(
        {
            "version": 3,  # Earlier requests did not apply the v2 child-trait filter.
            "trait": efo,
            "sig_level": sig_level,
            "show_child_traits": show_child_traits,
            "size": size,
            "sort": sort,
            "direction": direction,
            "catalog_kwargs": catalog_kwargs or {},
        },
        sort_keys=True,
        default=str,
    )
    suffix = hashlib.md5(cache_key.encode("utf-8")).hexdigest()[:8]
    trait_filename = re.sub(r"[^A-Za-z0-9_. -]", "_", efo)[:100]
    name = f"GWASCatalog_v2_{trait_filename}_associationsByTraitSummary_text_{datestring}_{suffix}.json"
    return os.path.join(cache_dir, name)


class GWASCatalogClient:
    """Client for interacting with the GWAS Catalog REST API v2.
    
    This class provides methods to query various GWAS Catalog endpoints including
    studies, associations, variants, traits, genes, and more.
    
Attributes
----------
    base_url : str
        Base URL for the GWAS Catalog API
    session : requests.Session
        HTTP session for making requests
    timeout : int
        Request timeout in seconds
    log : Log
        Logging object for tracking operations
        
Examples
--------
    >>> client = GWASCatalogClient()
    >>> studies = client.get_studies(efo_trait="type 2 diabetes mellitus")
    >>> associations = client.get_associations(efo_trait="type 2 diabetes mellitus")
"""
    
    BASE_URL = "https://www.ebi.ac.uk/gwas/rest/api"
    MAX_REQUESTS_PER_SECOND = 15  # API rate limit
    
    def __init__(self, timeout: int = 30, log: Optional[Log] = None, rate_limit_delay: float = 0.067):
        """Initialize the GWAS Catalog API client.
        
Parameters
----------
timeout : int, optional
    Request timeout in seconds (default: 30)
log : Log, optional
    Logging object for tracking operations (default: creates new Log)
rate_limit_delay : float, optional
    Minimum delay between requests in seconds to respect rate limit (default: 0.067, ~15 req/s)
"""
        self.base_url = self.BASE_URL
        self.session = http_session()
        self.timeout = timeout
        self.log = log if log is not None else Log()
        self.rate_limit_delay = rate_limit_delay
        self._last_request_time = 0.0
        
    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        suppress_request_logging: bool = False,
        *,
        required: bool = False,
        allow_not_found: bool = False,
    ) -> Optional[Dict[str, Any]]:
        """Fetch JSON, retrying transient errors when a result is required."""
        full_url = f"{self.base_url}{endpoint}"
        attempts = 3 if required else 1
        for attempt in range(attempts):
            elapsed = time.monotonic() - self._last_request_time
            if self._last_request_time and elapsed < self.rate_limit_delay:
                time.sleep(self.rate_limit_delay - elapsed)
            self._last_request_time = time.monotonic()
            if not suppress_request_logging:
                self.log.write(f"Requesting: {full_url}")
                if params:
                    self.log.write(f"Parameters: {params}")

            retry_after = ""
            try:
                response = http_get(full_url, params=params, timeout=self.timeout, session=self.session, check=False)
            except NetworkError as exc:
                error = exc
                retryable = True
            else:
                status = response.status_code
                if status == 200:
                    if not suppress_request_logging:
                        self.log.write(f"Status code: {status}")
                    try:
                        payload = response.json()
                    except ValueError as exc:
                        if required:
                            raise NetworkError(f"Invalid GWAS Catalog JSON from {full_url}") from exc
                        self.log.warning(f"Invalid GWAS Catalog JSON from {full_url}")
                        return None
                    if isinstance(payload, dict):
                        return payload
                    if required:
                        raise NetworkError(f"Unexpected GWAS Catalog response from {full_url}")
                    return None
                if status == 404 and allow_not_found:
                    return None
                error = NetworkError(f"HTTP {status} from GWAS Catalog: {response.url}")
                retryable = status in _TRANSIENT_STATUS
                retry_after = getattr(response, "headers", {}).get("Retry-After", "").strip()
                if not required:
                    self.log.warning(f"Response: {response.text}")

            self.log.warning(str(error))
            if not required:
                return None
            if not retryable or attempt + 1 == attempts:
                raise error
            backoff = _retry_delay(retry_after, attempt)
            if backoff > 60:
                raise NetworkError(f"{error}. Retry after {backoff:.0f} seconds.") from error
            time.sleep(backoff)
        return None

    def _get_all_pages(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        page_size: int = 200,
        delay: float = 0.5,
    ) -> List[Dict[str, Any]]:
        """Fetch a complete collection or raise when its pages cannot be verified."""
        params = {**(params or {}), "size": page_size}
        all_items = []
        total_pages = None
        total_elements = None
        current_page = 0
        next_endpoint = None

        while total_pages is None or current_page < total_pages:
            page_params = None if next_endpoint else {**params, "page": current_page}
            data = self._make_request(
                next_endpoint or endpoint, page_params,
                suppress_request_logging=current_page > 0, required=True,
            )
            page = data.get("page")
            if not isinstance(page, dict):
                raise NetworkError(f"Missing GWAS Catalog pagination for {endpoint}, page {current_page}")
            pages, count = page.get("totalPages"), page.get("totalElements")
            if (not isinstance(pages, int) or pages < 0
                    or not isinstance(count, int) or count < 0
                    or (pages == 0 and count != 0)
                    or page.get("number", current_page) != current_page):
                raise NetworkError(f"Invalid GWAS Catalog pagination for {endpoint}, page {current_page}")
            if current_page == 0:
                total_pages, total_elements = pages, count
                self.log.write(f"Found {total_elements} total items across {total_pages} pages")
            elif (pages, count) != (total_pages, total_elements):
                raise NetworkError(f"GWAS Catalog result count changed while fetching {endpoint}")

            embedded = data.get("_embedded", {})
            items = next(iter(embedded.values()), []) if isinstance(embedded, dict) else None
            if (not isinstance(items, list) or (not items and total_elements)
                    or any(not isinstance(item, dict) for item in items)):
                raise NetworkError(f"Incomplete GWAS Catalog response for {endpoint}, page {current_page}")
            all_items.extend(items)
            current_page += 1
            next_href = data.get("_links", {}).get("next", {}).get("href")
            next_endpoint = None
            if next_href:
                next_url = urlsplit(next_href)
                expected_url = urlsplit(self.base_url + endpoint)
                if (current_page >= total_pages or not next_url.query
                        or next_url._replace(query="", fragment="") != expected_url):
                    raise NetworkError(f"Invalid GWAS Catalog next link for {endpoint}, page {current_page - 1}")
                next_endpoint = f"{endpoint}?{next_url.query}"
            if current_page == 1:
                self.log.write(f"Page {current_page}/{total_pages} processed. Collected {len(all_items)} items so far.")
            elif current_page % 20 == 0 or current_page == total_pages:
                self.log.write(f"Page {current_page}/{total_pages}... ({len(all_items)} items)")
            if delay > 0:
                time.sleep(delay)

        if len(all_items) != total_elements:
            raise NetworkError(
                f"Incomplete GWAS Catalog result for {endpoint}: expected {total_elements}, got {len(all_items)}"
            )
        if endpoint == "/v2/associations":
            ids = [item["association_id"] for item in all_items if "association_id" in item]
            if len(ids) != len(set(ids)):
                raise NetworkError("GWAS Catalog returned duplicate association IDs across pages")
        self.log.write(f"Retrieved {len(all_items)} total items")
        return all_items

    # ============================================================================
    # Studies Endpoints
    # ============================================================================
    
    def get_studies(
        self,
        accession_id: Optional[str] = None,
        efo_trait: Optional[str] = None,
        disease_trait: Optional[str] = None,
        cohort: Optional[str] = None,
        full_pvalue_set: Optional[bool] = None,
        gxe: Optional[bool] = None,
        show_child_traits: Optional[bool] = None,
        page: Optional[int] = None,
        size: Optional[int] = None,
        get_all: bool = False
    ) -> Union[pd.DataFrame, Dict[str, Any], List[Dict[str, Any]]]:
        """Retrieve GWAS studies from the catalog.
        
Parameters
----------
accession_id : str, optional
    Specific study accession ID (e.g., "GCST000001")
efo_trait : str, optional
    EFO trait name to filter studies
disease_trait : str, optional
    Disease trait name to filter studies
cohort : str, optional
    Cohort name to filter studies (e.g., "UKB")
full_pvalue_set : bool, optional
    Filter for studies with full summary statistics
gxe : bool, optional
    Filter for Gene-by-Environment (GxE) studies
show_child_traits : bool, optional
    If True, include child traits in results (default: True per API).
    If False, only return data annotated directly with the query term.
page : int, optional
    Page number (for pagination)
size : int, optional
    Page size (for pagination)
get_all : bool, optional
    If True, retrieve all pages (default: False)
Returns
-------
        pandas.DataFrame, dict, or list
            Study data as DataFrame (if multiple) or dict/list (if single)
"""
        if accession_id:
            endpoint = f"/v2/studies/{accession_id}"
            response = self._make_request(endpoint)
            return response if response else {}
        else:
            endpoint = "/v2/studies"
            params = {}
            if efo_trait:
                params["efo_trait"] = efo_trait
            if disease_trait:
                params["disease_trait"] = disease_trait
            if cohort:
                params["cohort"] = cohort
            if full_pvalue_set is not None:
                params["full_pvalue_set"] = full_pvalue_set
            if gxe is not None:
                params["gxe"] = gxe
            if show_child_traits is not None:
                params["show_child_trait"] = show_child_traits
                
            if get_all:
                items = self._get_all_pages(endpoint, params=params)
                return self._studies_to_dataframe(items) if items else pd.DataFrame()
            else:
                if page is not None:
                    params["page"] = page
                if size is not None:
                    params["size"] = size
                    
                response = self._make_request(endpoint, params=params)
                if response and '_embedded' in response:
                    items = response['_embedded']['studies']
                    return self._studies_to_dataframe(items) if items else pd.DataFrame()
                return response if response else {}
    
    # ============================================================================
    # Associations Endpoints
    # ============================================================================
    
    def get_associations(
        self,
        efo_trait: Optional[str] = None,
        efo_id: Optional[str] = None,
        rs_id: Optional[str] = None,
        accession_id: Optional[str] = None,
        sort: Optional[str] = None,
        direction: Optional[str] = None,
        show_child_traits: Optional[bool] = None,
        extended_geneset: Optional[bool] = None,
        page: Optional[int] = None,
        size: Optional[int] = None,
        get_all: bool = False,
        extra_params: Optional[Dict[str, Any]] = None,
    ) -> pd.DataFrame:
        """Retrieve GWAS associations from the catalog.
        
Parameters
----------
efo_trait : str, optional
    EFO trait name/description to filter associations (free text)
efo_id : str, optional
    EFO trait identifier to filter associations (e.g. "EFO_0001360")
rs_id : str, optional
    Variant rsID to filter associations (e.g., "rs1050316")
accession_id : str, optional
    Study accession ID to filter associations
sort : str, optional
    Field to sort by (e.g., "p_value", "or_value")
direction : str, optional
    Sort direction: "asc" or "desc"
show_child_traits : bool, optional
    If True, include child traits in results (default: True per API).
    If False, only return data annotated directly with the query term.
extended_geneset : bool, optional
    If True, use extended gene set (all Ensembl/RefSeq genes within 50kb).
    If False, use standard gene set (default: False).
page : int, optional
    Page number (for pagination)
size : int, optional
    Page size (for pagination)
get_all : bool, optional
    If True, retrieve all pages (default: False)
Returns
-------
pandas.DataFrame
    Association records. A successful query with no matches returns an empty table.
    Failed or incomplete requests raise NetworkError.
"""
        endpoint = "/v2/associations"
        params = {}
        
        if efo_trait:
            params["efo_trait"] = efo_trait
        if efo_id:
            params["efo_id"] = efo_id
        if rs_id:
            params["rs_id"] = rs_id
        if accession_id:
            params["accession_id"] = accession_id
        if sort:
            params["sort"] = sort
        if direction:
            params["direction"] = direction
        if extended_geneset is not None:
            params["extended_geneset"] = extended_geneset
        if extra_params:
            for key, val in extra_params.items():
                if val is not None:
                    params["show_child_trait" if key == "show_child_traits" else key] = val
        if show_child_traits is not None:
            params["show_child_trait"] = show_child_traits
            
        if get_all:
            items = self._get_all_pages(endpoint, params=params, page_size=size or 200)
            return self._associations_to_dataframe(items) if items else pd.DataFrame()
        else:
            if page is not None:
                params["page"] = page
            if size is not None:
                params["size"] = size
                
            response = self._make_request(endpoint, params=params, required=True)
            items = response.get("_embedded", {}).get("associations")
            if isinstance(items, list):
                return self._associations_to_dataframe(items)
            if response.get("page", {}).get("totalElements") == 0:
                return pd.DataFrame()
            raise NetworkError("GWAS Catalog association response is missing its records")

    # ============================================================================
    # Variants (SNPs) Endpoints
    # ============================================================================
    
    def get_variants(
        self,
        rs_id: Optional[str] = None,
        mapped_gene: Optional[str] = None,
        extended_geneset: Optional[bool] = None,
        page: Optional[int] = None,
        size: Optional[int] = None,
        get_all: bool = False
    ) -> Union[pd.DataFrame, Dict[str, Any], List[Dict[str, Any]]]:
        """Retrieve genetic variants (SNPs) from the catalog.
        
Parameters
----------
rs_id : str, optional
    Specific variant rsID (e.g., "rs1050316")
mapped_gene : str, optional
    Gene name to filter variants
extended_geneset : bool, optional
    If True, use extended gene set (all Ensembl/RefSeq genes within 50kb).
    If False, use standard gene set (default: False).
page : int, optional
    Page number (for pagination)
size : int, optional
    Page size (for pagination)
get_all : bool, optional
    If True, retrieve all pages (default: False)
Returns
-------
        pandas.DataFrame, dict, or list
            Variant data as DataFrame (if multiple) or dict/list (if single)
"""
        if rs_id:
            endpoint = f"/v2/single-nucleotide-polymorphisms/{rs_id}"
            response = self._make_request(endpoint)
            return response if response else {}
        else:
            endpoint = "/v2/single-nucleotide-polymorphisms"
            params = {}
            if mapped_gene:
                params["mapped_gene"] = mapped_gene
            if extended_geneset is not None:
                params["extended_geneset"] = extended_geneset
                
            if get_all:
                items = self._get_all_pages(endpoint, params=params)
                return self._variants_to_dataframe(items) if items else pd.DataFrame()
            else:
                if page is not None:
                    params["page"] = page
                if size is not None:
                    params["size"] = size
                    
                response = self._make_request(endpoint, params=params)
                if response and '_embedded' in response:
                    items = response['_embedded']['snps']
                    return self._variants_to_dataframe(items) if items else pd.DataFrame()
                return response if response else {}
    
    # ============================================================================
    # EFO Traits Endpoint
    # ============================================================================
    
    def search_traits(
        self,
        query: str,
        page: Optional[int] = None,
        size: Optional[int] = None,
        get_all: bool = False
    ) -> pd.DataFrame:
        """Search for EFO traits by free text query.
        
        This endpoint allows you to search for traits by name. For example, searching
        for "COVID-19" could return "COVID-19", "COVID-19 symptoms measurement",
        "long COVID-19", etc.
        
Parameters
----------
query : str
    Free text search term for trait name
page : int, optional
    Page number (for pagination)
size : int, optional
    Page size (for pagination)
get_all : bool, optional
    If True, retrieve all pages (default: False)
Returns
-------
pandas.DataFrame
    Matching traits with their Catalog ontology identifiers and labels.
            
Examples
--------
        >>> client = GWASCatalogClient()
        >>> traits = client.search_traits("COVID-19")
        >>> traits = client.search_traits("diabetes", get_all=True)
"""
        endpoint = "/v2/efo-traits"
        params = {"efo_trait": query}
        
        if get_all:
            items = self._get_all_pages(endpoint, params=params, page_size=size or 200)
            return self._traits_to_dataframe(items) if items else pd.DataFrame()
        else:
            if page is not None:
                params["page"] = page
            if size is not None:
                params["size"] = size
                
            response = self._make_request(endpoint, params=params, required=True)
            items = response.get("_embedded", {}).get("efo_traits")
            if isinstance(items, list):
                return self._traits_to_dataframe(items)
            if response.get("page", {}).get("totalElements") == 0:
                return pd.DataFrame()
            raise NetworkError("GWAS Catalog trait response is missing its records")

    def get_trait(self, efo_id: str) -> Dict[str, Any]:
        """Get a specific EFO trait by its ID.
        
Parameters
----------
efo_id : str
    EFO trait ID (e.g., "MONDO_0004979", "EFO_0001360")
Returns
-------
        dict
            Trait information dictionary
"""
        endpoint = f"/v2/efo-traits/{quote(efo_id, safe='')}"
        response = self._make_request(endpoint, required=True, allow_not_found=True)
        return response if response else {}
    
    # ============================================================================
    # Helper Methods for Common Queries
    # ============================================================================
    
    def get_all_variants_for_trait(self, trait_name: str) -> set:
        """Fetches all unique variant rsIDs for a given trait by handling API pagination.
        
Parameters
----------
trait_name : str
    The name of the trait to query
Returns
-------
        set
            A set of unique rsID strings associated with the trait
"""
        variants = set()
        self.log.write(f"--- Starting search for '{trait_name}' ---")
        
        associations = self.get_associations(efo_trait=trait_name, get_all=True)
        
        if isinstance(associations, pd.DataFrame):
            if 'snp_effect_allele' in associations.columns:
                for allele_list in associations['snp_effect_allele']:
                    if isinstance(allele_list, list) and len(allele_list) > 0:
                        risk_allele_str = allele_list[0]
                        rs_id = risk_allele_str.split('-')[0]
                        if rs_id.startswith('rs'):
                            variants.add(rs_id)
        elif isinstance(associations, list):
            for association in associations:
                if 'snp_effect_allele' in association and association['snp_effect_allele']:
                    risk_allele_str = association['snp_effect_allele'][0]
                    rs_id = risk_allele_str.split('-')[0]
                    if rs_id.startswith('rs'):
                        variants.add(rs_id)
        
        self.log.write(f"--- Finished fetching for '{trait_name}'. Found {len(variants)} total unique variants. ---")
        return variants
    
    def get_all_associations_for_trait(self, trait_name: str, sort_by_pvalue: bool = True) -> List[Dict[str, Any]]:
        """Fetches all association objects for a given trait by handling API pagination.
        
Parameters
----------
trait_name : str
    The name of the trait to query
sort_by_pvalue : bool, optional
    If True, sort by p-value (default: True)
Returns
-------
        list
            A list of all association dictionaries for the trait
"""
        self.log.write(f"--- Starting search for all associations related to '{trait_name}' ---")
        
        items = self._get_all_pages(
            "/v2/associations",
            params={"efo_trait": trait_name},
            page_size=40,
        )
        if sort_by_pvalue and items:
            items = self._sort_association_items_by_pvalue(items)
        
        self.log.write(f"--- Finished fetching. Found {len(items)} total associations. ---")
        return items
    
    def get_all_genes_for_trait(self, trait_name: str) -> set:
        """Fetches all unique gene names for a given trait.
        
Parameters
----------
trait_name : str
    The name of the trait to query
Returns
-------
        set
            A set of unique gene names associated with the trait
"""
        all_genes = set()
        associations = self.get_associations(efo_trait=trait_name, get_all=True)
        
        if isinstance(associations, pd.DataFrame):
            if 'mapped_genes' in associations.columns:
                for gene_list in associations['mapped_genes']:
                    if isinstance(gene_list, list):
                        for gene_string in gene_list:
                            genes = [gene.strip() for gene in gene_string.split(',') if gene.strip()]
                            all_genes.update(genes)
        elif isinstance(associations, list):
            for association in associations:
                if 'mapped_genes' in association and association['mapped_genes']:
                    for gene_string in association['mapped_genes']:
                        genes = [gene.strip() for gene in gene_string.split(',') if gene.strip()]
                        all_genes.update(genes)
        
        return all_genes
    
    # ============================================================================
    # Data Conversion Helpers
    # ============================================================================
    
    def _studies_to_dataframe(self, studies: List[Dict[str, Any]]) -> pd.DataFrame:
        """Convert studies list to pandas DataFrame.
"""
        if not studies:
            return pd.DataFrame()
        
        # Convert directly to DataFrame - the API returns flat structures
        df = pd.DataFrame(studies)
        return df
    
    def _associations_to_dataframe(self, associations: List[Dict[str, Any]]) -> pd.DataFrame:
        """Convert associations list to pandas DataFrame.
"""
        if not associations:
            return pd.DataFrame()
        
        # Convert directly to DataFrame - the API returns flat structures
        df = pd.DataFrame(associations)
        
        # Parse snp_effect_allele if present
        if 'snp_effect_allele' in df.columns:
            risk_allele_str = df['snp_effect_allele'].str[0].astype('string')
            split_allele = risk_allele_str.str.split('-', n=1, expand=True)
            if len(split_allele.columns) >= 2:
                df['variant_rsID'] = split_allele[0]
                df['risk_allele_base'] = split_allele[1]
        
        return df
    
    def _sort_associations_df_by_pvalue(self, df: pd.DataFrame) -> pd.DataFrame:
        """Sort associations by p-value locally (stable tie-break on association_id).

        Avoids GWAS Catalog API ``sort=p_value`` with pagination, which can drop or
        duplicate associations when many rows share the same p-value.
        """
        if not isinstance(df, pd.DataFrame) or len(df) == 0:
            return df
        pcol = next((c for c in ["p_value", "pvalue", "p"] if c in df.columns), None)
        if pcol is None:
            return df
        out = df.copy()
        out[pcol] = pd.to_numeric(out[pcol], errors="coerce")
        sort_cols = [pcol]
        if "association_id" in out.columns:
            sort_cols.append("association_id")
        return out.sort_values(by=sort_cols, ascending=True, na_position="last").reset_index(drop=True)
    
    def _sort_association_items_by_pvalue(self, items: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """Sort raw association dicts by p-value locally."""
        def _sort_key(item: Dict[str, Any]) -> tuple:
            p = item.get("p_value")
            try:
                pval = float(p) if p is not None else float("inf")
            except (TypeError, ValueError):
                pval = float("inf")
            aid = item.get("association_id")
            try:
                aid_val = int(aid) if aid is not None else 0
            except (TypeError, ValueError):
                aid_val = 0
            return (pval, aid_val)
        
        return sorted(items, key=_sort_key)
    
    def _variants_to_dataframe(self, variants: List[Dict[str, Any]]) -> pd.DataFrame:
        """Convert variants list to pandas DataFrame.
"""
        if not variants:
            return pd.DataFrame()
        
        # Convert directly to DataFrame
        df = pd.DataFrame(variants)
        return df
    
    def _traits_to_dataframe(self, traits: List[Dict[str, Any]]) -> pd.DataFrame:
        """Convert traits list to pandas DataFrame.
"""
        if not traits:
            return pd.DataFrame()
        
        # Convert directly to DataFrame
        df = pd.DataFrame(traits)
        return df
    
    def _extract_chr_pos_from_locations(self, locations: Any) -> tuple:
        """Extract chromosome and position from locations field.
        
Parameters
----------
locations : Any
    Locations value (usually a list like ['12:111803962'] or a string like "12:111803962")
Returns
-------
        tuple
            (chromosome, position) or (None, None) if extraction fails
"""
        if locations is None:
            return None, None
        
        # Convert to string if needed
        location_str = None
        
        # Handle if it's already a string (e.g., "12:111803962")
        if isinstance(locations, str):
            location_str = locations.strip()
        # Handle if it's a list
        elif isinstance(locations, list):
            if len(locations) == 0:
                return None, None
            # Get first element
            first_elem = locations[0]
            if isinstance(first_elem, str):
                location_str = first_elem.strip()
            elif isinstance(first_elem, (int, float)):
                # If it's just a number, we can't extract chr:pos
                return None, None
            else:
                # Try to convert to string
                location_str = str(first_elem).strip()
        # Handle other types - try to convert to string
        else:
            location_str = str(locations).strip()
        
        if not location_str or location_str == 'nan' or location_str.lower() == 'none':
            return None, None
        
        # Parse the location string
        # Format: "12:111803962" or "chr12:111803962" or "12:111803962-111803962" (range)
        # Remove 'chr' prefix if present
        location_str = location_str.replace('chr', '').replace('CHR', '')
        
        # Split by colon
        parts = location_str.split(':')
        if len(parts) >= 2:
            try:
                chr_val = parts[0].strip()
                # Handle position (might be a range like "111803962-111803963")
                pos_str = parts[1].strip()
                if '-' in pos_str:
                    # Take the first position if it's a range
                    pos_str = pos_str.split('-')[0].strip()
                pos_val = int(pos_str)
                
                # Validate chromosome (should be 1-22, X, Y, MT, or similar)
                if chr_val and pos_val > 0:
                    return chr_val, pos_val
            except (ValueError, IndexError):
                pass
        
        return None, None
    
    def _write_v2_cache(self, df: pd.DataFrame, cache_dir: str, path: str) -> None:
        """Publish a complete cache file atomically. Cache errors leave the result usable."""
        temporary_path = None
        try:
            os.makedirs(cache_dir, exist_ok=True)
            records = df.astype(object).where(df.notna(), None).to_dict(orient="records")
            with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=cache_dir, delete=False) as handle:
                temporary_path = handle.name
                json.dump(records, handle, allow_nan=False)
            os.replace(temporary_path, path)
        except (OSError, TypeError, ValueError, OverflowError, RuntimeError) as exc:
            self.log.write(f" -Could not write cache {path}: {exc}")
        finally:
            if temporary_path:
                with suppress(OSError):
                    os.remove(temporary_path)

    def get_known_variants_for_trait(
        self,
        efo: str,
        sig_level: float = 5e-8,
        show_child_traits: bool = True,
        use_cache: bool = True,
        cache_dir: str = "./",
        size: int = 200,
        sort: Optional[str] = None,
        direction: Optional[str] = None,
        catalog_kwargs: Optional[Dict[str, Any]] = None,
    ) -> pd.DataFrame:
        """Retrieve the mappable significant associations for a Catalog trait.

        Identifiers such as MONDO_0005148 are sent as efo_id. Trait names are
        sent as efo_trait. Only complete, successfully parsed results are cached.
        A zero-result query for an unknown trait raises InputError.
        """
        efo = efo.strip()
        if not efo:
            raise InputError("A GWAS Catalog trait ID or name is required")
        params = _merge_catalog_query_params(size, sort, direction, catalog_kwargs)
        api_sort = params.get("sort")
        if api_sort is not None:
            self.log.warning(
                f"GWAS Catalog API sort={api_sort!r} may drop or duplicate associations during pagination. "
                "Omit sort for complete bulk downloads."
            )

        cache_path = _v2_cache_path(
            cache_dir, efo, sig_level, show_child_traits, size=size, sort=api_sort,
            direction=params.get("direction"), catalog_kwargs=catalog_kwargs,
        )
        if use_cache and os.path.isfile(cache_path):
            try:
                with open(cache_path, encoding="utf-8") as handle:
                    records = json.load(handle)
                if isinstance(records, list) and all(isinstance(row, dict) and set(_KNOWN_COLUMNS) <= row.keys()
                                                     for row in records):
                    df = pd.DataFrame.from_records(records, columns=_KNOWN_COLUMNS)
                    self.log.write(f" -Loaded {len(df)} variants from cache: {cache_path}")
                    return df
            except (OSError, ValueError):
                pass

        is_id = _TRAIT_ID.fullmatch(efo.upper()) is not None
        if is_id:
            params["efo_id"] = efo.upper()
        else:
            params["efo_trait"] = efo
        self.log.write(f" -Querying GWAS Catalog API v2 for trait: {efo}...")
        associations = self.get_associations(
            get_all=True, extra_params=params, size=size, show_child_traits=show_child_traits,
        )

        if associations.empty:
            trait_exists = bool(self.get_trait(efo.upper())) if is_id else not self.search_traits(efo, size=1).empty
            if not trait_exists:
                raise InputError(
                    f"GWAS Catalog trait {efo!r} was not found. Search the Catalog for its current trait ID."
                )
            result = pd.DataFrame(columns=_KNOWN_COLUMNS)
        else:
            if api_sort is None:
                associations = self._sort_associations_df_by_pvalue(associations)
            result = self._known_variants(associations, sig_level)

        if use_cache:
            self._write_v2_cache(result, cache_dir, cache_path)
        return result

    def _known_variants(self, associations: pd.DataFrame, sig_level: float) -> pd.DataFrame:
        pcol = next((column for column in _PVALUE_COLUMNS if column in associations), None)
        if pcol is not None:
            pvalues = pd.to_numeric(associations[pcol], errors="coerce")
            if pvalues.isna().all():
                raise NetworkError("GWAS Catalog returned associations without usable P values")
            associations = associations.loc[pvalues.lt(sig_level)].copy()
            associations[pcol] = pvalues.loc[associations.index]
        else:
            self.log.warning(" -No p-value column found, skipping p-value filter")

        records = []
        missing_locations = 0
        chromosomes = get_chr_to_number(max_chr=22)
        for _, row in associations.iterrows():
            location = row.get("locations")
            while isinstance(location, list) and len(location) == 1:
                location = location[0]
            chrom, pos = self._extract_chr_pos_from_locations(location)
            if chrom is None or chrom.upper() not in chromosomes or pos is None:
                missing_locations += 1
                continue

            rsid = _first_value(row, "variant_rsID", "rsid", "rs_id", "snp_id")
            if isinstance(rsid, (list, tuple, np.ndarray)):
                rsid = rsid[0]
            reported_alleles = row.get("snp_effect_allele")
            complex_association = any(pd.api.types.is_bool(row.get(flag)) and row[flag]
                                      for flag in ("multi_snp_haplotype", "snp_interaction"))
            single_effect_allele = (isinstance(reported_alleles, list) and len(reported_alleles) == 1
                                    and not complex_association)
            records.append({
                "SNPID": str(rsid) if rsid is not None else f"{chrom}:{pos}",
                "CHR": chrom,
                "POS": pos,
                "P": row.get(pcol) if pcol else None,
                "BETA": _first_value(row, "beta", "betaNum"),
                "SE": _first_value(row, "standard_error", "se", "standardError"),
                "OR": _first_value(row, "or_value", "or_per_copy_num", "or", "orPerCopyNum"),
                "TRAIT": _joined_value(row, "reported_trait", "trait", "disease_trait"),
                "REPORT_GENENAME": _joined_value(row, "mapped_genes", "gene", "genes", "mappedGenes"),
                "PUBMEDID": _first_value(row, "pubmed_id", "pubmedId"),
                "AUTHOR": _first_value(row, "first_author", "author", "firstAuthor"),
                "STUDY": _first_value(row, "study_accession", "accession_id", "studyAccession"),
                "CATALOG_EA": _first_value(row, "risk_allele_base") if single_effect_allele else None,
                "OR_TEXT": _first_value(row, "or_value", "or", "orPerCopyNum"),
                "OR_PER_COPY_NUM": _first_value(row, "or_per_copy_num"),
                "CI_LOWER": _first_value(row, "ci_lower"),
                "CI_UPPER": _first_value(row, "ci_upper"),
                "CI_TEXT": _first_value(row, "range"),
                "RAF_TEXT": _first_value(row, "risk_frequency"),
            })

        if missing_locations:
            self.log.warning(f" -Skipped {missing_locations} associations without valid CHR/POS")
        if len(associations) and not records:
            raise InputError("GWAS Catalog returned significant associations without usable locations")
        return pd.DataFrame.from_records(records, columns=_KNOWN_COLUMNS)


# ---------------------------------------------------------------------------------------------
# Legacy v1 response reader retained for existing callers.
# ---------------------------------------------------------------------------------------------

V1_URL = "https://www.ebi.ac.uk/gwas/rest/api/efoTraits/"


def _find_v1_cache(efo: str, cache_dir: str, show_child_traits: bool) -> Optional[str]:
    """Cached v1 response for ``efo`` (with the child-trait suffix, else any file naming it)."""
    suffix = "childTrue" if show_child_traits else "childFalse"
    named = []
    for root, _dirs, files in os.walk(cache_dir):
        for file in files:
            if efo in file:
                if suffix in file and "associationsByTraitSummary" in file:
                    return os.path.join(root, file)
                named.append(os.path.join(root, file))
    return named[0] if named else None


def fetch_trait_associations_v1(efo: str, *, show_child_traits: bool = True, use_cache: bool = True,
                                cache_dir: str = "./", timeout: float = 300, log: Log) -> Optional[Dict[str, Any]]:
    """The v1 ``associationByEfoTrait`` response for an EFO trait, from the cache or the API.

    A downloaded response is saved to ``cache_dir`` as
    ``GWASCatalog_<EFO>_associationsByTraitSummary_text_<date>_child<True|False>.json``.

    Returns
    -------
    dict or None
        The decoded JSON; None when the API answers with an error status.

    Raises
    ------
    NetworkError
        The API cannot be reached.
    """
    cache = None
    if use_cache:
        log.write("searching cache in : {}".format(cache_dir))
        cache = _find_v1_cache(efo, cache_dir, show_child_traits)
        if cache is None:
            log.write(" -Cache not found for {}... Downloading from GWASCatalog...".format(efo))
    if cache is not None:
        log.write(" -Loading cache for {}: {} ...".format(efo, cache))
        with open(cache) as f:
            return json.load(f)

    trait_url = V1_URL + efo
    log.write(" -Requesting (GET) trait information through the GWASCatalog API...")
    log.write(" -EFO trait api: " + trait_url)
    response = http_get(trait_url, timeout=timeout, check=False)
    log.write(" -Status code: {}".format(response.status_code))
    if response.status_code != 200:
        log.write(" -Status code is not 200. Access failed. Please check your internet or the GWAS Catalog sever status.")
        log.write(" -Message:{}".format(response.text))
        return None
    trait = response.json()
    log.write(" -Trait Name:", trait["trait"])
    log.write(" -Trait URL:", trait["uri"])

    child = "true" if show_child_traits else "false"
    url = f"{trait_url}/associations?projection=associationByEfoTrait&show_child_traits={child}"
    log.write(" -Requesting (GET) GWAS associations through the GWASCatalog API...")
    log.write(" -associationsByTraitSummary API: " + url)
    log.write(" -Note: this step might take a while...")
    response = http_get(url, timeout=timeout, check=False)
    if response.status_code != 200:
        log.write(" -Status code {}: the requested resource could not be retrieved ...".format(response.status_code))
        return None
    log.write(" -Status code 200 OK: Retrieved data from GWASCatalog successffully ...")
    log.write(" -Loading json ...")
    data = response.json()

    date = datetime.now().strftime("%Y%m%d")
    json_path = os.path.join(cache_dir, "GWASCatalog_{}_associationsByTraitSummary_text_{}_child{}.json".format(
        efo, date, "True" if show_child_traits else "False"))
    try:
        log.write(" -Saving json to: {} ...".format(json_path))
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(data, f, ensure_ascii=False, indent=4)
    except OSError as e:
        log.warning(" -Could not save the cache: {}".format(e))
    return data
