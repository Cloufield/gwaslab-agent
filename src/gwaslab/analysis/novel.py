"""Known-loci lookup: mark lead variants as novel or known (GWAS Catalog or a user list)."""
from typing import TYPE_CHECKING, Union, Optional, List, Dict, Any
import numpy as np
import pandas as pd
from gwaslab.common.log import Log
from gwaslab.qc.decorators import with_logging
from gwaslab.io.sumstats.load import _preformat
from gwaslab.schema.build import _process_build
from gwaslab.qc.build import _check_build
from gwaslab.qc.fix_sumstats import _fix_chr
from gwaslab.qc.fix_sumstats import _fix_pos
from gwaslab.qc.fix_sumstats import _sort_coordinate
from gwaslab.ops.signals import _get_sig
from gwaslab.extension.gwascatalog.gwascatalog import GWASCatalogClient
from gwaslab.analysis.gwascatalog import gwascatalog_trait

if TYPE_CHECKING:
    from gwaslab.sumstats.sumstats import Sumstats

def _get_known_variants_from_gwascatalog(
    client: Any, 
    efo: str, 
    sig_level: float = 5e-8, 
    show_child_traits: bool = True,
    use_cache: bool = True,
    cache_dir: str = "./",
    verbose: bool = True, 
    log: Log = Log(),
    size: int = 200,
    sort: Optional[str] = None,
    direction: Optional[str] = None,
    catalog_kwargs: Optional[Dict[str, Any]] = None,
) -> pd.DataFrame:
    """Retrieve known variants from GWAS Catalog API v2 for a given EFO trait.
    
    This function delegates to the GWASCatalogClient.get_known_variants_for_trait method,
    which handles all the GWAS Catalog API logic, then processes the results.
    
Parameters
----------
client : GWASCatalogClient
    GWAS Catalog API client instance
efo : str
    EFO trait ID (e.g., "EFO_0001360"), MONDO ID (e.g., "MONDO_0005148"),
    or trait name (e.g., "duodenal ulcer")
sig_level : float
    P-value threshold for filtering associations
show_child_traits : bool
    If True, include child traits in GWAS Catalog results (default: True)
use_cache : bool
    If True, use cache when falling back to legacy GWAS Catalog API (default: True)
cache_dir : str
    Directory for cache files when using legacy API (default: "./")
verbose : bool
    Whether to print log messages
log : Log
    Logging object
Returns
-------
pd.DataFrame
    DataFrame with columns: SNPID, CHR, POS, and other association metadata
"""
    
    # Delegate to the client method which handles all GWAS Catalog API logic
    knownsig = client.get_known_variants_for_trait(
        efo=efo, sig_level=sig_level, show_child_traits=show_child_traits,
        use_cache=use_cache, cache_dir=cache_dir, verbose=verbose,
        size=size, sort=sort, direction=direction, catalog_kwargs=catalog_kwargs,
        legacy_fallback=gwascatalog_trait,
    )
    
    if len(knownsig) == 0:
        return pd.DataFrame()
    
    # Remove duplicates based on CHR:POS
    before_dedup = len(knownsig)
    knownsig = knownsig.drop_duplicates(subset=['CHR', 'POS'], keep='first')
    if before_dedup > len(knownsig):
        log.write(" -Removed {} duplicate variants (kept {} unique)".format(before_dedup - len(knownsig), len(knownsig)), verbose=verbose)
    
    # Load into gwaslab format for consistency with old format and process coordinates
    known_log = Log()
    known_data = _preformat(sumstats=knownsig.copy(), fmt="gwaslab",
                            other=['REPORT_GENENAME', 'TRAIT', 'STUDY', 'PUBMEDID', 'AUTHOR'],
                            study="Study_1", trait="Trait_1", build="99",
                            verbose=False, log=known_log)
    known_data = _fix_pos(known_data, verbose=False, log=known_log)
    known_data = _fix_chr(known_data, verbose=False, log=known_log)
    known_data = _sort_coordinate(known_data, verbose=False, log=known_log)

    log.write(" -Processed {} unique variants from GWAS Catalog".format(len(known_data)), verbose=verbose)

    return known_data

@with_logging(
        start_to_msg="check if lead variants are known",
        finished_msg="checking if lead variants are known",
        start_cols=["CHR","POS"],
        start_function=".get_novel()"
)
def _get_novel(
    insumstats_or_dataframe: Union['Sumstats', pd.DataFrame],
    variant_id: str = "SNPID",
    chrom: str = "CHR",
    pos: str = "POS",
    p: str = "P",
    use_p: bool = False,
    known: Union[bool, pd.DataFrame, str] = False,
    efo: Union[bool, str, List[str]] = False,
    only_novel: bool = False,
    group_key: Optional[str] = None,
    if_get_lead: bool = True,
    windowsizekb_for_novel: int = 1000,
    windowsizekb: int = 500,
    sig_level: float = 5e-8,
    log: Log = Log(),
    xymt: List[str] = ["X","Y","MT"],
    anno: bool = False,
    wc_correction: bool = False,
    use_cache: bool = True,
    cache_dir: str = "./",
    build: str = "19",
    source: str = "ensembl",
    gwascatalog_source: str = "NCBI",
    output_known: bool = False,
    show_child_traits: bool = True,
    size: int = 200,
    sort: Optional[str] = None,
    direction: Optional[str] = None,
    catalog_kwargs: Optional[Dict[str, Any]] = None,
    verbose: bool = True
) -> pd.DataFrame:
    """Identify novel variants by comparing against known variant databases.

    This function determines whether variants in summary statistics are novel by comparing them 
    against known variants from GWAS catalog or user-provided reference data. It handles 
    coordinate conversion, distance calculations, and group-based comparisons.

Parameters
----------
insumstats_or_dataframe : Sumstats or pd.DataFrame
    Sumstats object or DataFrame to process.
known : pd.DataFrame or str, optional
    DataFrame or path to file containing known variants with CHR/POS columns
efo : str or list, optional
    EFO ID(s), MONDO ID(s), or trait name(s) for querying GWAS Catalog. A list
    may mix formats, e.g. efo=['coffee consumption', 'MONDO_0004247', 'EFO_0004330'].
only_novel : bool, default False
    If True, return only novel variants
group_key : str, optional
    Column name for grouping variants (e.g., trait/phenotype ID)
if_get_lead : bool, default True
    If True, first extract lead variants using getsig
windowsizekb : int, default 500
    Window size (kb) for lead variant identification
windowsizekb_for_novel : int, default 1000
    Distance threshold (kb) to define novelty
show_child_traits : bool, default True
    If True, include child traits in GWAS Catalog results when querying by efo
size : int, default 200
    Page size for GWAS Catalog v2 bulk download when using ``efo``
sort : str, optional
    GWAS Catalog API sort field (default ``None``: omit API sort, sort locally by p-value)
direction : str, optional
    Sort direction when ``sort`` is set (``"asc"`` or ``"desc"``)
catalog_kwargs : dict, optional
    Extra GWAS Catalog ``/v2/associations`` query parameters (e.g., ``extended_geneset=True``)
Returns
-------
pandas.DataFrame or tuple
    If only_novel=False and output_known=False: DataFrame with all variants and NOVEL column
    If only_novel=True and output_known=False: DataFrame with only novel variants
    If output_known=True: tuple of (variants DataFrame, known variants DataFrame)
    The returned DataFrame includes a "NOVEL" column indicating novelty status.

Notes
-----
    When build is hg19/GRCh37, coordinates are first lifted over to hg38, then the same
    steps are run. GWAS catalog and novelty checks use hg38; returned coordinates are
    in hg38 in that case.

    GWAS Catalog bulk downloads (``efo=``) default to no API-side sort; associations
    are sorted locally by p-value. Setting ``sort`` forwards it to the API and may
    drop associations on large traits (see ``examples/bug/GWAS_Catalog_sort_pagination_bug_report.md``).

    The function performs multiple steps:
    1. Optional liftover from hg19 to hg38 when build is hg19
    2. Data validation and preprocessing
    3. Retrieval of known variants from GWAS catalog or user input
    4. Coordinate conversion and helper column creation (TCHR+POS)
    5. Distance calculations between variants
    6. Novelty determination based on distance threshold
    7. Grouped comparisons when group_key is provided

    When there are no lead variants to compare (or input is empty), returns early with an
    empty DataFrame (and an empty known-variants frame if ``output_known=True``) without
    querying GWAS Catalog or user reference files.
"""
    import pandas as pd
    # Handle both DataFrame and Sumstats object
    if isinstance(insumstats_or_dataframe, pd.DataFrame):
        insumstats = insumstats_or_dataframe
    else:
        insumstats = insumstats_or_dataframe.data

    if "SNPID" in insumstats.columns:
        variant_id = "SNPID"
    else:
        variant_id = "rsID"

    # When build is hg19, liftover to hg38 first (GWAS catalog and downstream steps use hg38)
    processed_build = _process_build(build, log=log, verbose=False)
    
    if processed_build == "19" and efo != False:
        from gwaslab.harmonize.liftover import _liftover_variant
        log.write(" -Sumstats build is hg19; lifting over to hg38 for GWAS catalog / novelty check...", verbose=verbose)
        insumstats = _liftover_variant(
            insumstats,
            from_build="19",
            to_build="38",
            chrom=chrom,
            pos=pos,
            filter_by_status=False,
            remove=True,
            log=log,
            verbose=verbose,
        )
        build = "38"

    if if_get_lead == True:
        allsig = _get_sig(insumstats_or_dataframe=insumstats,
            variant_id=variant_id,chrom=chrom,pos=pos,p=p,use_p=use_p,windowsizekb=windowsizekb,sig_level=sig_level,log=log,
            xymt=xymt,anno=anno,build=build,wc_correction=wc_correction, source=source,verbose=verbose)
    else:
        allsig = insumstats.copy()

    if len(allsig) == 0:
        log.write(
            " -No variants to compare (no lead SNPs at this threshold, or empty input); "
            "skipping GWAS Catalog / reference lookup and novelty assignment.",
            verbose=verbose,
        )
        out = allsig.copy()
        if "NOVEL" not in out.columns:
            out["NOVEL"] = pd.Series(dtype="boolean", index=out.index)
        if only_novel is True:
            if output_known is True:
                return out, pd.DataFrame()
            return out
        if output_known is True:
            return out, pd.DataFrame()
        return out

    ############################################################################################
    knownsig = pd.DataFrame()
    if efo != False:
        # For GWAS catalog, checking if sumstats build is hg38
        _check_build(target_build="38" ,build=build ,log=log,verbose=verbose)
        
        # Use new GWAS Catalog API v2 client
        client = GWASCatalogClient(verbose=verbose, log=log)
        
        if type(efo) is not list:
            log.write("Start to retrieve data using EFO: {}...".format(efo), verbose=verbose)
            knownsig = _get_known_variants_from_gwascatalog(
                client=client,
                efo=efo,
                sig_level=sig_level,
                show_child_traits=show_child_traits,
                use_cache=use_cache,
                cache_dir=cache_dir,
                verbose=verbose,
                log=log,
                size=size,
                sort=sort,
                direction=direction,
                catalog_kwargs=catalog_kwargs,
            )
        else:            
            knownsig=pd.DataFrame()
            log.write("Start to retrieve data using {} EFOs: {}...".format(len(efo),efo), verbose=verbose)

            for single_efo in efo:
                knownsig_single = _get_known_variants_from_gwascatalog(
                    client=client,
                    efo=single_efo,
                    sig_level=sig_level,
                    show_child_traits=show_child_traits,
                    use_cache=use_cache,
                    cache_dir=cache_dir,
                    verbose=verbose,
                    log=log,
                    size=size,
                    sort=sort,
                    direction=direction,
                    catalog_kwargs=catalog_kwargs,
                )
                if len(knownsig_single) > 0:
                    knownsig_single["EFOID"] = single_efo
                    knownsig = pd.concat([knownsig, knownsig_single],ignore_index=True)
        
        if len(knownsig) > 0:
            knownsig["CHR"] = knownsig["CHR"].astype("Int64")
            knownsig["POS"] = knownsig["POS"].astype("Int64")
            log.write(" -Retrieved {} associations from GWAS catalog.".format(len(knownsig)), verbose=verbose)
        else:
            log.write(" -No associations found in GWAS catalog for the specified EFO trait(s).", verbose=verbose)
    if type(known) is pd.DataFrame:
        knownsig_2 = known.copy()
        knownsig = pd.concat([knownsig, knownsig_2],ignore_index=True)
        knownsig["CHR"] = knownsig["CHR"].astype("Int64")
        knownsig["POS"] = knownsig["POS"].astype("Int64")
        if "SNPID" not in knownsig.columns:
            knownsig["SNPID"] =knownsig["CHR"].astype("string") + ":" + knownsig["POS"].astype("string")
    elif type(known) is str:
        knownsig_2 = pd.read_csv(known,sep=r"\s+",dtype={"CHR":"Int64","POS":"Int64"})
        knownsig = pd.concat([knownsig, knownsig_2],ignore_index=True)
        knownsig["CHR"] = knownsig["CHR"].astype("Int64")
        knownsig["POS"] = knownsig["POS"].astype("Int64")
        if "SNPID" not in knownsig.columns:
            knownsig["SNPID"] =knownsig["CHR"].astype("string") + ":" + knownsig["POS"].astype("string")
    
    if len(knownsig) < 1:
        if efo != False:
            log.write(
                " -No known loci were retrieved from GWAS Catalog; "
                "treating all extracted lead variants as novel.",
                verbose=verbose,
            )
            out = allsig.copy()
            out["NOVEL"] = True
            if only_novel is True:
                if output_known is True:
                    return out, pd.DataFrame()
                return out
            if output_known is True:
                return out, pd.DataFrame()
            return out
        raise ValueError("Please input a dataframe of known loci or valid efo code")
    
    if group_key is not None:
        if (group_key not in allsig.columns) or (group_key not in knownsig.columns):
            raise ValueError("Please check if group_key is in both sumstats and list of known associations.")

    # create helper column TCHR+POS for knownsig and all sig
     ############################################################################################
    maxpos = insumstats[pos].max()
    if pd.isna(maxpos) and len(knownsig) and "POS" in knownsig.columns:
        maxpos = knownsig["POS"].max()
    if pd.isna(maxpos) and pos in allsig.columns:
        maxpos = allsig[pos].max()
    if pd.isna(maxpos):
        maxpos = 250_000_000
        log.write(
            " -Warning: could not infer max POS from sumstats; using 250000000 for TCHR+POS encoding.",
            verbose=verbose,
        )
    big_number = determine_big_number(maxpos)
    knownsig = add_tchr_pos(knownsig, chrom, pos, big_number)
    allsig = add_tchr_pos(allsig, chrom, pos, big_number)
    ############################################################################################   
    #sorting
    allsig = allsig.sort_values(by="TCHR+POS",ignore_index=True)
    knownsig = knownsig.sort_values(by="TCHR+POS",ignore_index=True)
    ############################################################################################
    if group_key is not None:
        number_of_groups_allsig = allsig[group_key].nunique()
        number_of_groups_known = knownsig[group_key].nunique()
        log.write(" -Number of groups in sumstats:{}".format(number_of_groups_allsig), verbose=verbose)
        log.write(" -Number of groups in reference:{}".format(number_of_groups_known), verbose=verbose)

    log.write(" -Reference variants (known loci): {}".format(len(knownsig)), verbose=verbose)
    log.write(
        " -For each lead variant, computing distance to the nearest reference variant...",
        verbose=verbose,
    )

    ############################################################################################
    if group_key is None:
        # get distance
        allsig = determine_distance(allsig, knownsig)
        # get other info 
        allsig = fill_meta_info_for_known(allsig, knownsig)
        ############################################################################################
        # determine if novel
        allsig = determine_novel(allsig, windowsizekb_for_novel)
        # determine location
        allsig = determine_location(allsig)
        # if not on same chromosome, distance set to pd.NA
        allsig = determine_if_same_chromosome(allsig, knownsig, maxpos)
        ############################################################################################
    else:
        #groups1 = set(allsig[group_key].unique())
        #groups2 = set(knownsig[group_key].unique())
        #common_group = groups1.intersection(groups2)
        
        #allsig_no_group = allsig.loc[~allsig[group_key].isin(common_group),:].copy()
        allsig_group = pd.DataFrame()

        for key in allsig[group_key].unique():
            allsig_single_group = allsig.loc[allsig[group_key]==key,:].copy()
            knownsig_single_group = knownsig.loc[knownsig[group_key]==key,:].copy()

            #if len(allsig_single_group) >0 and len(knownsig_single_group) >0:
            allsig_single_group = determine_distance(allsig_single_group, knownsig_single_group)
            # get other info 
            allsig_single_group = fill_meta_info_for_known(allsig_single_group, knownsig_single_group)
            
            # determine if novel
            allsig_single_group = determine_novel(allsig_single_group, windowsizekb_for_novel)
            
            # determine location
            allsig_single_group = determine_location(allsig_single_group)
            
            # if not on same chromosome, distance set to pd.NA
            allsig_single_group = determine_if_same_chromosome(allsig_single_group, knownsig_single_group, maxpos) 
            
            allsig_group = pd.concat([allsig_group, allsig_single_group], ignore_index=True)
        
        allsig = allsig_group
        #pd.concat([allsig_no_group, allsig_group], ignore_index=True)
        
    # drop helper column TCHR+POS
    allsig = allsig.drop(["TCHR+POS"], axis=1)
    
    try:
        allsig = allsig.where(~pd.isna(allsig), pd.NA)
    except:
        pass

    if len(allsig) > 0 and "NOVEL" in allsig.columns:
        log.write(" -Identified ",len(allsig)-sum(allsig["NOVEL"])," known variants in current sumstats...", verbose=verbose)
        log.write(" -Identified ",sum(allsig["NOVEL"])," novel variants in current sumstats...", verbose=verbose)
    
    # how to return
    if only_novel is True:
        if output_known is True:
            if len(allsig) == 0 or "NOVEL" not in allsig.columns:
                return allsig, knownsig
            return allsig.loc[allsig["NOVEL"],:], knownsig
        else:
            if len(allsig) == 0 or "NOVEL" not in allsig.columns:
                return allsig
            return allsig.loc[allsig["NOVEL"],:]
    else:
        if output_known is True:
            return allsig, knownsig
        else:
            return allsig

def determine_big_number(maxpos, big_number = 1000000000):
    if maxpos is None or pd.isna(maxpos):
        return big_number
    maxpos = float(maxpos)
    for i in range(7):
        if maxpos * 10 > big_number:
            big_number = int(big_number * 10)
        else:
            break
    return big_number

def add_tchr_pos(df, chrom, pos, big_number):
    df["TCHR+POS"]=df[chrom]*big_number + df[pos]
    return df

def fill_meta_info_for_known(allsig, knownsig):
    if len(allsig)==0 or len(knownsig)==0: return allsig
    if "SNPID" in knownsig.columns:
        knownids=knownsig["SNPID"].values
    if "PUBMEDID" in knownsig.columns:
        knownpubmedids=knownsig["PUBMEDID"].values
    if "AUTHOR" in knownsig.columns:
        knownauthor=knownsig["AUTHOR"].values
    if "EFOID" in knownsig.columns:
        knownefo=knownsig["EFOID"].values

    if "SNPID" in knownsig.columns:
        allsig["KNOWN_ID"] = allsig["TCHR+POS"].apply(lambda x:knownids[np.argmin(np.abs(knownsig["TCHR+POS"]-x))])    
    if "PUBMEDID" in knownsig.columns:
        allsig["KNOWN_PUBMED_ID"] = allsig["TCHR+POS"].apply(lambda x:knownpubmedids[np.argmin(np.abs(knownsig["TCHR+POS"]-x))])
    if "AUTHOR" in knownsig.columns:
        allsig["KNOWN_AUTHOR"] = allsig["TCHR+POS"].apply(lambda x:knownauthor[np.argmin(np.abs(knownsig["TCHR+POS"]-x))])
    if "EFOID" in knownsig.columns:
        allsig["KNOWN_EFOID"] = allsig["TCHR+POS"].apply(lambda x:knownefo[np.argmin(np.abs(knownsig["TCHR+POS"]-x))])    
    return allsig


def determine_distance(allsig, knownsig):
    if len(allsig)==0: 
        return allsig
    if len(knownsig)==0:
        allsig["DISTANCE_TO_KNOWN"] = pd.NA
        return allsig
    allsig["DISTANCE_TO_KNOWN"] = allsig["TCHR+POS"].apply(lambda x:min(knownsig["TCHR+POS"]-x, key=abs))
    return allsig

def determine_novel(allsig, windowsizekb_for_novel):
    if len(allsig) == 0 or "DISTANCE_TO_KNOWN" not in allsig.columns:
        if len(allsig) == 0 and "NOVEL" not in allsig.columns:
            allsig = allsig.copy()
            allsig["NOVEL"] = pd.Series(dtype="boolean", index=allsig.index)
        return allsig
    allsig["NOVEL"] = allsig["DISTANCE_TO_KNOWN"].abs() > windowsizekb_for_novel*1000
    allsig.loc[allsig["DISTANCE_TO_KNOWN"].isna(), "NOVEL"] = True
    return allsig

def determine_location(allsig):
    if len(allsig) == 0 or "DISTANCE_TO_KNOWN" not in allsig.columns:
        return allsig
    allsig["LOCATION_OF_KNOWN"]="NoReference"
    allsig.loc[ allsig["DISTANCE_TO_KNOWN"]== 0,"LOCATION_OF_KNOWN"] = "Same"
    allsig.loc[ allsig["DISTANCE_TO_KNOWN"] > 0 ,"LOCATION_OF_KNOWN"] = "Upstream"
    allsig.loc[ allsig["DISTANCE_TO_KNOWN"] < 0 ,"LOCATION_OF_KNOWN"] = "Downstream"
    return allsig

def determine_if_same_chromosome(allsig, knownsig, maxpos):
    if len(allsig) == 0 or "DISTANCE_TO_KNOWN" not in allsig.columns:
        return allsig
    if sum(allsig["DISTANCE_TO_KNOWN"].abs() > maxpos)>0:
        not_on_same_chromosome = allsig["DISTANCE_TO_KNOWN"].abs() > maxpos
        allsig.loc[ not_on_same_chromosome ,"DISTANCE_TO_KNOWN"] = pd.NA
        allsig.loc[ not_on_same_chromosome ,"LOCATION_OF_KNOWN"] = "NoneOnThisChr"
        if "SNPID" in knownsig.columns:
            allsig.loc[ not_on_same_chromosome ,"KNOWN_ID"] = pd.NA
        if "PUBMEDID" in knownsig.columns:
            allsig.loc[ not_on_same_chromosome ,"KNOWN_PUBMED_ID"] = pd.NA
        if "AUTHOR" in knownsig.columns:
            allsig.loc[ not_on_same_chromosome ,"KNOWN_AUTHOR"] = pd.NA
        if "EFOID" in knownsig.columns:
            allsig.loc[ not_on_same_chromosome ,"KNOWN_EFOID"] = pd.NA
    return allsig
