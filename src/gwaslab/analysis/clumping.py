from gwaslab.io.formats.tabular import read_delimited, write_delimited
from typing import Optional, Tuple
import numpy as np
import os
import pandas as pd
import tempfile
import shutil
from gwaslab.common.log import Log
from gwaslab.common.process import run_process
from gwaslab.io.formats.plink import _process_plink_input_files
from gwaslab.harmonize.plink_match import _match_sumstats_with_ref_bim
from gwaslab.common.tools import require_tool


def _clump(sumstats: pd.DataFrame, *, out: str = "clumping_plink2", log: Log,
           **kwargs) -> Tuple[pd.DataFrame, pd.DataFrame, str]:
    """LD clumping with PLINK2 (:func:`_clump_one`), once per TRAIT when the table has a
    TRAIT column with several values (QTL formats: one row per variant and molecular
    phenotype), so a variant shared by two phenotypes is clumped within each of them.
    The raw PLINK results get the TRAIT of their run.
    """
    if "TRAIT" not in sumstats.columns or sumstats["TRAIT"].nunique(dropna=False) < 2:
        return _clump_one(sumstats, out=out, log=log, **kwargs)
    kept, raw, plink_log = [], [], ""
    for i, (trait, group) in enumerate(sumstats.groupby("TRAIT", sort=False, dropna=False)):
        log.write(f" -Clumping TRAIT {trait} ({len(group)} variants)...")
        group_kept, group_raw, group_log = _clump_one(group, out=f"{out}.trait{i}", log=log, **kwargs)
        kept.append(group_kept)
        raw.append(group_raw.assign(TRAIT=trait) if len(group_raw) else group_raw)
        plink_log += group_log
    kept = [k for k in kept if len(k)]
    raw = [r for r in raw if len(r)]
    return (pd.concat(kept) if kept else pd.DataFrame(), pd.concat(raw, ignore_index=True) if raw else pd.DataFrame(),
            plink_log)

def _clump_one(sumstats: pd.DataFrame,
           *,
           vcf: Optional[str] = None,
           scaled: bool = False,
           out: str = "clumping_plink2",
           p: str = "P",
           mlog10p: str = "MLOG10P",
           overwrite: bool = False,
           bfile: Optional[str] = None,
           pfile: Optional[str] = None,
           threads: int = 1,
           memory: Optional[int] = None,
           clump_p1: float = 5e-8,
           clump_p2: float = 5e-8,
           clump_r2: float = 0.01,
           clump_kb: int = 250,
           delete: bool = True,
           log: Log,
           plink2: str = "plink2") -> Tuple[pd.DataFrame, pd.DataFrame, str]:
    """Perform LD clumping of GWAS summary statistics using PLINK2.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics with SNPID, CHR, POS and P (or MLOG10P); EA and NEA are used for
    matching when present.
vcf : str or None, optional
    Path or prefix to reference VCF or genotype data compatible with PLINK2.
    Used when deriving `--pfile` inputs.
scaled : bool, optional
    If True, clump on `mlog10p` using PLINK2 `--clump-log10`. If False,
    clump on `p`.
out : str, optional
    Prefix of the PLINK2 output files ``{out}.{chr}.clumps``.
p : str, optional
    Column of p-values (``P``; ``P_1`` for a merged pair).
mlog10p : str, optional
    Column of -log10(p) (``MLOG10P``; ``MLOG10P_1`` for a merged pair).
overwrite : bool, optional
    Whether to overwrite any intermediate reference files produced while
    preparing inputs.
bfile : str or None, optional
    Prefix to PLINK binary files (`.bed/.bim/.fam`). May include "@"
    as a chromosome placeholder.
pfile : str or None, optional
    Prefix to PLINK2 files (`.pgen/.pvar/.psam`). May include "@"
    as a chromosome placeholder.
threads : int, optional
    Number of threads to pass to PLINK2 via `--threads`.
memory : int or None, optional
    Memory limit (MB) for PLINK2 via `--memory`.
clump_p1 : float, optional
    Primary p-value threshold (`--clump-p1` or `--clump-log10-p1`).
clump_p2 : float, optional
    Secondary p-value threshold (`--clump-p2` or `--clump-log10-p2`).
clump_r2 : float, optional
    LD threshold (`--clump-r2`).
clump_kb : int, optional
    Window size in kilobases (`--clump-kb`).
delete : bool, optional
    Delete the ``.clumps`` files after reading them.
log : Log
    Logger.
plink2 : str, optional
    Path to PLINK2 binary.
Returns
-------
results_sumstats : pandas.DataFrame
    Subset of input summary statistics for clumped lead variants.
results : pandas.DataFrame
    Concatenated PLINK2 `.clumps` output across processed chromosomes.
plink_log : str
    Combined PLINK2 log output captured during execution.

Workflow
--------
The clumping process follows these steps:
    
1. **Filter significant variants**: Extract variants below the p-value threshold
   (clump_p1 or clump_p2) from the input sumstats.
    
2. **Process reference files**: Convert VCF/BGEN to PLINK format (bfile/pfile) if needed,
   and load BIM/PVAR variant information for matching.
    
3. **Match variants with reference**: Match sumstats variants with reference BIM using
   CHR, POS, and optionally EA/NEA to assign reference SNPIDs. This ensures PLINK
   uses consistent IDs that match the reference panel.
    
4. **Create temporary input files**: For each chromosome, create a temporary SNPIDP file
   containing variant IDs and p-values in a temporary directory.
    
5. **Run PLINK2 clumping**: Execute PLINK2 clumping for each chromosome separately,
   using the reference panel and temporary input files. PLINK2 identifies lead variants
   and their clumped variants based on LD (r²) within the specified window.
    
6. **Process results**: Read and concatenate clumping results from all chromosomes,
   map BIM SNPIDs back to original sumstats SNPIDs, and filter sumstats to include
   only clumped lead variants.
    
7. **Cleanup**: Delete temporary files and, with ``delete``, the clumps output files.

Notes
-----
    - Writes temporary files in a temporary directory, which are automatically removed.
    - Produces per-chromosome output files "{out}.{chr}.clumps", deleted after reading
      when ``delete`` is True.
    - Variant matching uses CHR, POS, EA, NEA to ensure ID consistency between sumstats
      and reference panel, preventing missing matches due to ID mismatches.

Examples
--------
    >>> results_sumstats, results, logstr = _clump_one(
    ...     sumstats,
    ...     bfile="ref/chr@",
    ...     clump_p1=5e-8,
    ...     clump_p2=1e-5,
    ...     clump_r2=0.1,
    ...     clump_kb=250,
    ...     threads=4,
    ...     log=Log(),
    ... )
"""
    out = os.fspath(out)

    log.write(" -Performing clumping...")
    log.write(" -Clumping parameters for PLINK2:")
    log.write("  -clump_p1 : {}...".format(clump_p1))
    log.write("  -clump_p2 : {}...".format(clump_p2))
    log.write("  -clump_kb : {}...".format(clump_kb))
    log.write("  -clump_r2 : {}...".format(clump_r2))
    if scaled == True:
        log.write(" -Clumping will be performed using {}".format(mlog10p))
        clump_log10_p1=-np.log10(clump_p1)
        clump_log10_p2=-np.log10(clump_p2)
        log.write("  -clump_log10_p1 : {}...".format(clump_log10_p1))
        log.write("  -clump_log10_p2 : {}...".format(clump_log10_p2))
        sumstats = sumstats.loc[sumstats[mlog10p]>min(clump_log10_p1,clump_log10_p2),:]
    # extract lead variants
    else:
        log.write(" -Clumping will be performed using {}".format(p))
        sumstats = sumstats.loc[sumstats[p]<max(clump_p1,clump_p2),:]

    if len(sumstats)==0:
        log.write(" -No significant variants after filtering.")
        return pd.DataFrame(), pd.DataFrame(), ""
    
    log.write(" -Significant variants on CHR: ",list(sumstats["CHR"].unique()))
    
    plink_log=""

    # process reference file
    bfile, plink_log, ref_bim,filetype = _process_plink_input_files(chrlist=sumstats["CHR"].unique(), 
                                                       bfile=bfile, 
                                                       pfile=pfile,
                                                       vcf=vcf, 
                                                       threads=threads,
                                                       plink_log=plink_log, 
                                                       log=log,
                                                       load_bim=True,
                                                       overwrite=overwrite)           
    
    # Concatenate all ref_bim dataframes into one for matching
    if len(ref_bim) > 0:
        ref_bim_all = pd.concat(ref_bim, ignore_index=True)
        # Convert CHR_bim to match sumstats CHR type (might be int or category)
        ref_bim_all["CHR_bim"] = ref_bim_all["CHR_bim"].astype("string").astype(int)
        log.write(" -Total variants in reference BIM: {}...".format(len(ref_bim_all)))
    else:
        ref_bim_all = pd.DataFrame()
        log.write(" -Warning: ref_bim is empty. Falling back to SNPID-only matching.")
    
    # Match sumstats with ref_bim using helper function
    # Check if EA and NEA columns exist in sumstats for allele-based matching
    has_allele_info = "EA" in sumstats.columns and "NEA" in sumstats.columns
    n_matched = _match_sumstats_with_ref_bim(sumstats, ref_bim_all, has_allele_info, log)
    
    # Create a temporary directory for all temp files
    temp_dir = tempfile.mkdtemp(prefix="gwaslab_clump_")
    log.write(" -Created temporary directory: {}".format(temp_dir))
    
    ## process sumstats by CHR
    for i in sumstats["CHR"].unique():
        log.write(" -Processing sumstats for CHR {}...".format(i))
        
        if "@" in bfile:
            bfile_to_use = bfile.replace("@",str(i))
        else:
            bfile_to_use = bfile
        
        # checking # variants
        try:
            if filetype=="bfile":
                bim = read_delimited(bfile_to_use + ".bim",usecols=[1],header=None,sep=r"\s+")[1]
            else:
                bim = read_delimited(bfile_to_use + ".pvar",usecols=[2],header=None,comment="#",sep=r"\s+")[2]
            
            snplist = sumstats.loc[sumstats["CHR"]==i,"SNPID"]
            
            # Use SNPID_bim for matching instead of original SNPID
            is_on_both = sumstats.loc[sumstats["CHR"]==i, "SNPID_bim"].isin(bim)

            log.write(" -Variants in reference file: {}...".format(len(bim)))
            log.write(" -Variants in sumstats: {}...".format(len(snplist)))
            log.write(" -Variants available in both reference and sumstats: {}...".format(sum(is_on_both)))

            is_avaialable_variant = (sumstats["CHR"]==i) & (sumstats["SNPID_bim"].isin(bim))

            # Create temp file in temp directory using tempfile
            temp_file = os.path.join(temp_dir, "chr{}.SNPIDP".format(i))
            
            # Use SNPID_bim in the temp file for PLINK clump
            try:
                if scaled == True:
                    write_delimited(sumstats.loc[is_avaialable_variant,["SNPID_bim",mlog10p]].rename(columns={"SNPID_bim":"SNPID"}), temp_file,index=False,sep="\t")
                else:
                    write_delimited(sumstats.loc[is_avaialable_variant,["SNPID_bim",p]].rename(columns={"SNPID_bim":"SNPID"}), temp_file,index=False,sep="\t")
            except OSError as e:
                log.write(" -Error creating temp file for CHR {}: {}".format(i, str(e)))
        except Exception as e:  # noqa: BLE001 — per-chromosome guard: the chromosome is skipped and logged
            log.write(" -Not available for: {}... Error: {}".format(i, str(e)))
        
    # create a empty dataframe for combining results from each CHR 
    results = pd.DataFrame()
    
    # Track clumps files for cleanup after successful reload
    clumps_files = []

    # clumping using plink
    try:
        for i in sumstats["CHR"].unique():
            chrom = i
            # temp file in temp directory
            clump = os.path.join(temp_dir, "chr{}.SNPIDP".format(chrom))
            # output prefix
            out_single_chr= out + ".{}".format(chrom)
            # Track clumps file
            clump_result_file = "{}.clumps".format(out_single_chr)
            clumps_files.append(clump_result_file)
            
            if "@" in bfile:
                bfile_to_use = bfile.replace("@",str(i))
            else:
                bfile_to_use = bfile

            # Check if temp file exists before proceeding
            if not os.path.exists(clump):
                log.write(" -Skipping clumping for CHR {}: temp file not found: {}".format(i, clump))
                continue
            
            log.write(" -Performing clumping for CHR {}...".format(i))
            require_tool(plink2, "PLINK2", log=log)
            if memory is not None:
                memory_flag = "--memory {}".format(memory)
            else:
                memory_flag = ""
            
            if filetype=="bfile":
                file_flag = "--bfile {}".format(bfile_to_use) 
            else:
                file_flag = "--pfile {}".format(bfile_to_use) 
        
            if scaled == True:
                # clumping using LOG10P
                script = """
                {} \
                    {}\
                    --chr {} \
                    --clump {} \
                    --clump-log10 \
                    --clump-field {} \
                    --clump-snp-field SNPID \
                    --clump-log10-p1 {} \
                    --clump-log10-p2 {} \
                    --clump-r2 {} \
                    --clump-kb {} \
                    --threads {} {}\
                    --out {}
                """.format(plink2, file_flag, chrom, clump, mlog10p,clump_log10_p1, clump_log10_p2, clump_r2, clump_kb, threads, memory_flag, out_single_chr)    
            else:
                # clumping using P
                script = """
                {} \
                    {}\
                    --chr {} \
                    --clump {} \
                    --clump-field {} \
                    --clump-snp-field SNPID \
                    --clump-p1 {} \
                    --clump-p2 {} \
                    --clump-r2 {} \
                    --clump-kb {} \
                    --threads {} {}\
                    --out {}
                """.format(plink2,file_flag, chrom, clump, p, clump_p1, clump_p2, clump_r2, clump_kb, threads, memory_flag, out_single_chr)
            
            result = run_process(script)
            plink_log += result.output + "\n"
            if result.ok:
                log.write(" -Saved results for CHR {} to : {}".format(i,"{}.clumps".format(out_single_chr)))
            else:
                log.write(" -Error during clumping for CHR {}: {}".format(i, result.output))
            
            # Try to read clumping results
            try:
                if os.path.exists(clump_result_file):
                    clumped = read_delimited(clump_result_file,sep=r"\s+")
                    results = pd.concat([results,clumped],ignore_index=True)
                else:
                    log.write(" -Clumping result file not found for CHR {}: {}".format(i, clump_result_file))
            except (OSError, ValueError) as e:
                log.write(" -Failed to read clumping results for CHR {}: {}".format(i, str(e)))
            
    finally:
        # Clean up temporary directory
        if os.path.exists(temp_dir):
            try:
                shutil.rmtree(temp_dir)
                log.write(" -Cleaned up temporary directory: {}".format(temp_dir))
            except OSError as e:
                log.write(" -Warning: Could not remove temporary directory {}: {}".format(temp_dir, str(e)))
    
    if results.empty:
        return sumstats.iloc[:0], results, plink_log
    results = results.sort_values(by=["#CHROM","POS"]).rename(columns={"#CHROM":"CHR","ID":"SNPID"})
    
    # Map BIM SNPIDs back to original SNPIDs in results
    # Create a mapping from SNPID_bim to original SNPID
    if "SNPID_bim" in sumstats.columns:
        snpid_mapping = sumstats.set_index("SNPID_bim")["SNPID"].to_dict()
        # Update results SNPID column: if BIM SNPID exists in mapping, use original SNPID
        results["SNPID"] = results["SNPID"].map(snpid_mapping).fillna(results["SNPID"])
        log.write(" -Mapped BIM SNPIDs back to original SNPIDs in clumping results...")
    
    # Filter sumstats using the mapped SNPIDs
    results_sumstats = sumstats.loc[sumstats["SNPID"].isin(results["SNPID"]),:]

    if delete:
        for clumps_file in clumps_files:
            if os.path.exists(clumps_file):
                os.remove(clumps_file)
        
    return results_sumstats, results, plink_log



       
