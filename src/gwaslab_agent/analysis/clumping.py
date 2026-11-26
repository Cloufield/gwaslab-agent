from gwaslab_agent.io.files import chr_path, has_chr_placeholder
from gwaslab_agent.io.formats.tabular import read_delimited, write_delimited
from typing import Optional, Tuple
import numpy as np
import os
import pandas as pd
import tempfile
import shutil
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import run_process
from gwaslab_agent.io.formats.plink import _process_plink_input_files
from gwaslab_agent.harmonize.plink_match import _match_sumstats_with_ref_bim
from gwaslab_agent.common.tools import require_tool
from gwaslab_agent.common.errors import OpError, UsageError


def _clump(sumstats: pd.DataFrame, *, out: str = "clumping_plink2", log: Log, backend: str = "plink2",
           species: str = "homo sapiens", build: Optional[str] = None,
           **kwargs) -> Tuple[pd.DataFrame, pd.DataFrame, str]:
    """LD clumping once per TRAIT when the table has a
    TRAIT column with several values (QTL formats: one row per variant and molecular
    phenotype), so a variant shared by two phenotypes is clumped within each of them.
    The raw PLINK results get the TRAIT of their run.
    """
    if backend == "native":
        from gwaslab_agent.analysis.clumping_native import clump_native

        options = {key: value for key, value in kwargs.items() if key not in {"delete", "overwrite", "plink2"}}

        def run(group, *, out):
            return clump_native(group, species=species, build=build, log=log, **options)
    elif backend == "plink2":
        def run(group, *, out):
            return _clump_one(group, out=out, log=log, **kwargs)
    else:
        raise UsageError("Clumping backend must be 'plink2' or 'native'")
    if "TRAIT" not in sumstats.columns or sumstats["TRAIT"].nunique(dropna=False) < 2:
        return run(sumstats, out=out)
    kept, raw, plink_log = [], [], ""
    for i, (trait, group) in enumerate(sumstats.groupby("TRAIT", sort=False, dropna=False)):
        log.write(f" -Clumping TRAIT {trait} ({len(group)} variants)...")
        group_kept, group_raw, group_log = run(group, out=f"{out}.trait{i}")
        kept.append(group_kept)
        raw.append(group_raw.assign(TRAIT=trait) if len(group_raw) else group_raw)
        plink_log += group_log
    kept = [k for k in kept if len(k)]
    raw = [r for r in raw if len(r)]
    return (pd.concat(kept) if kept else sumstats.iloc[:0].copy(), pd.concat(raw, ignore_index=True) if raw else pd.DataFrame(),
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
        sumstats = sumstats.loc[sumstats[mlog10p]>=min(clump_log10_p1,clump_log10_p2),:]
    # extract lead variants
    else:
        log.write(" -Clumping will be performed using {}".format(p))
        sumstats = sumstats.loc[sumstats[p]<=max(clump_p1,clump_p2),:]

    if len(sumstats)==0:
        log.write(" -No significant variants after filtering.")
        return sumstats.copy(), pd.DataFrame(), ""
    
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
                                                       overwrite=overwrite, plink2=plink2)
    
    # Concatenate all ref_bim dataframes into one for matching
    if len(ref_bim) > 0:
        ref_bim_all = pd.concat(ref_bim, ignore_index=True)
        log.write(" -Total variants in reference BIM: {}...".format(len(ref_bim_all)))
    else:
        ref_bim_all = pd.DataFrame()
        log.write(" -Warning: ref_bim is empty. Falling back to SNPID-only matching.")
    
    # Match sumstats with ref_bim using helper function
    # Check if EA and NEA columns exist in sumstats for allele-based matching
    has_allele_info = "EA" in sumstats.columns and "NEA" in sumstats.columns
    sumstats, _ = _match_sumstats_with_ref_bim(sumstats, ref_bim_all, has_allele_info, log)
    
    # Create a temporary directory for all temp files
    temp_dir = tempfile.mkdtemp(prefix="gwaslab_clump_")
    log.write(" -Created temporary directory: {}".format(temp_dir))
    
    chromosomes = sumstats["CHR"].unique()
    split_panel = has_chr_placeholder(bfile)
    shards = dict(zip(chromosomes, ref_bim)) if split_panel and len(ref_bim) == len(chromosomes) else {}
    whole_panel = not split_panel and len(ref_bim) == 1
    candidates = sumstats
    if whole_panel:
        candidates = sumstats.loc[sumstats["SNPID_bim"].isin(ref_bim[0]["SNPID"])]

    score_column = mlog10p if scaled else p
    for chrom in chromosomes:
        try:
            rows = candidates.loc[candidates["CHR"] == chrom, ["SNPID_bim", score_column]]
            if not whole_panel:
                if chrom in shards:
                    ids = shards[chrom]["SNPID"]
                else:
                    # A conversion may have returned sidecars for only some chromosomes.
                    prefix = chr_path(bfile, chrom)
                    if filetype == "bfile":
                        ids = read_delimited(prefix + ".bim", usecols=[1], header=None, sep=r"\s+",
                                             converters={1: str})[1]
                    else:
                        ids = read_delimited(prefix + ".pvar", usecols=[2], header=None, comment="#", sep=r"\s+",
                                             converters={2: str})[2]
                rows = rows.loc[rows["SNPID_bim"].isin(ids)]
            log.write(f" -CHR {chrom}: {len(rows)} variants available for clumping.")
            temp_file = os.path.join(temp_dir, f"chr{chrom}.SNPIDP")
            write_delimited(rows.rename(columns={"SNPID_bim": "SNPID"}), temp_file, index=False, sep="\t")
        except Exception as e:  # noqa: BLE001 — per-chromosome guard
            log.write(f" -Not available for CHR {chrom}: {e}")

    clumps_files = [f"{out}.{chrom}.clumps" for chrom in chromosomes]
    try:
        results, plink_log = _run_plink_clumps(
            chromosomes, temp_dir=temp_dir, out=out, bfile=bfile, filetype=filetype, plink2=plink2,
            memory=memory, threads=threads, field=mlog10p if scaled else p, scaled=scaled,
            thresholds=(clump_log10_p1, clump_log10_p2) if scaled else (clump_p1, clump_p2),
            clump_r2=clump_r2, clump_kb=clump_kb, plink_log=plink_log, log=log)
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


_PLINK_CHR_LABELS = {23: "X", 24: "Y", 25: "MT"}


def _plink_chr_label(chrom) -> str:
    """Return the PLINK ``--chr`` label for a GWASLab chromosome code.

    GWASLab numbers X, Y and MT as 23, 24 and 25, but PLINK reads 25 as XY and 26 as MT,
    so the non-autosomal codes are passed by name.
    """
    try:
        return _PLINK_CHR_LABELS.get(int(chrom), str(chrom))
    except (TypeError, ValueError):
        return str(chrom)


def _run_plink_clumps(chromosomes, *, temp_dir, out, bfile, filetype, plink2, memory, threads, field,
                      scaled, thresholds, clump_r2, clump_kb, plink_log, log):
    """Run ``plink2 --clump`` once per chromosome and concatenate the ``.clumps`` tables.

    A chromosome on which PLINK fails is logged as a warning; OpError when every
    chromosome that had input failed.
    """
    results, attempted, failed = [], 0, []
    p_flags = "--clump-log10 --clump-log10-p1 {} --clump-log10-p2 {}" if scaled else "--clump-p1 {} --clump-p2 {}"
    for chrom in chromosomes:
        clump = os.path.join(temp_dir, "chr{}.SNPIDP".format(chrom))
        out_single_chr = "{}.{}".format(out, chrom)
        clump_result_file = "{}.clumps".format(out_single_chr)
        if not os.path.exists(clump):
            log.write(" -Skipping clumping for CHR {}: temp file not found: {}".format(chrom, clump))
            continue
        log.write(" -Performing clumping for CHR {}...".format(chrom))
        require_tool(plink2, "PLINK2", log=log)
        attempted += 1
        file_flag = "--{} {}".format("bfile" if filetype == "bfile" else "pfile", chr_path(bfile, chrom))
        memory_flag = "--memory {}".format(memory) if memory is not None else ""
        script = (f"{plink2} {file_flag} --chr {_plink_chr_label(chrom)} --clump {clump} "
                  f"--clump-field {field} --clump-snp-field SNPID {p_flags.format(*thresholds)} "
                  f"--clump-r2 {clump_r2} --clump-kb {clump_kb} --threads {threads} {memory_flag} "
                  f"--out {out_single_chr}")
        result = run_process(script)
        plink_log += result.output + "\n"
        if result.ok:
            log.write(" -Saved results for CHR {} to : {}".format(chrom, clump_result_file))
        else:
            failed.append(chrom)
            log.warning("PLINK2 clumping failed for CHR {}: {}".format(chrom, result.output.strip()[-500:]))
        try:
            if os.path.exists(clump_result_file):
                results.append(read_delimited(clump_result_file, sep=r"\s+", converters={"ID": str, "SP2": str}))
            elif result.ok:
                log.write(" -Clumping result file not found for CHR {}: {}".format(chrom, clump_result_file))
        except (OSError, ValueError) as e:
            log.write(" -Failed to read clumping results for CHR {}: {}".format(chrom, str(e)))
    if attempted and len(failed) == attempted:
        raise OpError("PLINK2 clumping failed for every chromosome: {}".format(", ".join(map(str, failed))))
    return (pd.concat(results, ignore_index=True) if results else pd.DataFrame()), plink_log
