"""L2 io: read sumstats text files or DataFrames (path patterns with @ for chromosomes, headers, skip rows, read arguments)."""

import pandas as pd
import gzip
import glob
import os
import re
import gc
from gwaslab.reference.sumstats_formats import detect_sumstats_format
from gwaslab.io.formats.tabular import (
    apply_format_comment_readargs,
    build_path_skiprows,
)


def _load_sumstats_data(*, sumstats=None, inpath=None, inpath_chr_list=None, inpath_chr_num_list=None, 
                        usecols=None, dtype_dictionary=None, readargs=None, rename_dictionary=None,
                        meta_data=None, chrom_pat=None, snpid_pat=None, log=None):
    """Load sumstats data from file path or DataFrame.
"""
    if isinstance(sumstats, str):
        return _load_sumstats_from_path(
            inpath=inpath, inpath_chr_list=inpath_chr_list, inpath_chr_num_list=inpath_chr_num_list,
            usecols=usecols, dtype_dictionary=dtype_dictionary, readargs=readargs, rename_dictionary=rename_dictionary,
            meta_data=meta_data, chrom_pat=chrom_pat, snpid_pat=snpid_pat, log=log
        )
    elif isinstance(sumstats, pd.DataFrame):
        return _load_sumstats_from_dataframe(
            sumstats=sumstats, dtype_dictionary=dtype_dictionary, rename_dictionary=rename_dictionary, 
            log=log
        )
    else:
        raise ValueError("Please input a path or a pd.DataFrame, and make sure it contain the columns.")


def _prepare_path_readargs(readargs, inpath, meta_data):
    """Merge vcf.gz / format_comment skip rows and strip erroneous comment='#' .
"""
    readargs_copy = readargs.copy()
    skip = set()
    vcf_skip = _get_skip_rows(inpath)
    if vcf_skip:
        skip.update(range(vcf_skip))
    fc_skip = build_path_skiprows(inpath, meta_data)
    if fc_skip:
        skip.update(fc_skip)
    apply_format_comment_readargs(meta_data, readargs_copy, inpath)
    if skip:
        readargs_copy["skiprows"] = sorted(skip)
    else:
        readargs_copy.pop("skiprows", None)
    return readargs_copy


def _load_sumstats_from_path(*, inpath=None, inpath_chr_list=None, inpath_chr_num_list=None,
                             usecols=None, dtype_dictionary=None, readargs=None, rename_dictionary=None,
                             meta_data=None, chrom_pat=None, snpid_pat=None, log=None):
    """Load sumstats from file path(s).
"""
    if inpath_chr_list:
        # Load multiple files (glob pattern or @ chromosome pattern)
        add_file_column = "*" in inpath or "?" in inpath  # only for glob, not for @
        log.write(" -Initializing gl.Sumstats from {} file(s) :".format(len(inpath_chr_list)) + inpath)
        sumstats_chr_list = []
        for i in inpath_chr_list:
            log.write(" -Loading:" + i)
            sumstats_chr = _read_one_file(i, _prepare_path_readargs(readargs, i, meta_data), usecols=usecols,
                                          dtype_dictionary=dtype_dictionary, rename_dictionary=rename_dictionary,
                                          chrom_pat=chrom_pat, snpid_pat=snpid_pat, log=log)
            if add_file_column:
                sumstats_chr["FILE"] = i
            sumstats_chr_list.append(sumstats_chr)
        log.write(" -Merging sumstats from {} file(s)".format(len(inpath_chr_list)))
        sumstats = pd.concat(sumstats_chr_list, axis=0, ignore_index=True)
        del sumstats_chr_list
        gc.collect()
        return sumstats
    else:
        # Load single file
        readargs_prepared = _prepare_path_readargs(readargs, inpath, meta_data)
        log.write(" -Initializing gl.Sumstats from file :" + inpath)
        return _read_one_file(inpath, readargs_prepared, usecols=usecols, dtype_dictionary=dtype_dictionary,
                              rename_dictionary=rename_dictionary, chrom_pat=chrom_pat, snpid_pat=snpid_pat,
                              log=log)


def _read_one_file(path, readargs, *, usecols, dtype_dictionary, rename_dictionary, chrom_pat, snpid_pat, log):
    """Read one file, keeping only rows matching ``chrom_pat`` or ``snpid_pat`` when given.

    Used for a single path and for each file of a ``chr@`` or glob pattern alike, so the row
    filters apply to split files too (they were ignored there).
    """
    if chrom_pat is not None:
        return _load_single_chr(inpath=path, usecols=usecols, dtype_dictionary=dtype_dictionary, readargs=readargs,
                                rename_dictionary=rename_dictionary, chrom_pat=chrom_pat, log=log)
    if snpid_pat is not None:
        return _load_variants_with_pattern(inpath=path, usecols=usecols, dtype_dictionary=dtype_dictionary,
                                           readargs=readargs, rename_dictionary=rename_dictionary,
                                           snpid_pat=snpid_pat, log=log)
    readargs = {k: v for k, v in readargs.items() if k not in {"usecols", "dtype_dictionary"}}
    return pd.read_table(path, usecols=set(usecols), dtype=dtype_dictionary, **readargs)


def _load_sumstats_from_dataframe(*, sumstats=None, dtype_dictionary=None, rename_dictionary=None, log=None):
    """Load and prepare sumstats from existing DataFrame.
"""
    log.write(" -Initializing gl.Sumstats from pandas DataFrame ...")
    sumstats = sumstats.copy(deep=False)  # new frame object: columns are cast below
    # Cache column set for faster lookups
    sumstats_cols = set(sumstats.columns)
    for key, value in dtype_dictionary.items():
        if key in sumstats_cols:
            astype = value
            if key in rename_dictionary and rename_dictionary[key] == "CHR":
                astype = "Int64"
            try:
                sumstats[key] = sumstats[key].astype(astype)
            except (TypeError, ValueError):
                sumstats[key] = sumstats[key].astype("string")
    return sumstats


#### helper #######################################################################
def _isfile_casesensitive(path):
    if not os.path.isfile(path): 
        return False   # exit early
    directory, filename = os.path.split(path)
    return filename in os.listdir(directory)

def _get_readargs_header(inpath, readargs, meta_data=None):
    if "vcf.gz" in inpath:
        readargs = readargs.copy()
        readargs["sep"] = "\t"
    readargs_prepared = _prepare_path_readargs(readargs, inpath, meta_data)
    readargs_header = readargs_prepared.copy()
    readargs_header["nrows"] = 1
    readargs_header["dtype"] = "string"
    return readargs_header

def _get_skip_rows(inpath):
    if "vcf.gz" in inpath:
        with gzip.open(inpath,'r') as file:      
            skip=0
            for line in file:        
                if line.decode('utf-8').startswith('##'):
                    skip+=1
                else:
                    return skip
    else:
        return 0


def _load_single_chr(*, inpath=None, usecols=None, dtype_dictionary=None, readargs=None, rename_dictionary=None, chrom_pat=None, log=None):
    explicit = {"usecols","dtype_dictionary","chunksize","iterator"}
    readargs = {k: v for k, v in readargs.items() if k not in explicit}
    sumstats_iter = pd.read_table(inpath,
                usecols=set(usecols),
                dtype=dtype_dictionary, 
                iterator=True, 
                chunksize=500000,
                **readargs)
    # get chr 
    for k,v in rename_dictionary.items():
        if v=="CHR":
            if k in usecols:
                log.write(" -Columns used to filter variants: {}".format(k))
                chunk_chrom = k
                break

    log.write(" -Loading only variants on chromosome with pattern : {} ...".format(chrom_pat))
    sumstats_filtered = pd.concat([chunk[chunk[chunk_chrom].str.match(chrom_pat, case=False,na=False) ] for chunk in sumstats_iter])
    log.write(" -Loaded {} variants on chromosome with pattern :{} ...".format(len(sumstats_filtered), chrom_pat))
    return sumstats_filtered

def _load_variants_with_pattern(*, inpath=None, usecols=None, dtype_dictionary=None, readargs=None, rename_dictionary=None, snpid_pat=None, log=None):
    explicit = {"usecols","dtype_dictionary","chunksize","iterator"}
    readargs = {k: v for k, v in readargs.items() if k not in explicit}
    sumstats_iter = pd.read_table(inpath,
                usecols=set(usecols),
                dtype=dtype_dictionary, 
                iterator=True, 
                chunksize=500000,
                **readargs)
    # get chr 
    for k,v in rename_dictionary.items():
        if v=="SNPID":
            if k in usecols:
                log.write(" -Columns used to filter variants: {}".format(k))
                chunk_snpid = k
                break

    log.write(" -Loading only variants with pattern :  {} ...".format(snpid_pat))
    sumstats_filtered = pd.concat([chunk[chunk[chunk_snpid].str.match(snpid_pat, case=False,na=False) ] for chunk in sumstats_iter])
    log.write(" -Loaded {} variants with pattern : {} ...".format(len(sumstats_filtered), snpid_pat))
    return sumstats_filtered


def _check_path_and_header(sumstats=None, 
                          fmt=None, 
                          meta_data=None, 
                          readargs=None, 
                          usecols=None, 
                          dtype_dictionary=None, 
                          rename_dictionary=None, 
                          log=None):
    

    if isinstance(sumstats, str):
        ## loading data from path #################################################
        inpath = sumstats
        
        try:
            format_cols, raw_cols, inpath_chr_list, inpath_chr_num_list = _process_inpath_and_load_header(inpath, fmt, meta_data,  readargs, log)
        
        except (FileNotFoundError, IndexError) as first_error:
            log.warning("Loading {} failed...Tesing if compressed/uncompressed...".format(inpath))
            try:
                if inpath[-3:]==".gz":
                    inpath = inpath[:-3]
                    log.write(" -Trying to load {}...".format(inpath))
                    format_cols, raw_cols, inpath_chr_list, inpath_chr_num_list = _process_inpath_and_load_header(inpath, fmt, meta_data,  readargs, log)
                else:
                    inpath = inpath+".gz"
                    log.write(" -Trying to load {}...".format(inpath))
                    format_cols, raw_cols, inpath_chr_list, inpath_chr_num_list = _process_inpath_and_load_header(inpath, fmt, meta_data,  readargs, log)
            except FileNotFoundError:
                raise first_error  # neither the path nor its .gz twin exists: report the path given
            except (OSError, ValueError, KeyError) as e:
                raise ValueError("Please input a valid path, and make sure the separator is correct and the "
                                 f"columns you specified are in the file ({e}).") from e

        # Always detect format (even when fmt is specified, for validation)
        if inpath is not None:
            try:
                # Use the actual file path that was successfully loaded
                # For multi-chromosome files, use the first file; otherwise use the single file path
                detection_path = inpath_chr_list[0] if (inpath_chr_list and len(inpath_chr_list) > 0) else inpath
                detection_result = detect_sumstats_format(detection_path)
                
                # Show top 3 matching formats in one line
                if "top" in detection_result and len(detection_result["top"]) > 0:
                    top_formats = detection_result["top"][:3]
                    format_list = []
                    for i, (fmt_name, score) in enumerate(top_formats, 1):
                        markers = []
                        if fmt is not None and fmt_name == fmt:
                            markers.append("[SPECIFIED]")
                        if detection_result.get("best_format") == fmt_name:
                            markers.append("[DETECTED]")
                        marker_str = " " + " ".join(markers) if markers else ""
                        format_list.append("{}. {}{} (score: {:.3f})".format(i, fmt_name, marker_str, score))
                    log.write(" -Top 3 inferred source formats:")
                    log.write("   " + " | ".join(format_list))
            except Exception:  # noqa: BLE001 — format detection is advisory and must never interrupt loading
                # Silently fail format detection if it errors (don't interrupt loading)
                pass

        ###################################################################################### 
    elif isinstance(sumstats, pd.DataFrame):
        inpath = None
        format_cols = None
        inpath_chr_list = None
        inpath_chr_num_list = None
        ## loading data from dataframe
        raw_cols = sumstats.columns

    ################################################
    for key,value in rename_dictionary.items():
        # check available keys  key->raw header
        # usecols : a list of raw headers to load from file/DataFrame 
        if key in raw_cols:
            usecols.append(key)
        if value in ["EA","NEA"]:
            dtype_dictionary[key]="category"
        if value in ["STATUS"]:
            dtype_dictionary[key]="string"     
        if value in ["CHR"]:
            dtype_dictionary[key]="string"  

    return inpath, inpath_chr_list, inpath_chr_num_list, format_cols, raw_cols, usecols, dtype_dictionary

def _process_inpath_and_load_header(inpath, fmt, meta_data,  readargs, log):
    
    format_cols = None
    inpath_chr_list = None
    inpath_chr_num_list = None

    # Handle glob pattern (e.g. trait_*.txt) to load multiple files
    if "*" in inpath or "?" in inpath:
        expanded = sorted(glob.glob(inpath))
        if not expanded:
            raise FileNotFoundError("No files match pattern: {}".format(inpath))
        log.write(" -Detected glob pattern: loading {} matching file(s)...".format(len(expanded)))
        inpath_chr_list = expanded
        inpath_chr_num_list = [os.path.basename(p) for p in expanded]
        readargs_header = _get_readargs_header(inpath=inpath_chr_list[0], readargs=readargs, meta_data=meta_data)
        row_one = pd.read_table(inpath_chr_list[0], **readargs_header)
        raw_cols = row_one.columns
        if fmt == "vcf":
            format_cols = list(row_one["FORMAT"].str.split(":"))[0]
            raw_cols = meta_data["format_fixed"] + [raw_cols[9]] + format_cols
        return format_cols, raw_cols, inpath_chr_list, inpath_chr_num_list

    if "@" in inpath:
        log.write(" -Detected @ in path: load sumstats by each chromosome...")
        inpath_chr_list=[]
        inpath_chr_num_list=[]
        
        # the whole file name must match, with @ standing for the chromosome (so chr1.tsv.gz.tbi does not)
        pat = r"(\w+)".join(re.escape(part) for part in os.path.basename(inpath).split("@"))
        dirname = os.path.dirname(inpath)
        files = sorted(os.listdir(dirname or "."))  # a bare file name means the current directory

        for file in files:
            result = re.fullmatch(pat, file)
            if result:
                # get chr
                chr_matched = str(result.group(1))
                inpath_chr_num_list.append(chr_matched)
                inpath_chr_list.append(inpath.replace("@",str(chr_matched))  )
        
        log.write(" -Chromosomes detected:",",".join(inpath_chr_num_list))
        if not inpath_chr_list:
            raise FileNotFoundError("No files match pattern: {} (@ stands for the chromosome)".format(inpath))
        readargs_header = _get_readargs_header(inpath=inpath_chr_list[0], readargs=readargs, meta_data=meta_data)
        row_one = pd.read_table(inpath_chr_list[0],**readargs_header)
        # columns in the sumstats
        raw_cols = row_one.columns
    else:
    ##### loading data from tabular file#################################################
    #if file not found, FileNotFoundError
        readargs_header = _get_readargs_header(inpath=inpath, readargs=readargs, meta_data=meta_data)
        row_one = pd.read_table(inpath,**readargs_header)
        raw_cols = row_one.columns

    if fmt=="vcf":
        # expanded
        format_cols = list(row_one["FORMAT"].str.split(":"))[0]
        # fixed + study1 + expanded
        raw_cols = meta_data["format_fixed"] + [raw_cols[9]] + format_cols

    return format_cols, raw_cols, inpath_chr_list, inpath_chr_num_list
