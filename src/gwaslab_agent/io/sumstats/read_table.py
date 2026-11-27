"""L2 io: read sumstats text files or DataFrames (path patterns with @ for chromosomes, headers, skip rows, read arguments)."""

import pandas as pd
import glob
import os
import re
import gc
from gwaslab_agent.io.sumstats.detect import detect_sumstats_format
from gwaslab_agent.io.formats.tabular import (
    apply_format_comment_readargs,
    format_comment_leading_skip_count,
    build_path_skiprows,
    read_delimited,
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
        patterns = _row_patterns(rename_dictionary, sumstats.columns, chrom_pat=chrom_pat, snpid_pat=snpid_pat, log=log)
        if patterns:
            sumstats = _filter_rows(sumstats, patterns)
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
    vcf_skip = _get_skip_rows(inpath, meta_data)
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
    """Read one file, keeping only rows matching ``chrom_pat`` and ``snpid_pat`` when given.

    Used for a single path and for each file of a ``chr@`` or glob pattern alike, so the row
    filters apply to split files too.
    """
    readargs = {k: v for k, v in readargs.items() if k not in {"usecols", "dtype_dictionary", "chunksize", "iterator"}}
    patterns = _row_patterns(rename_dictionary, usecols, chrom_pat=chrom_pat, snpid_pat=snpid_pat, log=log)
    if not patterns:
        return read_delimited(path, usecols=set(usecols), dtype=dtype_dictionary, **readargs)
    chunks = read_delimited(path, usecols=set(usecols), dtype=dtype_dictionary, iterator=True, chunksize=500000,
                            **readargs)
    parts = [_filter_rows(chunk, patterns) for chunk in chunks]
    filtered = pd.concat(parts) if parts else read_delimited(path, usecols=set(usecols), dtype=dtype_dictionary,
                                                              **readargs)  # header only: no chunks
    log.write(" -Loaded {} variants matching the row patterns".format(len(filtered)))
    return filtered


def _row_patterns(rename_dictionary, usecols, *, chrom_pat, snpid_pat, log):
    """``{input column: regex}`` for ``chrom_pat`` (the CHR column) and ``snpid_pat`` (SNPID)."""
    from gwaslab_agent.common.errors import InputError

    patterns = {}
    for option, pat, target in (("chrom_pat", chrom_pat, "CHR"), ("snpid_pat", snpid_pat, "SNPID")):
        if pat is None:
            continue
        column = next((k for k, v in rename_dictionary.items() if v == target and k in usecols), None)
        if column is None:
            raise InputError(f"{option}={pat!r} needs a {target} column, but no input column maps to {target}; "
                             f"map it with {'chrom' if target == 'CHR' else 'snpid'}=")
        log.write(" -Loading only variants whose {} ({}) matches: {} ...".format(target, column, pat))
        patterns[column] = pat
    return patterns


def _filter_rows(frame, patterns):
    """Rows of ``frame`` whose columns match the regexes from the start of the value (case-insensitive)."""
    keep = pd.Series(True, index=frame.index)
    for column, pat in patterns.items():
        keep &= frame[column].astype("string").str.match(pat, case=False, na=False).astype(bool)
    return frame.loc[keep]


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

def _get_readargs_header(inpath, readargs, meta_data=None):
    if "vcf.gz" in inpath:
        readargs = readargs.copy()
        readargs["sep"] = "\t"
    readargs_prepared = _prepare_path_readargs(readargs, inpath, meta_data)
    readargs_header = readargs_prepared.copy()
    readargs_header["nrows"] = 1
    readargs_header["dtype"] = "string"
    return readargs_header

def _get_skip_rows(inpath, meta_data):
    if (meta_data or {}).get("format_name") == "vcf" or "vcf.gz" in inpath:
        return format_comment_leading_skip_count({"format_comment": "#"}, inpath)
    return 0


def _match_auto_headers(raw_cols, rename_dictionary, log):
    """Extend the ``auto`` mapping in place for headers that differ from a known name only in case.

    A confidence interval written as L95/U95 next to an OR (and no BETA) is the OR's interval.
    """
    lowered = {key.lower(): value for key, value in rename_dictionary.items()}
    taken = {rename_dictionary[c] for c in raw_cols if c in rename_dictionary}
    for col in raw_cols:
        target = lowered.get(str(col).lower())
        if col not in rename_dictionary and target is not None and target not in taken:
            rename_dictionary[col] = target
            taken.add(target)
            log.write(f" -Matched header {col} to {target} ignoring case")
    if "OR" in taken and "BETA" not in taken:
        for col in raw_cols:
            target = {"BETA_95L": "OR_95L", "BETA_95U": "OR_95U"}.get(rename_dictionary.get(col))
            if target and target not in taken:
                rename_dictionary[col] = target
                log.write(f" -Reading {col} as {target}: the file has OR and no BETA")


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
            raw_cols, inpath_chr_list, inpath_chr_num_list = _process_inpath_and_load_header(inpath, meta_data, readargs, log)
        except pd.errors.EmptyDataError as e:
            from gwaslab_agent.common.errors import InputError
            raise InputError(f"{inpath} is empty: no header line to read columns from") from e
        except (FileNotFoundError, IndexError) as first_error:
            log.warning("Loading {} failed...Tesing if compressed/uncompressed...".format(inpath))
            try:
                if inpath[-3:]==".gz":
                    inpath = inpath[:-3]
                    log.write(" -Trying to load {}...".format(inpath))
                    raw_cols, inpath_chr_list, inpath_chr_num_list = _process_inpath_and_load_header(inpath, meta_data, readargs, log)
                else:
                    inpath = inpath+".gz"
                    log.write(" -Trying to load {}...".format(inpath))
                    raw_cols, inpath_chr_list, inpath_chr_num_list = _process_inpath_and_load_header(inpath, meta_data, readargs, log)
            except FileNotFoundError:
                # neither the path nor its .gz twin exists: report the path given
                if isinstance(first_error, FileNotFoundError):
                    from gwaslab_agent.common.errors import InputError
                    message = str(first_error) if "match pattern" in str(first_error) else f"Sumstats file not found: {sumstats}"
                    raise InputError(message) from first_error
                raise first_error
            except (OSError, ValueError, KeyError) as e:
                raise ValueError("Please input a valid path, and make sure the separator is correct and the "
                                 f"columns you specified are in the file ({e}).") from e

        _warn_duplicate_headers(raw_cols, log)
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
        inpath_chr_list = None
        inpath_chr_num_list = None
        ## loading data from dataframe
        raw_cols = sumstats.columns

    if fmt == "auto":
        _match_auto_headers(raw_cols, rename_dictionary, log)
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

    return inpath, inpath_chr_list, inpath_chr_num_list, raw_cols, usecols, dtype_dictionary

def _warn_duplicate_headers(raw_cols, log):
    """Warn for repeated headers: pandas reads the second ``BETA`` as ``BETA.1``, which no format maps."""
    names = set(raw_cols)
    for col in raw_cols:
        match = re.fullmatch(r"(.+)\.(\d+)", str(col))
        if match and match.group(1) in names:
            log.warning(f'Header "{match.group(1)}" appears more than once; the repeated column is read as '
                        f'"{col}" and is not mapped (keep it with other=["{col}"] or fix the header).')


def _process_inpath_and_load_header(inpath, meta_data, readargs, log):
    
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
        row_one = read_delimited(inpath_chr_list[0], **readargs_header)
        raw_cols = row_one.columns
        return raw_cols, inpath_chr_list, inpath_chr_num_list

    # only an @ in the file name is a chromosome placeholder; a directory name may contain @
    if "@" in os.path.basename(inpath):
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
                inpath_chr_list.append(os.path.join(dirname, file))
        
        log.write(" -Chromosomes detected:",",".join(inpath_chr_num_list))
        if not inpath_chr_list:
            raise FileNotFoundError("No files match pattern: {} (@ stands for the chromosome)".format(inpath))
        readargs_header = _get_readargs_header(inpath=inpath_chr_list[0], readargs=readargs, meta_data=meta_data)
        row_one = read_delimited(inpath_chr_list[0],**readargs_header)
        # columns in the sumstats
        raw_cols = row_one.columns
    else:
    ##### loading data from tabular file#################################################
    #if file not found, FileNotFoundError
        readargs_header = _get_readargs_header(inpath=inpath, readargs=readargs, meta_data=meta_data)
        row_one = read_delimited(inpath,**readargs_header)
        raw_cols = row_one.columns

    return raw_cols, inpath_chr_list, inpath_chr_num_list
