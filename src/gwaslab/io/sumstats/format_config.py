"""L2 io: sumstats format configs (formatbook) and the column mappings and filters built from them."""

import glob
import os
import re
from gwaslab.reference.common_data import get_format_dict
from gwaslab.schema.reserved_headers import _check_overlap_with_reserved_keys


def _load_format_config(*, fmt=None, readargs=None, other=None, log=None, verbose=False, sumstats_path=None):
    """Load format configuration from formatbook if format is specified.
"""
    meta_data = None
    rename_dictionary = {}
    
    if fmt is not None:
        log.write("Start to load format from formatbook....", verbose=verbose)
        meta_data, rename_dictionary = get_format_dict(fmt)
        
        _print_format_info(fmt=fmt, meta_data=meta_data, rename_dictionary=rename_dictionary, 
                         verbose=verbose, log=log)
        
        # Apply format-specific readargs
        if "format_separator" in meta_data:
            if "sep" not in readargs:
                readargs["sep"] = meta_data["format_separator"]
            elif readargs["sep"] != meta_data["format_separator"]:
                log.write('  - format_separator will be changed to: "{}"'.format(readargs["sep"]), verbose=verbose)
        
        if "format_na" in meta_data:
            readargs["na_values"] = meta_data["format_na"]
        
        if "format_other_cols" in meta_data:
            other += meta_data["format_other_cols"]
    
    # When fmt="auto", detect separator from file
    if fmt == "auto" and sumstats_path is not None and isinstance(sumstats_path, str):
        from gwaslab.reference.sumstats_formats import read_header_and_rows
        
        # Handle glob pattern (e.g. trait_*.txt) and "@" pattern for multi-chromosome files
        detection_path = sumstats_path
        if "*" in sumstats_path or "?" in sumstats_path:
            expanded = sorted(glob.glob(sumstats_path))
            if expanded:
                detection_path = expanded[0]
        elif "@" in sumstats_path:
            # Try to find the first matching file
            dirname = os.path.dirname(sumstats_path)
            basename = os.path.basename(sumstats_path)
            pat = basename.replace("@", r"(\w+)")
            if os.path.exists(dirname):
                files = os.listdir(dirname)
                files.sort()
                for file in files:
                    result = re.match(pat, file)
                    if result:
                        detection_path = os.path.join(dirname, file)
                        break
        
        _, _, meta = read_header_and_rows(detection_path)
        detected_sep = meta.get("delimiter", "\t")
        if "sep" not in readargs:
            readargs["sep"] = detected_sep
            log.write('  - Detected separator: "{}"'.format(repr(detected_sep)), verbose=verbose)
    
    if "sep" not in readargs:
        readargs["sep"] = "\t"
    
    return meta_data, rename_dictionary, readargs, other


def _build_column_mappings(*, column_params=None, rename_dictionary=None, usecols=None, dtype_dictionary=None, log=None, verbose=False):
    """Build column mappings from user-specified parameters.
    
    User-specified mappings override formatbook mappings. If a user mapping targets
    a standard name (e.g., "EA"), any existing mappings to that same target are removed
    to prevent duplicate column names.
    
Parameters
----------
column_params : dict
    Dictionary of column parameter names and values (e.g., {'snpid': 'SNP', 'chrom': 'CHR'})
rename_dictionary : dict
    Dictionary to update with column mappings (may contain formatbook mappings)
usecols : list
    List to update with columns to use
dtype_dictionary : dict
    Dictionary to update with dtype specifications
log : Log
    Logging object
verbose : bool
    Verbose flag
"""
    def _remove_conflicting_mappings(target_name, rename_dictionary, usecols):
        """Remove any existing mappings that target the same standard name.
        This ensures user mappings override formatbook mappings.
"""
        # Find all keys that map to the target_name
        conflicting_keys = [k for k, v in rename_dictionary.items() if v == target_name]
        # Remove conflicting mappings
        for key in conflicting_keys:
            del rename_dictionary[key]
            # Also remove from usecols if present
            if key in usecols:
                usecols.remove(key)
    
    # Standard column mappings
    column_mappings = [
        ('snpid', "SNPID", None),
        ('rsid', "rsID", None),
        ('chrom', "CHR", "string"),
        ('pos', "POS", None),
        ('ea', "EA", "string"),
        ('nea', "NEA", "string"),
        ('ref', "REF", "string"),
        ('alt', "ALT", "string"),
        ('maf', "MAF", None),
        ('beta', "BETA", None),
        ('beta_95L', "BETA_95L", None),
        ('beta_95U', "BETA_95U", None),
        ('se', "SE", None),
        ('chisq', "CHISQ", None),
        ('z', "Z", None),
        ('q', "Q", None),
        ('p', "P", None),
        ('t', "T", None),
        ('f', "F", None),
        ('mlog10p', "MLOG10P", None),
        ('test', "TEST", None),
        ('info', "INFO", None),
        ('OR', "OR", None),
        ('OR_95L', "OR_95L", None),
        ('OR_95U', "OR_95U", None),
        ('HR', "HR", None),
        ('HR_95L', "HR_95L", None),
        ('HR_95U', "HR_95U", None),
        ('phet', "P_HET", None),
        ('i2', "I2", None),
        ('snpr2', "SNPR2", None),
        ('dof', "DOF", None),
        ('direction', "DIRECTION", None),
        ('status', "STATUS", "Int64"),
    ]
    
    for param_name, target_name, dtype in column_mappings:
        col_name = column_params.get(param_name)
        if col_name:
            # Remove any existing mappings to the same target (user overrides formatbook)
            _remove_conflicting_mappings(target_name, rename_dictionary, usecols)
            usecols.append(col_name)
            rename_dictionary[col_name] = target_name
            if dtype:
                dtype_dictionary[col_name] = dtype
    
    # Handle EAF/NEAF (special case: neaf can be converted to eaf)
    eaf = column_params.get('eaf')
    neaf = column_params.get('neaf')
    if eaf:
        # Remove any existing mappings to EAF
        _remove_conflicting_mappings("EAF", rename_dictionary, usecols)
        usecols.append(eaf)
        rename_dictionary[eaf] = "EAF"
    elif neaf:
        # Remove any existing mappings to EAF
        _remove_conflicting_mappings("EAF", rename_dictionary, usecols)
        usecols.append(neaf)
        rename_dictionary[neaf] = "EAF"
    
    # Handle numeric columns that can be str or int
    numeric_columns = [
        ('n', "N"),
        ('ncase', "N_CASE"),
        ('ncontrol', "N_CONTROL"),
        ('neff', "N_EFF"),
    ]
    
    for param_name, target_name in numeric_columns:
        col_name = column_params.get(param_name)
        if col_name and isinstance(col_name, str):
            # Remove any existing mappings to the same target
            _remove_conflicting_mappings(target_name, rename_dictionary, usecols)
            usecols.append(col_name)
            rename_dictionary[col_name] = target_name
    
    # Handle other columns
    other = column_params.get('other', [])
    if other:
        overlapped = _check_overlap_with_reserved_keys(other)
        if overlapped:
            log.warning("Columns with headers overlapping with GWASLab reserved keywords:{}".format(overlapped), verbose=verbose)
        usecols.extend(other)
        for col in other:
            rename_dictionary[col] = col


def _apply_column_filters(*, include=None, exclude=None, usecols=None, rename_dictionary=None, log=None, verbose=False):
    """Apply include/exclude filters to column list.
    
    The exclude/include parameters can accept either:
    - Gwaslab standard column names (e.g., "INFO", "BETA", "P")
    - Original column names from the file (e.g., "Rsq", "BETA", "P")
    
Parameters
----------
include : list, optional
    Columns to include. Can be standard names or original column names.
exclude : list, optional
    Columns to exclude. Can be standard names or original column names.
usecols : list
    List of original column names currently selected for loading.
rename_dictionary : dict
    Maps original column names to gwaslab standard names (e.g., {"Rsq": "INFO"}).
log : Log
    Logging object.
verbose : bool
    Verbose flag.
Returns
-------
list
    Filtered list of column names to use.
"""
    # Build mapping from gwaslab standard name to all possible original column names
    # This handles cases where multiple original columns map to the same standard name
    # (e.g., "Rsq", "R2", "r2" all map to "INFO")
    standard_to_original = {}
    for original_col, standard_name in rename_dictionary.items():
        if standard_name not in standard_to_original:
            standard_to_original[standard_name] = []
        standard_to_original[standard_name].append(original_col)
    
    usecols_set = set(usecols)
    
    def _find_matching_columns(column_names):
        """Find all original column names that match the given column names.
        
        For each name in column_names:
        1. If it's a standard name, find all original columns that map to it
        2. If it's an original column name, use it directly
"""
        matching_cols = []
        for col_name in column_names:
            found_any = False
            
            # Check if it's a gwaslab standard name
            if col_name in standard_to_original:
                # Find all original columns that map to this standard name
                for original_col in standard_to_original[col_name]:
                    if original_col in usecols_set:
                        matching_cols.append(original_col)
                        found_any = True
            
            # Also check if it directly matches an original column name
            if not found_any and col_name in usecols_set:
                matching_cols.append(col_name)
        
        # Remove duplicates while preserving order
        seen = set()
        return [col for col in matching_cols if not (col in seen or seen.add(col))]
    
    # Apply include filter: keep only specified columns
    if include:
        included_cols = _find_matching_columns(include)
        log.write(f' -Include columns :{",".join(included_cols)}', verbose=verbose)
        usecols = included_cols
    
    # Apply exclude filter: remove specified columns
    if exclude:
        excluded_cols = _find_matching_columns(exclude)
        log.write(f' -Exclude columns :{",".join(excluded_cols)}', verbose=verbose)
        excluded_set = set(excluded_cols)
        usecols = [col for col in usecols if col not in excluded_set]
    
    return usecols

def _print_format_info(fmt,meta_data, rename_dictionary, verbose, log,output=False, skip_meta_records=None):
    log.write(" -"+fmt+" format meta info:",verbose=verbose)   
    if skip_meta_records is None:
        skip_meta_records =[]
    for key,value in meta_data.items():
        if key in skip_meta_records:
            continue
        if value is None:
            continue
        if type(value) is str:
            if "\n" in value:
                value_first_line=value.split("\n")[0]
                log.write("  -",key," : "+value_first_line.strip()+"...",verbose=verbose)
            elif value==" ":
                log.write('  -',key,' : \\s ',verbose=verbose)     
            elif value=="\t":
                log.write('  -',key,' : \\t',verbose=verbose)    
            else:
                log.write("  -",key," : "+value.strip(),verbose=verbose)  
        elif type(value) is list:
            log.write("  -",key," : "+','.join(value),verbose=verbose)  
        else:
            log.write("  -",key," : ",value,verbose=verbose)  
    keys=[]
    values=[]
    for key,value in rename_dictionary.items():
        keys.append(key)
        values.append(value)
    if fmt!="gwaslab":
        if output == False:
            if fmt!="auto":
                log.write(" -"+fmt+" to gwaslab format dictionary:",verbose=verbose)  
                log.write("  - "+fmt+" keys:",",".join(keys),verbose=verbose) 
                log.write("  - gwaslab values:",",".join(values),verbose=verbose) 
            else:
                log.write("  - Auto-detection mode. Note: auto-detection assumes A1=EA; Alt=EA and Frq=EAF...",verbose=verbose)
                log.write("  - Header conversion source: https://github.com/Cloufield/formatbook/blob/main/formats/auto.json",verbose=verbose)  
        else:
            log.write(" -gwaslab to "+fmt+" format dictionary:",verbose=verbose)  
            keys=[]
            values=[]
            for key,value in rename_dictionary.items():
                keys.append(key)
                values.append(value)
            log.write("  - gwaslab keys:",  ','.join(keys),verbose=verbose) 
            log.write("  - "+fmt+" values:"  , ','.join(values),verbose=verbose)       
