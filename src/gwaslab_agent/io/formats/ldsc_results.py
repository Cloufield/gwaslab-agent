from typing import List, Optional
import re
import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.compress import open_text

_LDSC_VALUE_RE = re.compile(r'[a-zA-Z\s\d]+:|[-0-9.]+[e]?[-0-9.]+|NA')
_LDSC_VALUE_RE_NO_NA = re.compile(r'[a-zA-Z\s\d]+:|[-0-9.]+[e]?[-0-9.]+')
_SFILE_RE = re.compile(r'--sfile1 (\S+) --sfile2 (\S+)')
_H2_START = re.compile(r'^\s*-?\s*Total (Observed|Liability) scale h2:')
_H2_COLUMNS = ['h2_obs', 'h2_se', 'Lambda_gc', 'Mean_chi2', 'Intercept', 'Intercept_se', "Ratio", "Ratio_se"]
_EST_SE = r'(\S+) \((\S+)\)'


def _h2_fields(lines: List[str]) -> tuple[dict, bool, str]:
    """Fields of one LDSC h2 block, matched by label (not by line position).

    Returns the row (strings; all ``"NA"`` unless the h2, Lambda GC, Mean Chi^2 and Intercept
    lines are all present), whether the block is on the liability scale, and the categories
    (``"NA"`` when absent). A constrained intercept ("Intercept: constrained to 1.0") gives
    that value with ``Intercept_se`` NA; such logs have no Ratio line, so Ratio stays NA.
    """
    row = dict.fromkeys(_H2_COLUMNS, "NA")
    found, liab, categories = {}, False, "NA"
    for raw in lines:
        text = raw.strip().lstrip("-").strip()
        if m := re.match(r'Total (Observed|Liability) scale h2: ' + _EST_SE, text):
            liab = m.group(1) == "Liability"
            found["h2"] = (m.group(2), m.group(3))
        elif text.startswith("Categories:"):
            categories = text.split(":", 1)[1].strip()
        elif m := re.match(r'Lambda GC: (\S+)', text):
            found["Lambda_gc"] = m.group(1)
        elif m := re.match(r'Mean Chi\^2: (\S+)', text):
            found["Mean_chi2"] = m.group(1)
        elif m := re.match(r'Intercept: constrained to (\S+)', text):
            found["Intercept"] = (m.group(1), "NA")
        elif m := re.match(r'Intercept: ' + _EST_SE, text):
            found["Intercept"] = (m.group(1), m.group(2))
        elif text.startswith("Ratio"):
            if "NA" in text:
                found["Ratio"] = ("NA", "NA")
            elif "<" in text:
                found["Ratio"] = ("Ratio < 0", "NA")
            elif m := re.match(r'Ratio: ' + _EST_SE, text):
                found["Ratio"] = (m.group(1), m.group(2))
    if all(k in found for k in ("h2", "Lambda_gc", "Mean_chi2", "Intercept")):
        row["h2_obs"], row["h2_se"] = found["h2"]
        row["Lambda_gc"], row["Mean_chi2"] = found["Lambda_gc"], found["Mean_chi2"]
        row["Intercept"], row["Intercept_se"] = found["Intercept"]
        row["Ratio"], row["Ratio_se"] = found.get("Ratio", ("NA", "NA"))
    return row, liab, categories


def _h2_block(file) -> List[str]:
    """Lines of the h2 block of an LDSC log: the 'Total ... scale h2' line to the next blank line."""
    for line in file:
        if _H2_START.match(line):
            block = [line]
            for line in file:
                if not line.strip():
                    break
                block.append(line)
            return block
    return []


def read_ldsc(filelist: Optional[List[str]] = None, mode: str = "h2") -> pd.DataFrame:
    """Read LDSC output files and parse heritability or genetic correlation results.
    
Parameters
----------
filelist : list of str, optional
    List of paths to LDSC output files
mode : str, default "h2"
    Mode to parse: "h2" for heritability, "rg" for genetic correlation
Returns
-------
pd.DataFrame
    Parsed LDSC results
"""
    if filelist is None:
        filelist = []
    log = Log()
    #h2 mode
#####################################################################    
    is_liab = False
    if mode=="h2":
        summary = pd.DataFrame(columns = ['Filename', 'h2_obs', 'h2_se','Lambda_gc','Mean_chi2','Intercept','Intercept_se',"Ratio","Ratio_se"])
        
        for index, ldscfile in enumerate(filelist):
            log.write("Loading file "+str(index+1)+" :" + ldscfile +" ...", show_time=False)
            
            row={}
            
            with open_text(ldscfile) as file:
                lines = file.read().splitlines(keepends=True)
            if any("h2_liab" in line for line in lines):
                is_liab = True
            fields, liab, _ = _h2_fields(_h2_block(iter(lines)))
            is_liab = is_liab or liab
            row = {"Filename": ldscfile.split("/")[-1], **fields}

            #summary = summary.append(row,ignore_index=True)
            row = pd.DataFrame([row], columns = summary.columns)
            summary = pd.concat([summary, row], ignore_index=True)
            if is_liab == True:
                summary = summary.rename(columns={
                    "h2_obs":"h2_liab",
                    "h2_se":"h2_liab_se"
                })
###############################################################################
    if mode=="rg":
        summary = pd.DataFrame(columns = ['p1',
                                          'p2',
                                          'rg',
                                          'se' ,
                                          'z','p',
                                          'h2_obs','h2_obs_se',
                                          'h2_int','h2_int_se',
                                          'gcov_int','gcov_int_se']
                               )

        for index, ldscfile in enumerate(filelist):
            log.write("Loading file "+str(index+1)+" :" + ldscfile +" ...", show_time=False)
            
            with open_text(ldscfile) as file:
                line=""
                while not re.compile('^Summary of Genetic Correlation Results').match(line):
                    line = file.readline()
                    if not line: break
                line = file.readline() # header        
                
                if "h2_liab" in line:
                        is_liab = True

                line = file.readline() #line1
                
                ## first line h2 se
                while line.strip():
                    row = line.split()
                    row_series = pd.DataFrame([row], columns = summary.columns)
                    #summary = summary.append(row_series, ignore_index=True)
                    summary = pd.concat([summary, row_series], ignore_index=True)
                    line = file.readline()
        summary = summary.loc[summary["rg"]!="NA",:].copy() 
        summary[['rg','se' ,'z','p','h2_obs','h2_obs_se','h2_int','h2_int_se','gcov_int','gcov_int_se']]  = summary[['rg','se' ,'z','p','h2_obs','h2_obs_se','h2_int','h2_int_se','gcov_int','gcov_int_se']].astype("float32")  
    if is_liab == True:
            summary = summary.rename(columns={
                "h2_obs":"h2_liab",
                "h2_se":"h2_liab_se"
            })          
    return summary   


def read_popcorn(filelist: Optional[List[str]] = None) -> pd.DataFrame:
    """Read Popcorn output files and parse cross-population genetic correlation results.
    
Parameters
----------
filelist : list of str, optional
    List of paths to Popcorn output files
Returns
-------
pd.DataFrame
    Parsed Popcorn results
"""
    if filelist is None:
        filelist = []
    log = Log()
    #h2 mode
#####################################################################    
    summary = pd.DataFrame(columns = ["Filename", 'sfile1', 'sfile2', 'mode', 'pg', 'pg_se','pg_z','pg_p', 'h1^2', 'h1^2_se','h1^2_z','h1^2_p', 'h2^2', 'h2^2_se','h2^2_z','h2^2_p'])

    for index, ldscfile in enumerate(filelist):
        log.write("Loading file "+str(index+1)+" :" + ldscfile +" ...", show_time=False)

        row={}
        try:
            with open_text(ldscfile) as file:
                row["Filename"]=ldscfile.split("/")[-1]
                line=""
                while not re.compile('^Invoking command').match(line):
                    line = file.readline()
                    if not line: break


                        ## first line h2 se
                objects = _SFILE_RE.findall(line)
                row["sfile1"]=objects[0][0]
                row["sfile2"]=objects[0][1]

                #while not re.compile(r'^Jackknife iter:').match(line):
                #    line = file.readline()
                #    print(line)
                #    if not line: break
                while not re.compile(r'P \(Z\)').findall(line.strip()):
                    line = file.readline()
                    if not line: break

                #objects = _LDSC_VALUE_RE.findall(file.readline())
                objects = file.readline().split()
                row["h1^2"] = objects[1]
                row["h1^2_se"] = objects[2]
                row["h1^2_z"] = objects[3]
                row["h1^2_p"] = objects[4]

                objects = file.readline().split()
                row["h2^2"] = objects[1]
                row["h2^2_se"] = objects[2]
                row["h2^2_z"] = objects[3]
                row["h2^2_p"] = objects[4]

                objects = file.readline().split()
                row["mode"] = objects[0]
                row["pg"] = objects[1]
                row["pg_se"] = objects[2]
                row["pg_z"] = objects[3]
                row["pg_p"] = objects[4]
        except (OSError, IndexError):
            continue

        #summary = summary.append(row,ignore_index=True)
        row = pd.DataFrame([row], columns = summary.columns)
        summary = pd.concat([summary, row], ignore_index=True)
    return summary

def read_greml(filelist: Optional[List[str]] = None) -> pd.DataFrame:
    if filelist is None:
        filelist = []
    log = Log()
    summary = pd.DataFrame(columns = ["Filename", 'Sum of V(G)/Vp', 'SE','Pval', 'n'])
    for index, hsqfile in enumerate(filelist):
        log.write("Loading file "+str(index+1)+" :" + hsqfile +" ...", show_time=False)
        row={}
        try:
            with open_text(hsqfile) as file:
                row["Filename"]=hsqfile.split("/")[-1]
                line=""
                while not re.compile('Sum of').match(line):
                    line = file.readline()
                    if not line: break

                objects = line.strip().split("\t")
                row["Sum of V(G)/Vp"]=objects[1]
                row["SE"]=objects[2]

                while not re.compile(r'Pval').findall(line.strip()):
                    line = file.readline()
                    if not line: break
                #objects = _LDSC_VALUE_RE.findall(file.readline())
                
                objects = line.split()
                row["Pval"] = objects[1]
                
                while not re.compile(r'^n').findall(line.strip()):
                    line = file.readline()
                    if not line: break
                #objects = _LDSC_VALUE_RE.findall(file.readline())
                objects = line.split()
                row["n"] = objects[1]            
        except (OSError, IndexError):
            continue
        row = pd.DataFrame([row], columns = summary.columns)
        summary = pd.concat([summary, row], ignore_index=True)
    return summary

def parse_ldsc_summary(ldsc_summary: str) -> pd.DataFrame:
    """One-row table of an LDSC h2 summary (``Catagories`` is the historical column name)."""
    fields, liab, categories = _h2_fields(ldsc_summary.split("\n"))
    row = pd.DataFrame([{**fields, "Catagories": categories}], columns=_H2_COLUMNS + ["Catagories"])
    if liab or "Liability" in ldsc_summary:
        row = row.rename(columns={"h2_obs": "h2_liab", "h2_se": "h2_liab_se"})
    return row


def parse_partitioned_ldsc_summary(ldsc_summary: str) -> pd.DataFrame:
    """One-row table of a partitioned LDSC h2 summary, with its ``Categories``."""
    fields, liab, categories = _h2_fields(ldsc_summary.split("\n"))
    row = pd.DataFrame([{**fields, "Categories": categories}], columns=_H2_COLUMNS + ["Categories"])
    if liab or "Liability" in ldsc_summary:
        row = row.rename(columns={"h2_obs": "h2_liab", "h2_se": "h2_liab_se"})
    return row
