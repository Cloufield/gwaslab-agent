from typing import TYPE_CHECKING, Dict, Any
import pandas as pd
import time
import numpy as np

from gwaslab_agent.schema import status

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.sumstats import Sumstats

def summarize(self: 'Sumstats') -> Dict[str, Any]:
    """Generate a structured quality-control summary for GWAS summary statistics.

    This function computes descriptive metrics across several categories:
        - META: Basic dataset information
        - CHR: Chromosome counts and distribution
        - MISSING: Missing value counts across relevant fields
        - MAF: Minor allele frequency distribution
        - P: P-value significance levels
        - BETA: Effect-size magnitude among genome-wide significant variants
        - STATUS: Variant QC status summary (see `lookup_status`)

Returns
-------
dict
    A hierarchical dictionary containing comprehensive quality-control summary
    statistics. The dictionary is organized into the following sections:
        
    **META** (key: "overview")
        Basic dataset metadata including:
        - "Row_num": Total number of variants (rows) in the dataset
        - "Column_num": Total number of columns in the dataset
        - "Column_names": Comma-separated list of all column names
        - "Last_checked_time": Timestamp of when the summary was generated
        - "QC and Harmonization": Status of QC and harmonization checks
        
    **CHR** (key: "chromosomes")
        Chromosome distribution information:
        - "Chromosomes_notations": Sorted list of unique chromosome identifiers
        - "Chromosomes_numbers": Count of unique chromosomes
        - "chr{chr_id}": Count of variants per chromosome (one key per chromosome)
        
    **MISSING** (key: "missing_values")
        Missing value statistics:
        - "Missing_total": Total number of variants with at least one missing value
        - "Missing_{col_name}": Count of missing values per column (only included if > 0)
        - Each count also includes a corresponding "{key} percentage" entry
        
    **MAF** (key: "MAF", only if EAF column exists)
        Minor allele frequency distribution:
        - "Common (MAF>=0.05)": Count of common variants
        - "Low_frequency (0.01<MAF<=0.05)": Count of low-frequency variants
        - "Rare (0.001<MAF<=0.01)": Count of rare variants
        - "Ultra Rare (MAF<=0.001)": Count of ultra-rare variants
        - Each count also includes a corresponding "{key} percentage" entry
        
    **P** (key: "p_values", only if P column exists)
        P-value significance statistics:
        - "Minimum": Minimum p-value in the dataset
        - "P<5e-8": Count of genome-wide significant variants (p < 5e-8)
        - "P<5e-6": Count of suggestive significant variants (p < 5e-6)
        - Each count also includes a corresponding "{key} percentage" entry
        
    **BETA** (key: "beta_for_significant_variants", only if both P and BETA columns exist)
        Effect size magnitude for genome-wide significant variants (p < 5e-8):
        - "P<5e-8 with ABS(BETA)>{threshold}": Count of significant variants with
          absolute beta exceeding threshold, for thresholds: 10, 3, 1, 0.5, 0.3, 0.2, 0.1, 0.05
        - Each count also includes a corresponding "{key} percentage" entry
        
    **STATUS** (key: "variant_status", only if STATUS column exists)
        Variant QC status summary, organized by status code:
        - Each status code (16 hex digits, ``0x...``; docs/StatusCode.md) contains:
          - "count": Number of variants with this status code
          - "explanation": the fields that are set, field name → value name
        - Each count also includes a corresponding "{key} percentage" entry
        
    **variants** (key: "variants")
        Additional variant-level metadata:
        - "variant_number": Total number of variants
        - "min_P": Minimum p-value (only if P column exists and has values)
        - "min_minor_allele_freq": Minimum minor allele frequency (only if EAF column exists)
        
    **samples** (key: "samples", only if N column exists)
        Sample size statistics:
        - "sample_size": Maximum sample size
        - "sample_size_median": Median sample size
        - "sample_size_min": Minimum sample size
        
    All numeric values are converted to native Python types (int, float, str, list, dict)
    via the `to_python` function. Percentages are calculated as fractions of the total
    variant count and are included for all count-based statistics.
"""

    # -------------------------------------------------------------------------
    # Prepare data and initialize
    # -------------------------------------------------------------------------
    chrom, snpid, rsid, eaf, p, beta, n, status = "CHR", "SNPID", "rsID", "EAF", "P", "BETA", "N", "STATUS"
    insumstats = self.data
    self.meta["gwaslab"]["summary"] = {}
    output = {}

    selected_cols = [c for c in [snpid, rsid, eaf, p, beta, n, status, "EA", "NEA"] if c in insumstats.columns]
    sumstats = insumstats[selected_cols].copy()
    total_variants = len(sumstats)

    # -------------------------------------------------------------------------
    # META information
    # -------------------------------------------------------------------------
    meta_info = {
        "Row_num": str(insumstats.shape[0]),
        "Column_num": str(insumstats.shape[1]),
        "Column_names": ",".join(insumstats.columns.astype(str)),
        "Last_checked_time": str(time.ctime(time.time())),
        "Genome build": self.meta.get("gwaslab", {}).get("genome_build", "Unknown"),
        "Genome assembly": self.meta.get("genome_assembly", "Unknown"),
        "Build confidence": self.meta.get("gwaslab", {}).get("genome_build_confidence", "unknown"),
        "Build source": self.meta.get("gwaslab", {}).get("genome_build_source", "Unknown"),
        "QC and Harmonization": self.check_sumstats_qc_status(),
        "Metadata validation": self.validate_meta(),
    }

    self.meta["gwaslab"]["summary"]["overview"] = meta_info
    output["META"] = meta_info

    # -------------------------------------------------------------------------
    # Chromosome distribution
    # -------------------------------------------------------------------------
    if chrom in insumstats.columns:  # an rsID-only table has no chromosome block
        chr_info = {
            "Chromosomes_notations": sorted(insumstats[chrom].unique()),
            "Chromosomes_numbers": len(insumstats[chrom].unique()),
        }
        chr_counts = insumstats.groupby(chrom)[chrom].count().to_dict()
        chr_info.update({f"chr{key}": val for key, val in chr_counts.items()})
        self.meta["gwaslab"]["summary"]["chromosomes"] = chr_info
        output["CHR"] = chr_info

    # -------------------------------------------------------------------------
    # Missing values
    # -------------------------------------------------------------------------
    missing_info = {}
    missing_mask = sumstats.isna()

    if missing_mask.any(axis=None):
        missing_info["Missing_total"] = missing_mask.any(axis=1).sum()
        for col in missing_mask.columns:
            count = missing_mask[col].sum()
            if count > 0:
                missing_info[f"Missing_{col}"] = count
    else:
        missing_info["Missing_total"] = 0

    self.meta["gwaslab"]["summary"]["missing_values"] = missing_info
    output["MISSING"] = missing_info

    # -------------------------------------------------------------------------
    # MAF categories
    # -------------------------------------------------------------------------
    if eaf in sumstats.columns:
        maf = pd.to_numeric(sumstats[eaf], errors="coerce")
        maf = maf.where(maf <= 0.5, 1 - maf)

        maf_info = {
            "Common (MAF>=0.05)": (maf >= 0.05).sum(),
            "Low_frequency (0.01<MAF<=0.05)": ((maf > 0.01) & (maf <= 0.05)).sum(),
            "Rare (0.001<MAF<=0.01)": ((maf > 0.001) & (maf <= 0.01)).sum(),
            "Ultra Rare (MAF<=0.001)": (maf <= 0.001).sum(),
        }

        self.meta["gwaslab"]["summary"]["MAF"] = maf_info
        output["MAF"] = maf_info

    # -------------------------------------------------------------------------
    # P-value significance thresholds
    # -------------------------------------------------------------------------
    if p in sumstats.columns and len(sumstats) > 0:
        p_values = sumstats[p].dropna()
        if len(p_values) > 0:
            p_info = {
                "Minimum": float(p_values.min()),
                "P<5e-8": (p_values < 5e-8).sum(),
                "P<5e-6": (p_values < 5e-6).sum(),
            }
            self.meta["gwaslab"]["summary"]["p_values"] = p_info
            output["P"] = p_info

    # Beta magnitude among significant variants
    if p in sumstats.columns and beta in sumstats.columns and len(sumstats) > 0:
        sig = sumstats.loc[sumstats[p] < 5e-8, beta].abs()
        if len(sig) > 0:
            beta_info = {
                f"P<5e-8 with ABS(BETA)>{thr}": (sig > thr).sum()
                for thr in [10, 3, 1, 0.5, 0.3, 0.2, 0.1, 0.05]
            }

            self.meta["gwaslab"]["summary"]["beta_for_significant_variants"] = beta_info
            output["BETA"] = beta_info

    # -------------------------------------------------------------------------
    # STATUS categories
    # -------------------------------------------------------------------------
    if status in sumstats.columns:
        status_info = _status_info(sumstats)
        self.meta["gwaslab"]["summary"]["variant_status"] = status_info
        output["STATUS"] = status_info

    # -------------------------------------------------------------------------
    # Add percentages
    # -------------------------------------------------------------------------
    for section, stats in self.meta["gwaslab"]["summary"].items():
        for key, value in list(stats.items()):
            if key != "Minimum" and isinstance(value, (int, float, np.number)):
                if total_variants > 0:
                    stats[f"{key} percentage"] = value / total_variants
                else:
                    stats[f"{key} percentage"] = 0.0

    # -------------------------------------------------------------------------
    # Additional variant / sample metadata
    # -------------------------------------------------------------------------
    self.meta["gwaslab"]["summary"].setdefault("variants", {})
    self.meta["gwaslab"]["summary"]["variants"]["variant_number"] = total_variants

    if p in sumstats.columns and len(sumstats) > 0:
        p_values = sumstats[p].dropna()
        if len(p_values) > 0:
            self.meta["gwaslab"]["summary"]["variants"]["min_P"] = float(np.nanmin(p_values))

    if eaf in sumstats.columns and len(sumstats) > 0:
        eaf_values = sumstats[eaf].dropna()
        if len(eaf_values) > 0:
            self.meta["gwaslab"]["summary"]["variants"]["min_minor_allele_freq"] = float(min(
                np.nanmin(eaf_values), 1 - np.nanmax(eaf_values)
            ))

    if n in sumstats.columns and len(sumstats) > 0:
        n_values = sumstats[n].dropna()
        if len(n_values) > 0:
            self.meta["gwaslab"]["summary"].setdefault("samples", {})
            self.meta["gwaslab"]["summary"]["samples"]["sample_size"] = int(n_values.max())
            self.meta["gwaslab"]["summary"]["samples"]["sample_size_median"] = float(n_values.median())
            self.meta["gwaslab"]["summary"]["samples"]["sample_size_min"] = int(n_values.min())



    return to_python(self.meta["gwaslab"]["summary"])



from typing import Any, Dict

def to_python(obj: Any) -> Any:
    # Dict
    if isinstance(obj, dict):
        return {k: to_python(v) for k, v in obj.items()}

    # List / Tuple
    elif isinstance(obj, (list, tuple)):
        return [to_python(v) for v in obj]

    # Pandas DataFrame -> list of dict
    elif isinstance(obj, pd.DataFrame):
        return obj.to_dict(orient="records")

    # Pandas Series -> dict
    elif isinstance(obj, pd.Series):
        return obj.to_dict()

    # NumPy array -> Python list
    elif isinstance(obj, np.ndarray):
        return obj.tolist()

    # NumPy scalar -> Python scalar
    elif isinstance(obj, np.integer):
        return int(obj)
    elif isinstance(obj, np.floating):
        return float(obj)
    elif isinstance(obj, np.bool_):
        return bool(obj)

    # Everything else unchanged
    else:
        return obj

def lookupstatus(data) -> pd.DataFrame:
    """One row per STATUS code present: its fields, count and percentage.

Parameters
----------
data : pd.DataFrame or pd.Series
    A table with STATUS (EA/NEA refine the allele type of 7-digit codes) or a STATUS column.

Returns
-------
pd.DataFrame
    Indexed by the code as 16 hex digits (``0x...``, docs/StatusCode.md), sorted; one column
    per field set on any row (value names; ``unchecked``/``none`` where not set), then
    ``Count`` and ``Percentage(%)`` of all rows.
"""
    table_in = isinstance(data, pd.DataFrame)  # 7-digit codes (a v4 table or file) are converted
    alleles = {k: data[c] for k, c in (("ea", "EA"), ("nea", "NEA")) if table_in and c in data.columns}
    column = data["STATUS"] if table_in else data
    codes = status.from_legacy(column, **alleles).set_axis(column.index)
    counts = codes.value_counts(dropna=True).sort_index()
    table = status.decode(pd.Series(counts.index, dtype="Int64"))
    table = table[[c for c in table.columns if not table[c].astype(str).isin(["unchecked", "none"]).all()]]
    table.index = pd.Index([f"0x{int(c):016x}" for c in counts.index], name="STATUS")
    table["Count"] = counts.to_numpy()
    table["Percentage(%)"] = np.around(counts.to_numpy() * 100 / max(len(codes), 1), 2)
    return table


def _status_info(sumstats: pd.DataFrame) -> Dict[str, Any]:
    """``summarize`` STATUS section: code → count and the fields that are set."""
    table = lookupstatus(sumstats)
    fields = [c for c in table.columns if c not in ("Count", "Percentage(%)")]
    return {code: {"count": int(row["Count"]),
                   "explanation": {f: str(row[f]) for f in fields if str(row[f]) not in ("unchecked", "none")}}
            for code, row in table.iterrows()}
