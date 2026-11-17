"""QCMixin: ``qc`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from typing import TYPE_CHECKING
from gwaslab.common.registry import op
from typing import Optional
from typing import Dict
from typing import List
from typing import Literal
from pathlib import Path
import pandas as pd
from gwaslab.sumstats.meta import _set_qc_status
from gwaslab.sumstats.meta import _update_qc_step
from gwaslab.sumstats.meta import _update_harmonize_step

if TYPE_CHECKING:
    from gwaslab.sumstats.sumstats import Sumstats


class QCMixin:
    """``qc`` ops; mixed into ``Sumstats``."""

    @op(group="qc", input="sumstats", output="table", needs=["STATUS"], topic="qc")
    def lookup_status(self) -> pd.DataFrame:
        """Explain the STATUS codes present in the data, with variant counts.

Returns
-------
pd.DataFrame
    One row per STATUS code (index) with the meaning of each digit and the number and
    percentage of variants.
"""
        from gwaslab.sumstats.summary import lookupstatus
        return lookupstatus(self.data["STATUS"])

    @op(group="qc", input="sumstats", output="sumstats", topic="harmonize")
    def set_build(self, *, build: str, verbose: bool = True) -> "Sumstats":
        """Set the genome build of the sumstats.

        Normalises ``build``, writes it into STATUS digits 1-2 and records it in the metadata.

Parameters
----------
build : str
    Genome build, e.g. "19", "38", "hg19", "GRCh38".
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.build import set_build
        from gwaslab.sumstats.meta import _sync_build
        species = self.meta["gwaslab"].get("species", "homo sapiens")
        self.data = set_build(self.data, build=build, species=species, log=self.log, verbose=verbose)
        _sync_build(self, build, update_status=False, source="set_build", log=self.log, verbose=False)
        return self

    #clean the sumstats with one line
    @op(group="qc", input="sumstats", output="sumstats", topic="qc")
    def basic_check(
        self,
        *,
        remove: bool = False,
        remove_dup: bool = False,
        normalize: bool = True,
        threads: int = 1,
        verbose: bool = True,
    ) -> "Sumstats":
        """Run the standard QC: IDs, CHR, POS, alleles, statistics, indels, duplicates, sorting.

        Runs ``fix_id``, ``fix_chr``, ``fix_pos``, ``fix_allele``, ``check_sanity``,
        ``check_data_consistency``, ``normalize_allele`` (optional), ``remove_dup`` (optional),
        ``sort_coordinate`` and ``sort_column`` with their defaults. Call the single ops for
        other settings. See docs/QC&Filtering.md for the checks performed.

Parameters
----------
remove : bool
    Remove variants with bad CHR, POS or alleles.
remove_dup : bool
    Remove duplicated and multiallelic variants.
normalize : bool
    Normalize indels.
threads : int
    Number of processes for indel normalization.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.

Examples
--------
>>> mysumstats = gl.Sumstats("sumstats.txt.gz", fmt="plink2")
>>> mysumstats.basic_check()
"""
        from gwaslab.qc.pipeline import _run_qc_core
        self.data, qc_report = _run_qc_core(
            self.data,
            chromosomes=getattr(self, "chromosomes", None),
            remove=remove,
            remove_dup=remove_dup,
            normalize=normalize,
            threads=threads,
            include_consistency=True,
            log=self.log,
            verbose=verbose,
        )
        self._update_mapper_from_data()
        self.meta["is_sorted"] = True
        _set_qc_status(
            self,
            {"remove": remove, "remove_dup": remove_dup, "normalize": normalize, "threads": threads, "verbose": verbose},
            qc_report=qc_report,
        )
        self.update_meta(verbose=verbose)
        return self

    ############################################################################################################
    #customizable API to build your own QC pipeline
    @op(group="qc", input="sumstats", output="sumstats", produces=["SNPID"], topic="qc")
    def fix_id(
        self,
        *,
        fixprefix: bool = False,
        fixchrpos: bool = False,
        fixid: bool = False,
        fixeanea: bool = False,
        fixeanea_flip: bool = False,
        fixsep: bool = False,
        reversea: bool = False,
        overwrite: bool = False,
        forcefixid: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Check SNPID and rsID formats; optionally fill CHR, POS, EA, NEA from them or rebuild SNPID.

Parameters
----------
fixprefix : bool
    Remove the 'chr' prefix in SNPID.
fixchrpos : bool
    Fill CHR and POS from SNPID (or from CHR:POS:NEA:EA values in rsID).
fixid : bool
    Build SNPID from CHR, POS, NEA and EA.
fixeanea : bool
    Fill EA and NEA from SNPID.
fixeanea_flip : bool
    With fixeanea, read SNPID as CHR:POS:EA:NEA instead of CHR:POS:NEA:EA.
fixsep : bool
    Replace '_' and '-' separators in SNPID with ':'.
reversea : bool
    Swap the two alleles in SNPID.
overwrite : bool
    Overwrite existing values instead of filling only missing ones.
forcefixid : bool
    With fixid, build SNPID regardless of the allele STATUS digits.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import fix_id
        params = {"fixprefix": fixprefix, "fixchrpos": fixchrpos, "fixid": fixid, "fixeanea": fixeanea,
                  "fixeanea_flip": fixeanea_flip, "fixsep": fixsep, "reversea": reversea,
                  "overwrite": overwrite, "forcefixid": forcefixid}
        self.data = fix_id(self.data, log=self.log, verbose=verbose, **params)
        _update_qc_step(self, "id", params, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["SNPID"], produces=["SNPID"], topic="qc")
    def flip_snpid(self, *, verbose: bool = True) -> "Sumstats":
        """Swap the two alleles in SNPIDs (CHR:POS:A1:A2 to CHR:POS:A2:A1) without touching EA, NEA or statistics.

Parameters
----------
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import flip_snpid
        self.data = flip_snpid(self.data, log=self.log, verbose=verbose)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["SNPID"], produces=["SNPID"], topic="qc")
    def strip_snpid(self, *, verbose: bool = True) -> "Sumstats":
        """Strip extra parts from SNPIDs, keeping CHR:POS:REF:ALT.

        SNPIDs of the form ``(xxx:)CHR:POS:REF:ALT(:xxx)`` become ``CHR:POS:REF:ALT``; other
        SNPIDs are left unchanged.

Parameters
----------
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import strip_snpid
        self.data = strip_snpid(self.data, log=self.log, verbose=verbose)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["CHR"], produces=["CHR"], topic="qc")
    def fix_chr(self, *, remove: bool = False, verbose: bool = True) -> "Sumstats":
        """Standardise chromosome notation to integers (X, Y and MT to the species codes).

Parameters
----------
remove : bool
    Remove variants with unrecognised chromosomes.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_chr_pos import fix_chr
        self.data = fix_chr(self.data, chromosomes=getattr(self, "chromosomes", None), remove=remove,
                            log=self.log, verbose=verbose)
        # Auto-detect and rebuild mapper after chromosome column is modified
        self._update_mapper_from_data()
        _update_qc_step(self, "chr", {"remove": remove}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["POS"], produces=["POS"], topic="qc")
    def fix_pos(
        self,
        *,
        remove: bool = False,
        lower_limit: int = 0,
        upper_limit: int = 250000000,
        verbose: bool = True,
    ) -> "Sumstats":
        """Convert base-pair positions to integers and remove positions out of bounds.

Parameters
----------
remove : bool
    Also remove variants whose POS is missing or not a number.
lower_limit : int
    Positions less than or equal to this value are removed.
upper_limit : int
    Positions greater than or equal to this value are removed.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_chr_pos import fix_pos
        params = {"remove": remove, "lower_limit": lower_limit, "upper_limit": upper_limit}
        self.data = fix_pos(self.data, log=self.log, verbose=verbose, **params)
        _update_qc_step(self, "pos", params, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["EA", "NEA"], produces=["EA", "NEA"], topic="qc")
    def fix_allele(self, *, remove: bool = False, verbose: bool = True) -> "Sumstats":
        """Upper-case EA and NEA, check they contain only A/C/T/G and classify variants in STATUS.

Parameters
----------
remove : bool
    Remove variants with invalid or missing alleles, or with EA equal to NEA.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_allele import fix_allele
        self.data = fix_allele(self.data, remove=remove, log=self.log, verbose=verbose)
        _update_qc_step(self, "allele", {"remove": remove}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", topic="qc")
    def remove_dup(
        self,
        *,
        mode: str = "dm",
        keep: Literal["first", "last", "none"] = "first",
        keep_col: Optional[str] = "P",
        remove_na: bool = False,
        keep_ascend: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Remove duplicated or multiallelic variants, keeping the best record of each group.

Parameters
----------
mode : str
    Deduplication rules, any combination of: 'd' (SNPID, rsID and CHR/POS/EA/NEA),
    's' (SNPID), 'r' (rsID), 'c' (CHR, POS, EA, NEA), 'm' (multiallelic: same CHR and POS),
    'n' (also remove rows with NA in the columns used).
keep : {'first', 'last', 'none'}
    Which record of a duplicated group to keep; 'none' removes all of them.
keep_col : str, optional
    Column to sort by before removing duplicates (P by default); none keeps the order.
remove_na : bool
    Remove rows with NA in the columns used for deduplication.
keep_ascend : bool
    Sort ``keep_col`` in ascending order.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import remove_dup
        params = {"mode": mode, "keep": keep, "keep_col": keep_col, "remove_na": remove_na, "keep_ascend": keep_ascend}
        self.data = remove_dup(self.data, log=self.log, verbose=verbose, **params)
        _update_qc_step(self, "remove_dup", params, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", topic="qc")
    def check_sanity(
        self,
        *,
        cols: Optional[List[str]] = None,
        ranges: Optional[Dict[str, List[float]]] = None,
        float_tolerance: float = 1e-7,
        verbose: bool = True,
    ) -> "Sumstats":
        """Remove variants whose statistics (P, BETA, SE, EAF, N, ...) are out of their valid ranges.

Parameters
----------
cols : list of str, optional
    Columns to check; by default P, MLOG10P, INFO, Z, BETA, SE, EAF, CHISQ, F, N, N_CASE,
    N_CONTROL, OR, OR_95L, OR_95U, HR, HR_95L, HR_95U and STATUS.
ranges : dict of str to list of float, optional
    Valid range per column as ``[low, high]``, e.g. ``{"P": [1e-300, 1]}``; other columns
    use the ranges of the reserved-header table.
float_tolerance : float
    Tolerance added to both ends of the ranges of floating-point columns.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.sanity_check import check_sanity
        params = {"cols": cols, "ranges": ranges, "float_tolerance": float_tolerance}
        self.data = check_sanity(self.data, log=self.log, verbose=verbose, **params)
        _update_qc_step(self, "sanity", params, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", topic="qc")
    def check_data_consistency(
        self,
        *,
        rtol: float = 1e-3,
        atol: float = 1e-3,
        equal_nan: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Log inconsistencies between P, MLOG10P, BETA/SE and N, N_CASE, N_CONTROL; the data is not changed.

Parameters
----------
rtol : float
    Relative tolerance; for P values, the accepted fold change is 1 + rtol.
atol : float
    Absolute tolerance.
equal_nan : bool
    Treat a pair of NaN values as consistent.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.sanity_check import check_data_consistency
        check_data_consistency(self.data, rtol=rtol, atol=atol, equal_nan=equal_nan, log=self.log, verbose=verbose)
        _update_qc_step(self, "consistency", {"rtol": rtol, "atol": atol, "equal_nan": equal_nan}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["STATUS"], topic="qc")
    def flip_allele_stats(self, *, verbose: bool = True) -> "Sumstats":
        """Apply the allele flips recorded in STATUS digit 7: swap EA/NEA and flip BETA, Z, EAF, OR and related statistics.

Parameters
----------
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.flip import flip_allele_stats
        self.data = flip_allele_stats(self.data, log=self.log, verbose=verbose)
        _update_harmonize_step(self, "flip_allele_stats", {}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["POS", "EA", "NEA"], produces=["EA", "NEA"], topic="qc")
    def normalize_allele(self, *, chunk: int = 3000000, threads: int = 1, verbose: bool = True) -> "Sumstats":
        """Normalize indels by parsimony and left alignment (trim alleles shared by EA and NEA, shift POS).

Parameters
----------
chunk : int
    Number of variants per chunk for parallel processing.
threads : int
    Number of processes.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_allele import normalize_allele
        self.data = normalize_allele(self.data, chunk=chunk, threads=threads, log=self.log, verbose=verbose)
        _update_qc_step(self, "normalize", {"chunk": chunk, "threads": threads}, True)
        return self

    ############################################################################################################
    @op(group="qc", input="sumstats", output="sumstats", needs=["CHR", "POS"], topic="qc")
    def sort_coordinate(self, *, reindex: bool = True, verbose: bool = True) -> "Sumstats":
        """Sort variants by chromosome and base-pair position.

Parameters
----------
reindex : bool
    Reset the row index after sorting.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.sort import sort_coordinate
        self.data = sort_coordinate(self.data, reindex=reindex, log=self.log, verbose=verbose)
        self.meta["is_sorted"] = True
        _update_qc_step(self, "sort_coord", {"reindex": reindex}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", topic="qc")
    def sort_column(self, *, order: Optional[List[str]] = None, verbose: bool = True) -> "Sumstats":
        """Reorder columns into the standard GWASLab order; other columns follow at the end.

Parameters
----------
order : list of str, optional
    Column order to use instead of the default reserved-header order.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.sort import sort_column
        self.data = sort_column(self.data, order=order, log=self.log, verbose=verbose)
        _update_qc_step(self, "sort_column", {"order": order}, True)
        return self

    ############################################################################################################
    @op(group="qc", input="sumstats", output="sumstats",
        produces=["OR", "OR_95L", "OR_95U", "BETA", "SE", "P", "Z", "CHISQ", "MLOG10P", "MAF",
                  "P_MANTISSA", "P_EXPONENT", "EAF"], topic="qc")
    def fill_data(
        self,
        *,
        cols: List[str],
        ref_path: Optional[Path] = None,
        ref_alt_freq: str = "AF",
        overwrite: bool = False,
        only_sig: bool = False,
        sig_level: float = 5e-8,
        verbose: bool = True,
    ) -> "Sumstats":
        """Derive missing statistics columns (BETA, SE, Z, P, MLOG10P, OR, CHISQ, MAF, EAF, ...) from those present.

        Fills in several rounds, so that a newly filled column can feed the next one.
        CHISQ conversions use the DOF column when present. EAF is inferred from MAF with
        a reference VCF given in ``ref_path``.

Parameters
----------
cols : list of str
    Columns to fill: OR, OR_95L, OR_95U, BETA, SE, P, Z, CHISQ, MLOG10P, MAF, SIG,
    P_MANTISSA, P_EXPONENT, EAF.
ref_path : Path, optional
    Reference VCF/BCF (indexed) with ALT allele frequencies in INFO; needed for EAF.
ref_alt_freq : str
    INFO field of ``ref_path`` holding the ALT allele frequency.
overwrite : bool
    Recompute columns that already exist.
only_sig : bool
    When P is recomputed from CHISQ with ``overwrite``, only update significant variants.
sig_level : float
    Significance threshold on the P scale (for SIG and ``only_sig``).
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.

Examples
--------
>>> mysumstats.fill_data(cols=["MLOG10P", "Z"])
"""
        from gwaslab.qc.fill import fill_data
        from gwaslab.qc.sort import sort_column
        self.data = fill_data(self.data, cols=cols, ref_path=ref_path, ref_alt_freq=ref_alt_freq,
                              mapper=getattr(self, "mapper", None), overwrite=overwrite, only_sig=only_sig,
                              sig_level=sig_level, log=self.log, verbose=verbose)
        self.data = sort_column(self.data, log=self.log, verbose=verbose)
        return self
