import pandas as pd
import numpy as np
import copy
import gc
from math import floor
from typing import TYPE_CHECKING, Optional, Dict, Any, List, Tuple, Union, Callable

if TYPE_CHECKING:
    from gwaslab.sumstats.sumstats import Sumstats
    from gwaslab.common.log import Log

from gwaslab.sumstats.meta import _init_meta
from gwaslab.schema.reserved_headers import _get_headers
from gwaslab.common.log import Log
from gwaslab.sumstats.sumstats import Sumstats

from gwaslab.harmonize.casting import _merge_mold_with_sumstats_by_chrpos
from gwaslab.harmonize.casting import _align_with_mold
from gwaslab.harmonize.casting import _fill_missing_columns
from gwaslab.harmonize.casting import _renaming_cols
from gwaslab.harmonize.casting import _sort_pair_cols

from gwaslab.qc.fix_sumstats import flip_allele_stats
from gwaslab.schema.dtypes import check_datatype
from gwaslab.schema.dtypes import check_dataframe_shape

from gwaslab.analysis.ld_matrix import _to_finemapping
from gwaslab.analysis.r.coloc import _run_coloc_susie
from gwaslab.analysis.r.ccgwas import _run_ccgwas
from gwaslab.analysis.r.twosample_mr import _run_two_sample_mr
from gwaslab.analysis.clumping import _clump
from gwaslab.analysis.ld_proxy import _extract_with_ld_proxy
from gwaslab.analysis.match_ldmatrix import tofinemapping_m
from gwaslab.analysis.r.mesusie2 import _run_mesusie
from gwaslab.analysis.multisusie import _run_multisusie_rss
from gwaslab.ops.filter import filter_value as _filter_value
from gwaslab.ops.meta import meta_analyze_multi

from gwaslab.viz.plots.stacked_regional import plot_stacked_mqq
from gwaslab.viz.plots.miami import plot_miami2
from gwaslab.viz.plots.compare_af import plotdaf
from gwaslab.viz.components.params import VizParamsManager, load_viz_config

from gwaslab.sumstats.pickle import _offload
from gwaslab.sumstats.pickle import _reload
from gwaslab.sumstats.pickle import dump_pickle_pair
from gwaslab.io.sumstats.pipcs import _read_pipcs
from gwaslab.sumstats.doc_helpers import add_pair_doc, add_viz_doc, suppress_display
from gwaslab.common.registry import op


def _params_without(impl: Callable[..., Any], *drop: str) -> Callable[..., Any]:
    """Signature-only stand-in for ``@op(params_from=...)``: ``impl`` minus the arguments the method fills.

    Transitional (until migration step 5 gives the methods explicit signatures).
    """
    import inspect

    def params(*args: Any, **kwargs: Any) -> None:  # pragma: no cover - never called
        raise NotImplementedError

    sig = inspect.signature(impl)
    params.__signature__ = sig.replace(parameters=[q for q in sig.parameters.values() if q.name not in drop])
    params.__doc__ = impl.__doc__
    params.__name__ = getattr(impl, "__name__", "params")
    return params


class SumstatsPair( ):
    def __init__(
        self, 
        sumstatsObject1: 'Sumstats', 
        sumstatsObject2: 'Sumstats', 
        study: Optional[str] = None, 
        suffixes: Tuple[str, str] = ("_1","_2"), 
        keep_all_variants: bool = True,
        verbose: bool = True
    ) -> None:
        """Merge and harmonize two Sumstats objects for pairwise analysis.

        Parameters
        ----------
        sumstatsObject1, sumstatsObject2 : Sumstats
            Input studies to merge by CHR/POS with allele alignment.
        study : str, optional
            Unused legacy parameter kept for API compatibility.
        suffixes : tuple of str, default ("_1", "_2")
            Suffixes appended to per-study statistic columns.
        keep_all_variants : bool, default True
            If True, retain variants present in only one study (outer merge).
        verbose : bool, default True
            Print progress messages.

        Returns
        -------
        None
            Initializes ``self.data`` and metadata on the pair object.
        """
        
        if not isinstance(sumstatsObject1, Sumstats):
            raise ValueError("Please provide GWASLab Sumstats Object #1.")
        if not isinstance(sumstatsObject2, Sumstats):
            raise ValueError("Please provide GWASLab Sumstats Object #2.")
        
        # Initialize metadata and basic attributes
        self.meta = _init_meta(object="SumstatsPair")
        self.id = id(self)
        self.tmp_path = f"./{self.id}"
        self.suffixes = suffixes
        self.log = Log()
        self.viz_params = VizParamsManager()
        load_viz_config(self.viz_params)

        # Set study names
        study_name1 = sumstatsObject1.meta["gwaslab"]["study_name"]
        study_name2 = sumstatsObject2.meta["gwaslab"]["study_name"]
        
        if study_name1 != study_name2:
            self.study_name = f"{study_name1}_{study_name2}"
            self.study_names = [study_name1, study_name2]
        else:
            self.study_name = f"{study_name1}1_{study_name2}2"
            self.study_names = [f"{study_name1}1", f"{study_name2}2"]
        
        self.meta["gwaslab"]["objects"] = {0: sumstatsObject1.meta, 1: sumstatsObject2.meta}
        self.meta["gwaslab"]["group_name"] = self.study_name
        
        # Initialize LDSC data
        self.ldsc = {0: sumstatsObject1.ldsc_h2, 1: sumstatsObject2.ldsc_h2}
        self.ldsc_rg = sumstatsObject1.ldsc_rg

        # Initialize column lists
        self.snp_info_cols = []
        self.stats_cols = []
        self.stats_cols2 = []
        self.other_cols = []
        self.other_cols2 = []
        
        # Initialize result containers
        self.colocalization = pd.DataFrame()
        self.sumstats1 = pd.DataFrame()
        self.sumstats2 = pd.DataFrame()
        self.ns = None
        self.mr = {}
        self.clumps = {}
        self.mesusie = {}
        self.mesusie_res = pd.DataFrame()
        self.multisusie = {}
        self.multisusie_res = pd.DataFrame()
        self.coloc = {}
        self.coloc_susie_res = pd.DataFrame()

        # Validate and check sumstats
        self.log.write("Start to create SumstatsPair object...")
        self.log.write(" -Checking sumstats 1...", verbose=verbose)
        check_datatype(sumstatsObject1.data, log=self.log, verbose=verbose)
        check_dataframe_shape(sumstats=sumstatsObject1.data, log=self.log, verbose=verbose)
        
        self.log.write(" -Checking sumstats 2...", verbose=verbose)
        check_datatype(sumstatsObject2.data, log=self.log, verbose=verbose)
        check_dataframe_shape(sumstats=sumstatsObject2.data, log=self.log, verbose=verbose)

        # Classify columns from sumstats1
        info_headers = _get_headers(mode="info")
        stats_headers = _get_headers(mode="stats")
        
        for col in sumstatsObject1.data.columns:
            if col in info_headers:
                self.snp_info_cols.append(col)
            elif col in stats_headers:
                self.stats_cols.append(col)
            else:
                self.other_cols.append(col)

        # Classify columns from sumstats2 (skip info columns)
        for col in sumstatsObject2.data.columns:
            if col in stats_headers:
                self.stats_cols2.append(col)
            elif col not in info_headers:
                self.other_cols2.append(col)
        
        self.log.write(f" -Variant Info columns: {self.snp_info_cols}", verbose=verbose)
        self.log.write(f" -Variant statistics columns: {self.stats_cols}", verbose=verbose)
        self.log.write(f" -Sumstats1 other columns: {self.other_cols}", verbose=verbose)
        self.log.write(f" -Sumstats2 other columns: {self.other_cols2}", verbose=verbose)
        
        # Add temporary index columns for tracking
        sumstatsObject1.data["_RAW_INDEX_1"] = range(len(sumstatsObject1.data))
        sumstatsObject2.data["_RAW_INDEX_2"] = range(len(sumstatsObject2.data))
        
        # Prepare data from sumstats1 with suffixes
        self.data = sumstatsObject1.data.copy()
        rename_dict = {
            "EA": "EA_1",
            "NEA": "NEA_1",
            **{col: col + suffixes[0] for col in self.stats_cols},
            **{col: col + suffixes[0] for col in self.other_cols}
        }
        self.data = self.data.rename(columns=rename_dict)

        # Merge with sumstats2
        self.data, self.sumstats1, self.sumstats2 = self._merge_two_sumstats(
            sumstatsObject2, suffixes=suffixes, keep_all_variants=keep_all_variants, verbose=verbose
        )

        # Calculate sample sizes
        n_col1 = f"N{suffixes[0]}"
        n_col2 = f"N{suffixes[1]}"
        if n_col1 in self.data.columns and n_col2 in self.data.columns:
            # Use skipna=True to handle NA values (from keep_all_variants=True)
            n1_mean = self.data[n_col1].mean(skipna=True)
            n2_mean = self.data[n_col2].mean(skipna=True)
            # Check if mean is valid (not NaN)
            if pd.notna(n1_mean) and pd.notna(n2_mean):
                n1 = int(floor(n1_mean))
                n2 = int(floor(n2_mean))
                self.ns = (n1, n2)
            else:
                self.ns = None
        else:
            self.ns = None
        
        # Clean up temporary index columns
        sumstatsObject1.data = sumstatsObject1.data.drop(columns=["_RAW_INDEX_1"])
        sumstatsObject2.data = sumstatsObject2.data.drop(columns=["_RAW_INDEX_2"])

    def _merge_two_sumstats(
        self, 
        sumstatsObject2: 'Sumstats', 
        suffixes: Tuple[str, str] = ("_1","_2"),
        keep_all_variants: bool = True,
        verbose: bool = True
    ) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
        suffix1 = suffixes[0]
        
        # Determine merge mode: use "outer" to keep all variants if requested
        merge_mode = "outer" if keep_all_variants else "inner"
        
        # Merge by chromosome and position (sumstats1 has suffix _1, sumstats2 has no suffix yet)
        molded_sumstats, sumstats1, sumstats2 = _merge_mold_with_sumstats_by_chrpos(
            self.data,
            sumstatsObject2.data,
            log=self.log,
            verbose=verbose,
            stats_cols1=self.stats_cols,
            stats_cols2=self.stats_cols2,
            suffixes=(suffix1, ""),
            merge_mode=merge_mode,
            return_not_matched_mold=True,
            keep_all_variants=keep_all_variants
        )
        
        # Align alleles between the two sumstats (only for variants present in both)
        molded_sumstats = _align_with_mold(
            molded_sumstats, 
            log=self.log, 
            verbose=verbose,
            suffixes=(suffix1, ""),
            keep_all_variants=keep_all_variants
        )
        
        # Flip sumstats2 statistics when alleles are flipped (only for variants present in both)
        molded_sumstats = flip_allele_stats(molded_sumstats, log=self.log, verbose=verbose)
        
        # Drop sumstats2 EA/NEA columns and rename sumstats1 EA/NEA to standard names
        molded_sumstats = molded_sumstats.drop(columns=["EA", "NEA"], errors='ignore')
        molded_sumstats = molded_sumstats.rename(columns={"EA_1": "EA", "NEA_1": "NEA"})
        
        # Fill missing columns if sumstats2 doesn't have all the same stats columns
        if set(self.stats_cols2) != set(self.stats_cols):
            cols_to_fill = set(self.stats_cols).difference(set(self.stats_cols2))
            molded_sumstats = _fill_missing_columns(
                molded_sumstats, cols_to_fill, log=self.log, verbose=verbose
            )

        # Apply suffix _2 to sumstats2 columns
        cols_to_rename = self.stats_cols + self.other_cols2
        molded_sumstats = _renaming_cols(
            molded_sumstats, 
            cols_to_rename, 
            log=self.log, 
            verbose=verbose, 
            suffixes=suffixes
        )
        
        # Sort columns in standard order
        molded_sumstats = _sort_pair_cols(molded_sumstats, verbose=verbose, log=self.log)
        
        return molded_sumstats, sumstats1, sumstats2


    @op(group="analysis", name="clump_pair", input="multi", n_inputs=2, output="table", params_from=_params_without(_clump, "p", "mlog10p"))
    @add_pair_doc(_clump)
    def clump(self, **kwargs: Any) -> None:
        """Clump the first study of a pair with PLINK to select independent instruments."""
        self.clumps["clumps"],self.clumps["clumps_raw"],self.clumps["plink_log"] = _clump(self.data, log=self.log, p="P_1",mlog10p="MLOG10P_1", **kwargs)

    def to_coloc(self, **kwargs: Any) -> None:
        """Prepare coloc input files from the merged pair.

        Parameters
        ----------
        **kwargs
            Forwarded to :func:`~gwaslab.analysis.ld_matrix._to_finemapping`
            (reference panel paths, loci, PLINK options, etc.).

        Returns
        -------
        None
            Stores paths and file lists in ``self.coloc``.
        """
        self.coloc["path"],self.coloc["file"],self.coloc["plink_log"] = _to_finemapping(self.data,study=self.meta["gwaslab"]["group_name"],suffixes=self.suffixes,log=self.log,**kwargs)

    @add_pair_doc(tofinemapping_m)
    def to_mesusie(self, **kwargs: Any) -> None:
        self.mesusie["path"],self.mesusie["file"],self.mesusie["plink_log"] = tofinemapping_m(self.data,
                                                                                              studies = self.study_names,
                                                                                              group = self.meta["gwaslab"]["group_name"],
                                                                                              suffixes=self.suffixes,
                                                                                              log=self.log,
                                                                                              **kwargs)
        
    @op(group="analysis", input="multi", n_inputs=2, output="table", params_from=_params_without(_run_mesusie, "filepath", "ncols", "reference_data", "group_name", "study_name"))
    def run_mesusie(self, **kwargs: Any) -> None:
        """Run cross-ancestry fine-mapping with MESuSiE (R).

        Requires a file list from :meth:`to_mesusie`.

        Parameters
        ----------
        **kwargs
            Forwarded to :func:`~gwaslab.analysis.r.mesusie2._run_mesusie`
            (``r``, ``L``, ``timeout``, ``mesusie_kwargs``, etc.).

        Returns
        -------
        None
            Stores results in ``self.mesusie_res``.
        """
        # Run MESuSiE using new framework (returns DataFrame directly, processing done internally)
        self.mesusie_res = _run_mesusie(
            self.mesusie["path"],
            log=self.log,
            ncols=self.ns,
            reference_data=self.data,
            group_name=self.meta["gwaslab"]["group_name"],
            study_name=self.study_name,
            **kwargs
        )
    
    @op(group="analysis", name="run_multisusie_rss_pair", input="multi", n_inputs=2, output="table",
        params_from=_params_without(_run_multisusie_rss, "gls", "filepath", "population_sizes", "reference_data",
                                    "group_name", "study_name"))
    @add_pair_doc(_run_multisusie_rss)
    def run_multisusie_rss(self, **kwargs: Any) -> None:
        """Fine-map the two studies jointly with MultiSuSiE RSS using the MESuSiE file list."""
        if "path" not in self.mesusie or self.mesusie["path"] is None:
            self.log.warning(" -MESuSiE filelist not found. Please run to_mesusie() first.", 
                           verbose=kwargs.get("verbose", True))
            self.multisusie_res = pd.DataFrame()
            return
        
        # Run MultiSuSiE using filepath from to_mesusie (processing done internally)
        self.multisusie_res = _run_multisusie_rss(
            filepath=self.mesusie["path"],
            log=self.log,
            population_sizes=self.ns,
            reference_data=self.data,
            group_name=self.meta["gwaslab"]["group_name"],
            study_name=self.study_name,
            **kwargs
        )
    
    @op(group="analysis", input="multi", n_inputs=2, output="files", params_from=_params_without(_run_ccgwas, "sumstats_pair", "meta", "ldsc", "ldsc_rg", "group", "studies"))
    def run_ccgwas(self, **kwargs: Any) -> None:
        """Run CC-GWAS for cross-trait case-control analysis (R).

        Parameters
        ----------
        **kwargs
            Forwarded to :func:`~gwaslab.analysis.r.ccgwas._run_ccgwas`
            (heritability, prevalence, sample-size, and CC-GWAS options).

        Returns
        -------
        None
            CC-GWAS output is written by the R runner.
        """
        _run_ccgwas(self.data,
                      meta = self.meta,
                      ldsc = self.ldsc,
                      ldsc_rg = self.ldsc_rg,
                      group=self.meta["gwaslab"]["group_name"],
                      studies = self.study_names,
                      log=self.log,
                      **kwargs)

    @op(group="analysis", name="read_pipcs_pair", input="multi", n_inputs=2, output="table")
    def read_pipcs(self, prefix: str, **kwargs: Any) -> None:
        """Load PIP and credible-set results from fine-mapping output files.

        Parameters
        ----------
        prefix : str
            Output path prefix; ``@`` in the path loads all matching locus files.
        **kwargs
            ``sep`` and ``verbose`` of :func:`~gwaslab.io.sumstats.pipcs._read_pipcs`.

        Returns
        -------
        None
            Updates ``self.mesusie_res`` with merged PIP columns.
        """
        self.mesusie_res = _read_pipcs(self.data[["SNPID","CHR","POS"]],
                                   prefix=prefix,
                                   group=self.meta["gwaslab"]["group_name"],
                                   studie_names = self.study_name,
                                   log=self.log,
                                   **kwargs)
         
    @op(group="analysis", input="multi", n_inputs=2, output="table", params_from=_params_without(_run_coloc_susie, "glsp", "filepath", "ncols"))
    def run_coloc_susie(self, **kwargs: Any) -> None:
        """Run coloc + SuSiE colocalization for two studies (R).

        Requires coloc inputs from :meth:`to_coloc`.

        Parameters
        ----------
        **kwargs
            Forwarded to :func:`~gwaslab.analysis.r.coloc._run_coloc_susie`.

        Returns
        -------
        None
            Stores results in ``self.coloc_susie_res``.
        """
        self.coloc_susie_res = _run_coloc_susie(self, self.coloc["path"],log=self.log,ncols=self.ns,**kwargs)

    @op(group="analysis", input="multi", n_inputs=2, output="table", params_from=_params_without(_run_two_sample_mr, "sumstatspair_object", "exposure1", "outcome2"))
    def run_two_sample_mr(self, clump: bool = False, **kwargs: Any) -> None:
        """Run two-sample Mendelian randomization via TwoSampleMR (R).

        Parameters
        ----------
        clump : bool, default False
            If True, use clumped instruments from :meth:`clump`.
        **kwargs
            Forwarded to :func:`~gwaslab.analysis.r.twosample_mr._run_two_sample_mr`
            (``r``, ``methods``, ``f_check``, phenotype options, etc.).

        Returns
        -------
        None
            Stores MR output in ``self.mr``.
        """
        exposure1 = self.study_names[0]
        outcome2 = self.study_names[1]
        _run_two_sample_mr(self,exposure1=exposure1,outcome2=outcome2, clump=clump,**kwargs)

    @op(group="ops", name="run_meta_analysis_pair", input="multi", n_inputs=2, output="sumstats")
    def run_meta_analysis(self, random_effects: bool = False, match_allele: bool = True, **kwargs: Any) -> Any:
        """Meta-analyze the two merged studies (fixed or random effects).

        Parameters
        ----------
        random_effects : bool, default False
            Use random-effects inverse-variance weighting when True.
        match_allele : bool, default True
            Require matching alleles across studies.

        Returns
        -------
        Sumstats
            Meta-analyzed summary statistics as a new Sumstats object.
        """
        from gwaslab.ops.meta import RANDOM_EFFECTS_COLUMNS
        results = meta_analyze_multi(self.data, nstudy=2, log=self.log, random_effects=random_effects,
                                     match_allele=match_allele, **kwargs)
        return Sumstats(results, fmt="gwaslab", other=[c for c in RANDOM_EFFECTS_COLUMNS if c in results.columns])

    @op(group="analysis", input="multi", n_inputs=2, output="table", params_from=_params_without(_extract_with_ld_proxy, "common_sumstats", "sumstats1"))
    @add_pair_doc(_extract_with_ld_proxy)
    def extract_with_ld_proxy(self, **arg: Any) -> pd.DataFrame:
        """Extract variants of the first study in the second, using LD proxies when missing."""
        return _extract_with_ld_proxy(common_sumstats = self.data, sumstats1=self.sumstats1,  **arg)

    @op(group="ops", name="filter_value_pair", input="multi", n_inputs=2, output="multi", params_from=_params_without(_filter_value, "sumstats", "log"))
    @add_pair_doc(_filter_value)
    def filter_value(self, expr: str, inplace: bool = False, **kwargs: Any) -> Optional['SumstatsPair']:
        """Filter the merged pair table with a SQL boolean expression."""
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _filter_value(new_Sumstats_object.data, expr=expr, log=new_Sumstats_object.log, **kwargs)
            return new_Sumstats_object
        else:
            self.data = _filter_value(self.data, expr=expr, log=self.log, **kwargs)
        gc.collect()
        return None

    def _apply_viz_params(self, func: Callable[..., Any], kwargs: Dict[str, Any], key: Optional[str] = None, mode: Optional[str] = None) -> Dict[str, Any]:
        plot_key = key or func.__name__
        user_keys = set(kwargs.keys()) | set(self.viz_params.get(plot_key, mode).keys())
        params = self.viz_params.merge(plot_key, kwargs, mode=mode)
        return self.viz_params.filter(
            func,
            params,
            key=plot_key,
            mode=mode,
            log=self.log,
            verbose=kwargs.get("verbose", True),
            user_keys=user_keys,
        )

    @op(group="viz", input="multi", n_inputs=2, output="figure", params_from=_params_without(plot_stacked_mqq, "objects"))
    @add_viz_doc(plot_stacked_mqq, "plot_stacked_mqq", None,
                 summary="Stacked regional plots of the two studies, with fine-mapping PIPs when available.")
    def stacked_mqq(self, **kwargs: Any) -> None:
        df1 = self.data[["SNPID","CHR","POS","EA","NEA","P_1"]].rename(columns={"P_1":"P"})
        df2 = self.data[["SNPID","CHR","POS","EA","NEA","P_2"]].rename(columns={"P_2":"P"})
        objects = [df1, df2]
        if isinstance(self.mesusie_res, pd.DataFrame) and "PIP" in self.mesusie_res.columns:
            objects.append(self.mesusie_res)
        if isinstance(self.multisusie_res, pd.DataFrame) and "PIP" in self.multisusie_res.columns:
            objects.append(self.multisusie_res)

        if "vcfs" not in kwargs or kwargs.get("vcfs") is None:
            kwargs["vcfs"] = [None]
        if "region_ld_threshold" not in kwargs or kwargs.get("region_ld_threshold") is None:
            kwargs["region_ld_threshold"] = [0.2,0.4,0.6,0.8]
        if "region_ld_colors" not in kwargs or kwargs.get("region_ld_colors") is None:
            kwargs["region_ld_colors"] = ["#E4E4E4","#020080","#86CEF9","#24FF02","#FDA400","#FF0000","#FF0000"]
        if "region_marker_shapes" not in kwargs or kwargs.get("region_marker_shapes") is None:
            kwargs["region_marker_shapes"] = ['X', 'o', '^', 's', 'D', '*', 'P',  'h', '8']
        if "titles" not in kwargs:
            kwargs["titles"] = self.study_names

        params = self._apply_viz_params(plot_stacked_mqq, kwargs, key="plot_stacked_mqq")
        plot_stacked_mqq(objects=objects, **params)

    ## Visualization #############################################################################################################################################
    @op(group="viz", input="multi", n_inputs=2, output="figure", params_from=_params_without(plot_miami2, "sumstats1", "sumstats2", "merged_sumstats", "suffixes", "cols1", "cols2"))
    @add_viz_doc(plot_miami2, "plot_miami2", None, summary="Miami plot of the two merged studies (study 1 up, study 2 down).")
    def plot_miami(self, **kwargs: Any) -> None:
        params = self._apply_viz_params(plot_miami2, kwargs, key="plot_miami2")
        plot_miami2(merged_sumstats=self.data, 
                    suffixes=self.suffixes,
                    cols1=["CHR","POS","P_1"],
                    cols2=["CHR","POS","P_2"],
                    log=self.log,
                    **params)
    
    @op(group="viz", input="multi", n_inputs=2, output="figure", params_from=_params_without(plotdaf, "eaf", "raf", "xlabel", "ylabel"))
    @add_viz_doc(plotdaf, "plot_daf", None, summary="Scatter plot comparing effect allele frequencies of the two studies.")
    @suppress_display
    def compare_af(self, **kwargs: Any) -> Any:
        params = self._apply_viz_params(plotdaf, kwargs, key="plot_compare_af")
        return plotdaf( self.data,
                     eaf="EAF_2",
                     raf="EAF_1",
                     xlabel="Effect Allele Frequency in Sumstats 1",
                     ylabel="Effect Allele Frequency in Sumstats 2",
                     log=self.log,
                     **params)

    def to_pickle(self, path: str = "~/mysumpair.pickle", overwrite: bool = False) -> None:
        """Serialize the SumstatsPair object to a pickle file.

        Parameters
        ----------
        path : str, default "~/mysumpair.pickle"
            Output pickle path (``~`` expands to the home directory).
        overwrite : bool, default False
            Replace an existing file when True.

        Returns
        -------
        None
        """
        dump_pickle_pair(self, path=path, overwrite=overwrite)

    def offload(self) -> None:
        """Offload merged data to temporary parquet files to free memory.

        Returns
        -------
        None
            Deletes ``self.data`` after writing to ``self.tmp_path``.
        """
        # Only offload if data exists (skip if already offloaded)
        if hasattr(self, 'data') and self.data is not None:
            _offload(self.data, self.tmp_path, self.log)
            del self.data
            gc.collect()

    def reload(self, delete_files: Optional[List[str]] = None) -> None:
        """Reload merged data previously offloaded with :meth:`offload`.

        Parameters
        ----------
        delete_files : list of str, optional
            Temporary files to remove after reload.

        Returns
        -------
        None
            Restores ``self.data`` from ``self.tmp_path``.
        """
        self.data = _reload(self.tmp_path, self.log, delete_files=delete_files)
