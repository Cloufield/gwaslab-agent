import copy
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from gwaslab.schema.chromosomes import get_number_to_chr
from gwaslab.common.log import Log
from gwaslab.common.kwargs import _extract_kwargs
from gwaslab.ops.filter import filter_region
from gwaslab.schema.region import format_region
from gwaslab.viz.components.quickfix import _quick_assign_i_with_rank
from gwaslab.viz.components.style_options import set_plot_style
from gwaslab.viz.components.save_figure import save_figure
from gwaslab.viz.components.manhattan_helpers import _process_xlabel, _process_xtick

def _plot_cs(pipcs_raw,
            *,
            region=None, 
            locus=None,
            figax=None, 
            _posdiccul=None,
            xtick_chr_dict=None,
            pip="PIP",
            onlycs=False,
            pos="POS",
            chrom="CHR",
            cs="CREDIBLE_SET_INDEX",
            cs_category = "CS_CATEGORY",
            marker_size=(45,85),
            fontsize = 12,
            font_family = "Arial",
            legend_title="Credible set",
            fig_kwargs=None,
            save=None,
            save_kwargs=None,
            title=None,
            title_kwargs=None,
            log: Log,
            verbose=True,
            **kwargs):
        '''Plot fine-mapping credible sets in a regional view.

Parameters
----------
pipcs_raw : pandas.DataFrame
    Fine-mapping results with PIP and credible-set columns.
region, locus : tuple or str, optional
    Genomic window to display (chromosome/start/end or locus alias).
figax : tuple, optional
    Existing ``(fig, ax)`` to draw on; created when ``None``.
pip : str, default "PIP"
    Posterior inclusion probability column.
onlycs : bool, default False
    Show only variants assigned to a credible set.
pos, chrom : str, default "POS", "CHR"
    Position and chromosome column names.
cs, cs_category : str
    Credible set index and category column names.
marker_size : tuple, default (45, 85)
    Min and max marker sizes for PIP scaling.
save : str, optional
    Output path prefix; figure is saved when set.
verbose : bool, default True
    Print progress messages.
log : gwaslab.Log
    Logging object.
**kwargs
    Additional styling options forwarded to the plot driver.

Returns
-------
matplotlib.figure.Figure
    The credible-set regional figure.
'''
        pipcs = pipcs_raw.copy()
        ## parameters ############################# 
        if xtick_chr_dict is None:         
                xtick_chr_dict = get_number_to_chr()
                
        style = set_plot_style(
                plot="plot_pipcs",
                fig_kwargs=fig_kwargs,
                save_kwargs=save_kwargs,
                save=save,
                title_kwargs=title_kwargs,
                fontsize=fontsize,
                fontfamily=font_family,
                verbose=verbose,
                log=log,
        )
        fig_kwargs = style["fig_kwargs"]
        save_kwargs = style.get("save_kwargs", {})
        title_kwargs = style.get("title_kwargs", {})
        fontsize = style["fontsize"]
        font_family = style["font_family"]
        scatter_kwargs =   _extract_kwargs("scatter", dict(), locals())

        region_marker_shapes = ['X', 'o', '^', 's', 'D', '*', 'P',  'h', '8']
        region_ld_colors_m = ["grey","#E51819","green","#F07818","#AD5691","yellow","purple"]
        
        if region is not None:
                ## filter data #############################
                pipcs = filter_region(pipcs, region=region if isinstance(region, str) else format_region(*region), log=log, verbose=verbose)
                log.write(" -Loading PIP and CS for variants in the region :{}".format(region))
        
        if locus is not None:
                pipcs = pipcs.loc[pipcs["LOCUS"] == locus,:].copy()
                log.write(" -Loading PIP and CS for variants in the locus :{}".format(region))
                if region is None:
                        region = (pipcs[chrom].iloc[0],pipcs[pos].min(),pipcs[pos].max())
                        log.write(" -Extracted region:{}".format(region))
        if onlycs ==True:
                pipcs = pipcs.loc[pipcs[cs]>0,:]
                log.write(" -Loading only variants in CS...")

        pipcs[cs] = pipcs[cs].astype("string")

        ## figure and ax ############################# 
        if figax is not None:
                ax=figax[1]
                fig=figax[0]
        else:
                fig, ax = plt.subplots(**fig_kwargs)

        # assign i
        pipcs,chrom_df=_quick_assign_i_with_rank(pipcs,  chrpad=0.00, 
                                                use_rank=False, 
                                                chrom="CHR",pos="POS",
                                                drop_chr_start=False,
                                                _posdiccul=_posdiccul)
        
        pipcs = pipcs.sort_values(by=cs,ascending=True)

        ## plot ##########################################
        scatter_kwargs["markers"]= {m:region_marker_shapes[i] for i,m in enumerate(pipcs[cs].unique())}
        palette = sns.color_palette(region_ld_colors_m,n_colors=pipcs[cs].nunique()) 
        edgecolor="none"
        
        if cs_category in pipcs.columns:
                cs_category_dic = pipcs.loc[~pipcs[cs_category].isna(), [cs, cs_category]].drop_duplicates().set_index(cs).to_dict()
                

        # Handle both integer and list/tuple marker_size
        if isinstance(marker_size, (list, tuple)):
            marker_s = marker_size[1]
        else:
            marker_s = marker_size
        
        plot = sns.scatterplot(data=pipcs,
                        x="i",
                        y=pip,
                        hue=cs,
                        edgecolor=edgecolor,
                        palette=palette, 
                        style=cs,
                        s=marker_s,
                        ax=ax,
                        **scatter_kwargs)
        
        region_step=21
        region_ticks = list(map('{:.3f}'.format,np.linspace(region[1], region[2], num=region_step).astype("int")/1000000)) 
        
        most_left_snp      = pipcs["i"].idxmin()
        # distance between leftmost variant position to region left bound
        i_pos_offset = pipcs.loc[most_left_snp,"i"] - pipcs.loc[most_left_snp,pos]
        ax.set_xticks(np.linspace(i_pos_offset+region[1], i_pos_offset+region[2], num=region_step))
        ax.set_xticklabels(region_ticks,rotation=45)
        xlabel = "Chromosome "+str(region[0])+" (MB)"
        ax.set_xlabel(xlabel,fontsize=fontsize,family=font_family)
        
        # Set xlim based on region
        if region is not None:
            ax.set_xlim(i_pos_offset + region[1], i_pos_offset + region[2])

        # process legend
        handles, labels = ax.get_legend_handles_labels()
        new_labels = []
        new_handles = []
        ncol = len(labels)

        ax.tick_params(axis='y', 
                        labelsize=fontsize,
                        labelfontfamily=font_family) 
        
        for i,label in enumerate(labels):
                if label in [str(j) for j in range(1,10)]:
                        if cs_category in pipcs.columns:
                                new_labels.append("#{} - {}".format(labels[i],cs_category_dic[cs_category][label]) ) 
                        else:
                                new_labels.append("#"+labels[i])
                        new_handles.append(handles[i])
        
        
        ax.legend(labels =new_labels,  
                  handles=new_handles, 
                  loc="upper right", 
                  bbox_to_anchor=(0.995, 0.995), 
                  ncol=1, 
                  markerfirst=False,
                  scatterpoints=1, 
                  title=legend_title, 
                  title_fontproperties={"size":fontsize,"family":font_family},
                  prop={"size":fontsize,"family":font_family},
                  frameon=False)

        # Add title if provided
        if title is not None:
            title_fontsize = title_kwargs.get("fontsize", fontsize + 3)
            title_fontfamily = title_kwargs.get("family", font_family)
            title_pad = title_kwargs.get("pad", 1.08)
            fig.suptitle(title, 
                        fontsize=title_fontsize,
                        family=title_fontfamily,
                        y=title_pad,
                        **{k: v for k, v in title_kwargs.items() if k not in ["fontsize", "family", "pad"]})

        # Save figure if requested
        save_figure(fig=fig, save=save, keyword="pipcs", save_kwargs=save_kwargs, log=log, verbose=verbose)

        return fig


# --------------------------------------------------------------------------- v5
# ``_plot_cs`` above is the v4 panel still drawn by plots/stacked_panel.py and
# plots/stacked_regional.py (removed with them in §8 step 8b.3). ``plot_pipcs`` below is
# the v5 L3 plot of ``Sumstats.plot_pipcs``: prepare (prepare/credible_sets.py) -> draw.

def plot_pipcs(pipcs: pd.DataFrame, *, region=None, locus=None, style="academic", style_overrides=None):
    """Regional plot of fine-mapping PIPs, coloured by credible set.

    Parameters
    ----------
    pipcs : DataFrame
        ``CHR``, ``POS``, ``PIP``, ``CREDIBLE_SET_INDEX`` (``LOCUS``, ``CS_CATEGORY``
        optional).
    region : (chr, start, end), optional
        Window to draw.
    locus : str, optional
        ``LOCUS`` value to draw (its span when ``region`` is omitted).
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    from gwaslab.viz.layout.figure import make_figure
    from gwaslab.viz.prepare.credible_sets import pip_points
    from gwaslab.viz.themes import resolve_style, style_context

    st = resolve_style(style, style_overrides)
    pts, (chrom, start, end) = pip_points(pipcs, region=region, locus=locus)
    sc = st.section("scatter")
    palette = st["palette"]
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=0.4)
        for cs, g in pts.groupby("CS"):
            label = None
            if cs > 0:
                label = f"#{cs}"
                if "CS_CATEGORY" in g.columns and g["CS_CATEGORY"].notna().any():
                    label += f" - {g['CS_CATEGORY'].dropna().iloc[0]}"
            ax.scatter(g["POS"] / 1e6, g["PIP"], s=(st["highlight.size"] if cs > 0 else sc["size"]) ** 2,
                       c=palette[(cs - 1) % len(palette)] if cs > 0 else st["chromosome.colors"][1],
                       marker=sc["marker"], linewidths=sc["edgewidth"], rasterized=sc["rasterized"],
                       label=label, zorder=3 if cs > 0 else 2)
        ax.set_xlim(start / 1e6, end / 1e6)
        ax.set_ylim(-0.02, 1.05)
        ax.set_xlabel(f"Chromosome {chrom} (Mb)")
        ax.set_ylabel("PIP")
        if (pts["CS"] > 0).any():
            ax.legend(title="Credible set", loc="upper right")
    return fig
