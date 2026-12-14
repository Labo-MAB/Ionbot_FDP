"""
This module contains functions used to plot the FDP metrics for the different
datasets and databases.
"""

import matplotlib.pyplot as plt
import matplotlib.ticker as mtick
import re
import seaborn as sns
import pandas as pd
import numpy as np
import math


# Size of the rolling window used in average_runs() and get_std_bound()
ROLLING_WINDOW = 250
WINDOW_FACTOR = 0.005
MIN_WINDOW = 10

# Colors used in plot_fdp()
COLORS = {
    "lower": {
        "line": (139 / 255, 91 / 255, 143 / 255),
        "between": (139 / 255, 91 / 255, 143 / 255, 0.35),
    },
    "paired": {
        "line": (114 / 255, 182 / 255, 171 / 255),
        "between": (114 / 255, 182 / 255, 171 / 255, 0.35),
    },
}

#Colors used for plot_subsets_n()
COLORS_SUB=['#fb8500','#8ecae6']

def average_runs(df,rolling_window):
    """Use a rolling window to average the FDP metrics across all runs of the
    given dataset"""

    # Make sure df is sorted
    df = df.sort_values("q_value").reset_index()

    cols = ["combined_fdp", "lower_bound_fdp", "paired_fdp", "q_value"]
    averaged_df = df[cols].rolling(window=rolling_window).mean()
    averaged_df["peptide"] = df.peptide
    averaged_df["score"] = df.score
    averaged_df["psm_score"] = df.psm_score
    return averaged_df


def get_std_bound(df,rolling_window):
    """Use a rolling window to calculate the standard deviation of the FDP metrics
    across all runs of the given dataset"""

    # Make sure df is sorted
    df = df.sort_values("q_value").reset_index()

    # Get std
    cols = ["combined_fdp", "lower_bound_fdp", "paired_fdp", "q_value"]
    return df[cols].rolling(window=rolling_window).std()


def get_stats(df, colname, annotation_txt):
    "Count the number of identified peptides or proteins at the 1% FDR"
    if annotation_txt:
        print("Annotation file is provided. Removing entrapment peptides for rank estimation.")
        ann_df = pd.read_csv(annotation_txt, sep="\t")
        # Annotate the peptides type
        df = df.merge(ann_df, how="left", left_on=colname, right_on="sequence")
        del ann_df
        # Remove entrapment peptides
        df2 = df[(df.peptide_type != "p_target")]
    else:
        print("Annotation file is NOT provided. Entrapment peptides are retained for rank estimation.")

    # Number of peptides discovered at 1% FDR (no duplicate peptides)
    idx_1fdr = df.index[df["q_value"] <= 1]
    count_1fdr = df[colname][idx_1fdr].unique().shape[0]

    if idx_1fdr.size != 0:
        stats = {
            "Total discoveries": count_1fdr,
            "Lower bound": f"{df['lower_bound_fdp'][idx_1fdr[-1]]:.2f}%",
            "Paired method": f"{df['paired_fdp'][idx_1fdr[-1]]:.2f}%",
        }
    else:
        stats = {
            "Total discoveries": count_1fdr,
            "Lower bound": "0.00%",
            "Paired method": "0.00%",
        }

    # If annotation file is available than select threshold excluding entrapment peptides
    df3 = df2.copy() if annotation_txt else df.copy()
    # get ranks of psm_score
    df3["rank"] = df3["psm_score"].rank(method="dense", ascending=False)

    # Number of peptides discovered at 1% FDR
    idx_1fdr2 = df3.index[df3["q_value"] <= 1]
    # get threshold 
    min_score_FDR_cutoff = df3["rank"][idx_1fdr2].max()
    idx_fdr_msc = df3.index[df3["rank"] <= min_score_FDR_cutoff]
    count_fdr_msc = df3[colname][idx_fdr_msc].unique().shape[0]
    min_score_engine_fdr = df3["psm_score"][idx_fdr_msc].min()

    if idx_1fdr2.size != 0:
        stats.update( {
            "Total target discoveries 1% FDR": count_fdr_msc,
            "Lower bound 1% FDR": f"{df3['lower_bound_fdp'][idx_fdr_msc[-1]]:.2f}%",
            "Paired method 1% FDR": f"{df3['paired_fdp'][idx_fdr_msc[-1]]:.2f}%",
            "Max rank 1% FDR": min_score_FDR_cutoff,
            "Min search engine score 1% FDR": min_score_engine_fdr,
        } )
    else:
        stats.update( {
            "Total target discoveries 1% FDR": count_fdr_msc,
            "Lower bound 1% FDR": "0.00%",
            "Paired method 1% FDR": "0.00%",
            "Max rank 1% FDR": min_score_FDR_cutoff,
            "Min search engine score 1% FDR": min_score_engine_fdr,
        } )
    
        
    # Number of peptides discovered at 1% paired FDP
    idx_1fdp = df3.index[df3["paired_fdp"] <= 1]
    # get threshold 
    min_score_FDP_cutoff = df3["rank"][idx_1fdp].max()
    idx_fdp_msc = df3.index[df3["rank"] <= min_score_FDP_cutoff]
    count_fdp_msc = df3[colname][idx_fdp_msc].unique().shape[0]
    min_score_engine_fdp = df3["psm_score"][idx_fdp_msc].min()
    #Note: when samples are analysed separatly by FDRBench but together with this function - the output may be invalid.

    if idx_1fdp.size != 0:
        stats.update( {
            "Total target discoveries 1% paired FDP": count_fdp_msc,
            "Lower bound 1% paired FDP": f"{df3['lower_bound_fdp'][idx_fdp_msc[-1]]:.2f}%",
            "Paired method 1% paired FDP": f"{df3['paired_fdp'][idx_fdp_msc[-1]]:.2f}%",
            "Max rank 1% paired FDP": min_score_FDP_cutoff,
            "Min search engine score 1% paired FDP": min_score_engine_fdp,
        } )
    else:
        stats.update( {
            "Total target discoveries 1% paired FDP": count_fdp_msc,
            "Lower bound 1% paired FDP": "0.00%",
            "Paired method 1% paired FDP": "0.00%",
            "Max rank 1% paired FDP": min_score_FDP_cutoff,
            "Min search engine score 1% paired FDP": min_score_engine_fdp,
        } )
    
    return stats

def get_rolling_window(df, window_factor=WINDOW_FACTOR, min_window=MIN_WINDOW):
    rolling_window=int(math.ceil(window_factor * len(df)))
    rolling_window= min_window if rolling_window < min_window else rolling_window
    return rolling_window

def plot_fdp(
    df,
    title="",
    row_title=None,
    plot_mean=False,
    plot_std=False,
    axe=None,
    add_xlabel=True,
    add_ylabel=True,
    colname="peptide", 
    rolling_window=ROLLING_WINDOW,
    annotation_txt = None,
):
    "Plot the FDP metrics for the given dataframe"
    #if rolling_window is not defined, then select it according to set of rules
    if rolling_window is None:
        rolling_window = get_rolling_window(df)
        
    if plot_std:
        std = get_std_bound(df,rolling_window)  # plot std on raw df data (i.e. not averaged)
    if plot_mean:
        df = average_runs(df,rolling_window)

    if axe is None:
        fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    else:
        ax = axe

    stats = get_stats(df, colname, annotation_txt)

    # Plot results
    ax.plot(
        df["q_value"],
        df["lower_bound_fdp"],
        color=COLORS["lower"]["line"],
        label="Lower Bound",
    )
    ax.plot(
        df["q_value"],
        df["paired_fdp"],
        color=COLORS["paired"]["line"],
        label="Paired method",
    )
    ax.set_ylim(0, 11)
    ax.set_xlim(0, 10)

    if plot_std:
        if not plot_mean:
            raise ValueError("plot_std requires plot_mean to be True")

        ax.fill_between(
            df["q_value"],
            (df["paired_fdp"] + std["paired_fdp"] / 2),
            (df["paired_fdp"] - std["paired_fdp"] / 2),
            color=COLORS["paired"]["between"],
        )

        ax.fill_between(
            df["q_value"],
            (df["lower_bound_fdp"] + std["lower_bound_fdp"] / 2),
            (df["lower_bound_fdp"] - std["lower_bound_fdp"] / 2),
            color=COLORS["lower"]["between"],
        )

    # Remove top and right spines
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.yaxis.set_major_formatter(mtick.PercentFormatter())
    ax.xaxis.set_major_formatter(mtick.PercentFormatter())

    if add_xlabel:
        ax.set_xlabel("FDR threshold", fontsize=15)
    if add_ylabel:
        ax.set_ylabel("Estimated FDP", fontsize=15)

    ax.axline((0, 0), slope=1, color="grey")
    ax.axline((1, 0), (1, ax.get_ylim()[1]), color="grey", linestyle="--")

    # Add stats to figure
    stats_titles = ["Total discoveries", "Lower bound", "Paired method"] #Ignore others
    txt = "\n".join([f"{k}: {v}" for k, v in stats.items() if k in stats_titles])
    ax.text(1.15, 10.5, txt, va="top")

    if row_title is not None:
        ax.text(
            11.5, 5, row_title, rotation=90, fontsize=18, weight="bold", va="center"
        )

    if axe is None:
        if title is not None:
            fig.suptitle(title)
            fig.legend(loc="lower center", bbox_to_anchor=(0.5, -0.1), ncol=3)
            return fig, ax

    else:
        ax.set_title(title, fontsize=18, weight="bold")

    return stats

def identify_subset(string, subsets):
    """
    Identify which subset from the list appears in the given string.

    Parameters:
        string (str): The string to search in.
        subsets (list of str): List of subset names to look for.

    Returns:
        str or None: The matched subset name, or None if no match.
    """
    pattern = re.compile("|".join(subsets))
    match = pattern.search(string)
    return match.group() if match else None

def plot_comb_summary(data,id_vars,value_vars,n_row,n_col,suptitle,colum_cat,sharey):
    """
    Plot summary of distribution of FDP on FDR 1% cutoff across parameter combinations.
    """
    data=data.melt(id_vars=id_vars, value_vars=value_vars)
    fig, axes = plt.subplots(n_row,n_col,sharex=True,sharey=sharey,figsize=(9,4))
    fig.suptitle(suptitle)
    palette={value_vars[0]:COLORS["lower"]["line"],value_vars[1]:COLORS["paired"]["line"]}
    for i,search_type in enumerate(data.search_type.unique()):
        for j,colum_cat_ in enumerate(data[colum_cat].unique()):
            group=data.groupby(["search_type",colum_cat]).get_group((search_type,colum_cat_))
            sns.lineplot(ax=axes[i,j],data=group, x="approach", y="value", hue="variable", style="group_type", 
                         markers=True,err_style="bars", errorbar=("se", 2), palette=palette, legend=True if j==2 and i==0 else False)
            sns.despine()
            axes[i,j].axhline(y=1, color='dimgrey', linestyle='--',linewidth=1)
            axes[i,j].set_title(f"{search_type} {colum_cat_}")
            axes[i,j].set_ylabel("Estimated FDP")
            axes[i,j].set_xlabel("Filtering approach")

def plot_subsets_n(data,suptitle):
    """
    Plot number of identifications of each subset in each search_group, and approach combination. Identifications are summed across samples/datasets.
    """
    #sum datasest
    data=pd.DataFrame(data.groupby(['search_group', 'approach','subset'])['Total discoveries'].apply(sum)).reset_index()
    # Compute percentages per bar
    data['percent'] = data.groupby(['search_group', 'approach'])['Total discoveries'].transform(lambda x: x / x.sum() * 100)
    # Pivot for stacked bar plotting
    pivoted = data.pivot_table(index=['search_group', 'approach'], columns='subset', values=['Total discoveries', 'percent'], fill_value=0)
    # Prepare data for plotting
    search_groups = data['search_group'].unique()
    group_order = data['subset'].unique()
    
    fig, axes = plt.subplots(1, len(search_groups), figsize=(12, 3), sharey=True)
    fig.suptitle(suptitle)
    
    for ax, search_group in zip(axes, search_groups):
        #if "MassShift" in search_group: continue
        bar_data = pivoted.loc[search_group]
        bottom = [0] * len(bar_data)
    
        for i, group in enumerate(group_order):
            abs_vals = bar_data[('Total discoveries', group)]
            perc_vals = bar_data[('percent', group)]
            bars = ax.bar(bar_data.index, perc_vals, bottom=bottom, label=group, color=COLORS_SUB[i])
            sns.despine()
            # Annotate each subbar
            for j, (p, c, btm) in enumerate(zip(perc_vals, abs_vals, bottom)):
                #if p > 5:  # avoid cluttering small slices
                ax.text(j, btm + p / 2, f"{int(c)}\n({round(p,2)}%)", ha='center', va='center', fontsize=9, color='black')
            # Update bottom for stacking
            bottom = [btm + p for btm, p in zip(bottom, perc_vals)]
    
        ax.set_title(search_group)
        ax.set_ylim(0, 100)
        ax.set_ylabel('Percent')
        ax.set_xlabel('Subset')
        ax.set_xticks(range(len(bar_data)))
        ax.set_xticklabels(bar_data.index)
    
    # Legend and layout
    axes[1].legend(title='Group Type', bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.tight_layout()

def get_q_vertical(df,FDP_THRESH):
    """Select highest q-value, lower which there are no identifications with FDP >= FDP_THRESH %"""
    fdp_horizon=100; i=1; q_vertical=np.nan
    while i<len(df) and fdp_horizon>=FDP_THRESH:
        fdp_horizon=df.iloc[:-i].paired_fdp.max()
        q_vertical=df.iloc[:-i].q_value.max()
        i+=1 
    return q_vertical

def get_controled_q_vertical(df,FDP_THRESH, Q_min_THRESH, Q_max_THRESH):
    """Select lowest q-value (>Q_THRESH), lower which there are no identifications with FDP >= FDP_THRESH %"""
    df=df[df.paired_fdp==FDP_THRESH]; i=1; q_vertical=Q_max_THRESH
    while i<len(df) and q_vertical>Q_min_THRESH:
        fdp_horizon=df.iloc[:-i].paired_fdp.max()
        q_vertical=df.iloc[:-i].q_value.max()
        i+=1 
    if q_vertical==Q_min_THRESH:
        return Q_max_THRESH
    return q_vertical

#def get_q_fdp_firstids(df):
#    """Find the paired FDP of first identification"""
#    return df.paired_fdp.iloc[0]

def get_min_fdp(df):
    """Find lowest FDP"""
    return df.paired_fdp.min()

def plot_qval_thresholds(data,suptitle):
    """
    Plot selected q-value and coresponding FDP for samples/datasets.
    When q_sel is >= 1% , then the q_sel is smoothed (see get_qval_threshold.py)
    """
    # Force order
    order = list(data.search_type.unique())
    groups = sorted(data.groupby("search_type"), key=lambda g: order.index(g[0]))
    
    fig, axes = plt.subplots(
        nrows=1, ncols=len(groups), figsize=(6 * len(groups), 4), sharex=True, sharey=True
    )
    fig.suptitle(suptitle) #if no subset - all
    
    if len(groups) == 1:  # if only one group, axes is not iterable
        axes = [axes]

    markers={True:"s",False:"o"}
    
    for ax, (search_type, group) in zip(axes, groups):

        for marker_label, marker_group in group.groupby("fail_sel_cutoff"):
            x = marker_group.q_sel_final.to_numpy() #group.fdp_sel_q_min_controled.to_numpy() #x = group.fdp_sel_q_max_smooth.to_numpy() #x = group.q_sel.to_numpy()
            y = marker_group.fdp_final.to_numpy()
        
            ax.scatter(x, y, s=3, zorder=3 , color="blue", marker=markers[marker_label], label= "set stringent 0.1%" if marker_label else "set based on data")
    
        # Lines
        ax.axhline(5, color="red", linestyle="-", label="FDP 5%", zorder=2)
        ax.axvline(5, color="red", linestyle="--", label="q-value 5%", zorder=2)
    
        # Fill quadrants
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()
        ax.fill_between([xlim[0], 5], ylim[0], 5, color="green", alpha=0.1)
        ax.fill_between([5, xlim[1]], ylim[0], 5, color="yellow", alpha=0.1)
        ax.fill_between([xlim[0], xlim[1]], 5, ylim[1], color="orange", alpha=0.1)
    
        #ax.set_xlim(0, 100)  # limit x axis
        ax.set_ylabel("FDP cutoff or Minimal FDP")
        ax.set_xlabel("Selected q-value threshold (FDP <= 1% or set 0.1%)")
        ax.set_title(search_type)
        ax.legend(loc="upper right")
        
    plt.tight_layout()
    plt.show()