"""
Plot the FDP estimation for the different peptide subsets for each datasets
"""

import os
from collections import defaultdict
import math
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from utils import plot_fdp, get_stats


INFILES = snakemake.input["fdp"]
AVG_FDP = snakemake.output["avg_fdp"]
QC = snakemake.output["qc"]
STATS_CSV = snakemake.output["stats_csv"]
PXD = list(snakemake.params["pxd"].keys())
APPROACH = snakemake.wildcards["approach"]
GROUP_TYPE = snakemake.wildcards["group_type"]
SEARCH_TYPE = snakemake.wildcards["search_type"]

groups = ["canonical", "noncanonical"]

run_results = defaultdict(lambda: defaultdict(lambda: defaultdict(pd.DataFrame)))

# Extract data
for pxd in PXD:
    pxd_files = [f for f in INFILES if pxd in f]
    for group in groups:
        # Get all files for the given PXD
        files = [f for f in pxd_files if group in f]

        if len(files) == 0:
            raise ValueError(f"No files found for PXD {pxd}")

        for file_ in files:
            run_name = os.path.basename(file_).split(".")[0]

            with open(file_, "r", encoding="utf-8") as f:
                df = pd.read_csv(f, sep=",")
                df[["q_value", "lower_bound_fdp", "paired_fdp"]] *= 100
                df = df[df["q_value"] <= 10]
                run_results[pxd][group][run_name] = df

group_mapper = {
    "canonical": "Peptides of canonical proteins",
    "noncanonical": "Non-canonical peptides",
}
fig, axes = plt.subplots(len(PXD), len(groups), figsize=(5 * len(groups), 5 * len(PXD)))

# List to hold the stats at 1% FDR for each database-dataset. Will be concat later
stats_series = []

# Plot average FDP for all PXD and groups combinations
for i, pxd in enumerate(PXD):
    for j, group in enumerate(groups):
        master_df = (
            pd.concat(run_results[pxd][group].values())
            .sort_values("q_value")
            .reset_index()
        )

        ax = axes[i, j]
        title = group_mapper[group] if i == 0 else None
        row_title = pxd if j == len(groups) - 1 else None
        add_xlabel = True if i == len(PXD) - 1 else False
        add_ylabel = True if j == 0 else False
        
        #do plot avaraged by default rolling_window
        stats = plot_fdp(
            master_df,
            title=title,
            row_title=row_title,
            plot_mean=True,
            plot_std=True,
            add_xlabel=add_xlabel,
            add_ylabel=add_ylabel,
            axe=ax,
        )

        # Update stats list
        stats.update({"approach": APPROACH, "dataset": pxd, "subset": group})
        stats_series.append(pd.Series(stats))

title = APPROACH.replace("_", " ").capitalize() + " q-values"
fig.suptitle(title, y=0.93, fontsize=20, fontweight="bold")
ax.legend(loc="lower center", bbox_to_anchor=(-0.5, -0.2), ncol=3)
fig.savefig(AVG_FDP)

# Concat all stats in a df and save to csv
stats_df = pd.concat(stats_series, axis=1).transpose()
stats_df["search_type"] = SEARCH_TYPE
stats_df["group_type"] = GROUP_TYPE
stats_df["approach"] = APPROACH

with open(STATS_CSV, "w") as f:
    stats_df.to_csv(f)

# Plot FDP for each individual run:
with PdfPages(QC) as pdf:
    for pxd in PXD:
        for group in groups:
            # Get the number of rows and columns (depending on the number of samples)
            n_plots = len(run_results[pxd][group])
            nrow = math.ceil(n_plots / 2) if n_plots > 4 else n_plots
            ncol = 2 if n_plots > 4 else 1
            if ncol == 1:
                ax_loc = list(range(nrow))
            else:
                ax_loc = [(i, j) for i in range(nrow) for j in range(ncol)]

            # Make fig and fill axes
            fig, axes = plt.subplots(nrow, ncol, figsize=(8 * ncol, 5 * nrow))
            for (run, df), loc in zip(sorted(run_results[pxd][group].items()), ax_loc):
                if type(loc) is int:
                    ax = axes[loc]
                    ylabel = True
                else:
                    i, j = loc
                    ax = axes[i, j]
                    ylabel = True if j == 0 else False

                xlabel = True if i == nrow - 1 else False
                plot_fdp(df, title=run, axe=ax, add_xlabel=xlabel, add_ylabel=ylabel, rolling_window=None)

            fig.suptitle(f"{pxd} - {group_mapper[group]}", y=0.93, fontsize=20)
            legend_x = -0.2 if ncol == 2 else 0.5
            ax.legend(loc="lower center", bbox_to_anchor=(legend_x, -0.35), ncol=3)

            pdf.savefig(fig, bbox_inches="tight")
