import os
from collections import defaultdict
import math
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from utils import plot_fdp


INFILES = snakemake.input['fdp']
AVG_FDP = snakemake.output['avg_fdp']
QC = snakemake.params['qc']
PXD = list(snakemake.params['samples'].keys())
APPROACH = snakemake.wildcards['approach']

groups = [
    f'all_{APPROACH}', f'canonical_{APPROACH}', f'noncanonical_{APPROACH}'
]

# Check if protein or peptide level
level = APPROACH.split('_')[1]

run_results = defaultdict(lambda: defaultdict(lambda: defaultdict(pd.DataFrame)))

# Extract data
for pxd in PXD:
    for group in groups:
        # Get all files for the given PXD
        files = [f for f in INFILES if f'/{group}/{pxd}' in f]
        
        if len(files) == 0:
            raise ValueError(f"No files found for PXD {pxd}")
        
        for file_ in files:
            run_name = os.path.basename(file_).split('.')[0]
            
            with open(file_, 'r') as f:
                df = pd.read_csv(f, sep=',')
                df[['q_value', 'lower_bound_fdp', 'paired_fdp']] *= 100
                df = df[df['q_value'] <= 10]
                run_results[pxd][group][run_name] = df

group_mapper = {
    f'all_{APPROACH}': f'All {level}s',
    f'canonical_{APPROACH}': f'Canonical {level}s',
    f'noncanonical_{APPROACH}': f'Non-canonical {level}s'
}
fig, axes = plt.subplots(
    len(PXD), len(groups), figsize=(5*len(PXD), 5*len(groups))
)

# Plot average FDP for all PXD and groups combinations
for i, pxd in enumerate(PXD):
    for j, group in enumerate(groups):
            
        master_df = pd.concat(run_results[pxd][group].values()).sort_values('q_value').reset_index()

        ax = axes[i, j]
        title = group_mapper[group] if i == 0 else None
        row_title = pxd if j == len(groups)-1 else None
        add_xlabel = True if i == len(PXD)-1 else False
        add_ylabel = True if j == 0 else False

        plot_fdp(master_df,
                 title=title,
                 row_title=row_title,
                 plot_mean=True,
                 plot_std=True,
                 add_xlabel=add_xlabel,
                 add_ylabel=add_ylabel,
                 axe=ax)

title = APPROACH.replace('_', ' ').capitalize() + ' q-values'
fig.suptitle(title, y=0.93, fontsize=20, fontweight='bold')
ax.legend(loc='lower center', bbox_to_anchor=(-0.5, -0.2), ncol=3)
fig.savefig(AVG_FDP)

# Plot FDP for each individual run:
with PdfPages(QC) as pdf:
    for pxd in PXD:
        for group in groups:
            
            # Get the number of rows and columns (depending on the number of samples)
            n_plots = len(run_results[pxd][group])
            nrow = math.ceil(n_plots/2) if n_plots > 4 else n_plots
            ncol = 2 if n_plots > 4 else 1
            if ncol == 1:
                ax_loc = list(range(nrow))
            else:
                ax_loc = [(i, j) for i in range(nrow) for j in range(ncol)]

            # Make fig and fill axes
            fig, axes = plt.subplots(nrow, ncol,figsize=(8*ncol, 5*nrow))
            for (run, df), loc in zip(sorted(run_results[pxd][group].items()), ax_loc):
                if type(loc) == int:
                    ax = axes[loc]
                    ylabel = True
                else:
                    i, j = loc
                    ax = axes[i, j]
                    ylabel = True if j == 0 else False
                
                xlabel = True if i == nrow-1 else False
                plot_fdp(df,
                        title=run,
                        axe=ax,
                        add_xlabel=xlabel,
                        add_ylabel=ylabel)
            
            fig.suptitle(f"{pxd} - {group_mapper[group]}", y=0.93, fontsize=20)
            legend_loc = (
                -0.2 if ncol == 2 else 0.5,
                -0.25
            )
            ax.legend(loc='lower center', bbox_to_anchor=legend_loc, ncol=3)
            
            pdf.savefig(fig, bbox_inches='tight')