import os
from collections import defaultdict
import math
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from utils import plot_fdp

INFILES = snakemake.input['fdp']
PLOT = snakemake.output['plot']
QC = snakemake.params['qc']
PXD = list(snakemake.params['samples'].keys())
APPROACH = snakemake.wildcards['approach']

run_results = defaultdict(lambda: defaultdict(pd.DataFrame))

for pxd in PXD:
    for db in DB:
        file_ = [f for f in INFILES if pxd in f and db in f]
        
        if len(file_) != 1:
            raise ValueError(f"Expected 1 file for PXD {pxd} and DB {db}, got {len(file_)}")
        
        with open(file_, 'r') as f:
            df = pd.read_csv(f, sep=',')
            df[['q_value', 'lower_bound_fdp', 'paired_fdp']] *= 100
            df = df[df['q_value'] <= 10]
            run_results[pxd][db] = df
            

db_mapper = {
    'canon': 'SwissProt',
    'trembl': 'Trembl',
    'open': 'OpenProt'
}

fig, axes = plt.subplots(len(PXD), len(DB), figsize=(5*len(PXD), 5*len(DB)))

# Plot average FDP for all PXD and DB combinations
for i, pxd in enumerate(PXD):
    for j, db in enumerate(DB):
            
        ax = axes[i, j]
        title = db_mapper[db] if i == 0 else None
        row_title = pxd if j == len(DB)-1 else None
        add_xlabel = True if i == len(PXD)-1 else False
        add_ylabel = True if j == 0 else False

        plot_fdp(master_df,
                 colname='protein',
                 title=title,
                 row_title=row_title,
                 plot_mean=False,
                 plot_std=False,
                 add_xlabel=add_xlabel,
                 add_ylabel=add_ylabel,
                 ax=ax)

ax.legend(loc='lower center', bbox_to_anchor=(0.5, -0.5), ncol=3)
fig.savefig(PLOT, bbox_inches='tight')
