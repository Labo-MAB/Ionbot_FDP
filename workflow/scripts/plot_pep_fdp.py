import glob
from collections import defaultdict
import re
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from utils import plot_fdp


INFILES = snakemake.input['fdp']
AVG_FDP = snakemake.output['avg_fdp']
QC = snakemake.params['qc']
PXD = snakemake.wildcards['pride_id']
DB = snakemake.wildcards['database']

# INFILES = glob.glob('/home/francis/Documents/Projects/Ionbot/results/PXD002057/peptide/fdp-canon-*csv')
# AVG_FDP = '../../results/figures/fdp-PXD002057-pep-canon.svg'
# QC = '../../results/figures/fdp-PXD002057-pep-canon.pdf'
# PXD = 'PXD002057'
# DB = 'canon'

run_results = defaultdict(pd.DataFrame)

pat = re.compile(rf'(?<=fdp-{DB}-).*(?=\.csv)')

for file_ in INFILES:
    run_name = pat.search(file_).group()
    
    with open(file_, 'r') as f:
        df = pd.read_csv(f, sep=',')
        df = df[df['q_value'] <= 0.1]
        run_results[run_name] = df

# Plot average FDP of all runs
master_df = pd.concat(run_results.values()).sort_values('q_value').reset_index()
master_df[['combined_fdp', 'lower_bound_fdp', 'paired_fdp', "q_value"]] *= 100


title = f'FDP estimation of {PXD}'
fig, ax = plot_fdp(master_df, title=title, plot_mean=True, plot_std=True)
fig.savefig(AVG_FDP)


with PdfPages(QC) as pdf:
    for run, df in sorted(run_results.items()):
        title = f'FDP estimation of {PXD} - {run}'
        fig, ax = plot_fdp(df, title=title)
        pdf.savefig(fig, bbox_inches='tight')