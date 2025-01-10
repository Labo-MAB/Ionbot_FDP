import os
import re
import pandas as pd

INFILE = snakemake.input['csv']
OUTDIR = snakemake.params['dir_']
DB = snakemake.params['db']
PRIDE = snakemake.params['pride']

with open(FILE, "r") as f:
    sep = "(?<!'),"
    df = pd.read_csv(f, sep=sep, engine="python")

# Clean data from double quotes
df.columns = [colname.strip("\"") for colname in df.columns]
df = df.apply(lambda x: x.str.strip("\"") if x.dtype == "object" else x)

# Filter out non relevant column and save to tsv (one file per run)
col = ['database_peptide', 'custom_q', 'psm_score']
for file_name in df.spectrum_file.unique():
    run_id = os.path.basename(file_name).split(".")[0]
    run_df = df[df.spectrum_file == file_name][col]

    outfile = os.path.join(OUTDIR, f"{DB}-{run_id}.tsv")
    with open(outfile, "w") as f:
        run_df.to_csv(f, sep="\t", index=False)