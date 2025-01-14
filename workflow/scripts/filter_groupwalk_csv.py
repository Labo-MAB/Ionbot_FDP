import os
from pathlib import Path
import re
import pandas as pd


INFILE = snakemake.input['csv']
OUTFILE = snakemake.output['tsv']

with open(INFILE, "r") as f:
    sep = "(?<!'),"
    df = pd.read_csv(f, sep=sep, engine="python")

# Clean data from double quotes
df.columns = [colname.strip("\"") for colname in df.columns]
df = df.apply(lambda x: x.str.strip("\"") if x.dtype == "object" else x)

# Get best PSM for each peptide
df['custom_q'] = pd.to_numeric(df['custom_q'])
idx = df.groupby("database_peptide")['custom_q'].idxmax()
best_peptides = df.loc[idx]

# Filter out non relevant column and save to tsv
best_peptides = best_peptides[['database_peptide', 'custom_q', 'psm_score']]
best_peptides.columns = ['peptide', 'q_value', 'score']

with open(OUTFILE, "w") as f:
    best_peptides.to_csv(f, sep="\t", index=False)