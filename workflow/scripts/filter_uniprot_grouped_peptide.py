import os
from pathlib import Path
import re
import pandas as pd

# TODO: Find a more robust way to deal with the output file names
INFILE = snakemake.input['csv']
GROUPWALK = snakemake.output['groupwalk']
GROUPWISE = snakemake.output['groupwise']

# Read data
with open(INFILE, "r") as f:
    sep = "(?<!'),"
    df = pd.read_csv(f, sep=sep, engine="python")

# Clean data from double quotes
df.columns = [colname.strip("\"") for colname in df.columns]
df = df.apply(lambda x: x.str.strip("\"") if x.dtype == "object" else x)

# Remove contaminants
df = df[df.isCanonical != "Contam"]

# Get best PSM for each peptide (groupwise fdr approach)
df['groupwise_qvalue'] = pd.to_numeric(df['groupwise_qvalue'])
idx = df.groupby("database_peptide")['groupwise_qvalue'].idxmax()
best_peptides = df.loc[idx]

with open(GROUPWISE, "w") as f:
    # Filter out non relevant column and save to tsv
    tmp_df = best_peptides[['database_peptide', 'groupwise_qvalue', 'psm_score']]
    tmp_df.columns = ['peptide', 'q_value', 'score']
    tmp_df.to_csv(f, sep="\t", index=False)


# Get best PSM for each peptide (groupwalk fdr approach)
df['GroupWalk_q'] = pd.to_numeric(df['GroupWalk_q'])
idx = df.groupby("database_peptide")['GroupWalk_q'].idxmax()
best_peptides = df.loc[idx]

with open(GROUPWALK, "w") as f:
    # Filter out non relevant column and save to tsv
    tmp_df = best_peptides[['database_peptide', 'GroupWalk_q', 'psm_score']]
    tmp_df.columns = ['peptide', 'q_value', 'score']
    tmp_df.to_csv(f, sep="\t", index=False)