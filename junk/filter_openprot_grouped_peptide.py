import os
from pathlib import Path
import re
import pandas as pd

# TODO: Find a more robust way to deal with the output file names
INFILE = snakemake.input['csv']
GROUPWALK_ALL = [file_ for file_ in snakemake.output['groupwalk'] if 'all_' in file_][0]
GROUPWALK_CANON =  [file_ for file_ in snakemake.output['groupwalk'] if 'canonical_' in file_][0]
GROUPWALK_NONCANON = [file_ for file_ in snakemake.output['groupwalk'] if 'noncanonical_' in file_][0]
GROUPWISE_ALL = [file_ for file_ in snakemake.output['groupwise'] if 'all_' in file_][0]
GROUPWISE_CANON = [file_ for file_ in snakemake.output['groupwise'] if 'canonical_' in file_][0]
GROUPWISE_NONCANON = [file_ for file_ in snakemake.output['groupwise'] if 'noncanonical_' in file_][0]

# Make sure filename were successfuly attributed
for file_ in [GROUPWALK_ALL, GROUPWALK_CANON, GROUPWALK_NONCANON, GROUPWISE_ALL, GROUPWISE_CANON, GROUPWISE_NONCANON]:
    if file_ == '':
        raise ValueError("Something went wrong with the file names")

def check_df(df, cat):
    if df.shape[0] == 0:
        raise ValueError(f"{cat} Dataframe is empty")

# Read data
with open(INFILE, "r") as f:
    sep = "(?<!'),"
    df = pd.read_csv(f, sep=sep, engine="python")

# Clean data from double quotes
df.columns = [colname.strip("\"") for colname in df.columns]
df = df.apply(lambda x: x.str.strip("\"") if x.dtype == "object" else x)

# Remove contaminants
df = df[df.isCanonical != "Contam"]

# Write groupwise data
# Get best PSM for each peptide
df['groupwise_qvalue'] = pd.to_numeric(df['groupwise_qvalue'])
idx = df.groupby("database_peptide")['groupwise_qvalue'].idxmax()
best_peptides = df.loc[idx]

with open(GROUPWISE_ALL, "w") as f:
    # Filter out non relevant column and save to tsv
    tmp_df = best_peptides[['database_peptide', 'groupwise_qvalue', 'psm_score']]
    tmp_df.columns = ['peptide', 'q_value', 'score']
    check_df(tmp_df, "all groupwise")
    tmp_df.to_csv(f, sep="\t", index=False)
    
with open(GROUPWISE_CANON, 'w') as f:
    tmp_df = best_peptides[best_peptides['isCanonical'] == 'Canon']
    tmp_df = tmp_df[['database_peptide', 'groupwise_qvalue', 'psm_score']]
    tmp_df.columns = ['peptide', 'q_value', 'score']
    check_df(tmp_df, "canonical groupwise")
    tmp_df.to_csv(f, sep="\t", index=False)
    
with open(GROUPWISE_NONCANON, 'w') as f:
    tmp_df = best_peptides[best_peptides['isCanonical'] == 'NonCanon']
    tmp_df = tmp_df[['database_peptide', 'groupwise_qvalue', 'psm_score']]
    tmp_df.columns = ['peptide', 'q_value', 'score']
    check_df(tmp_df, "noncanonical groupwise")
    tmp_df.to_csv(f, sep="\t", index=False)


# Write groupwalk data
# Get best PSM for each peptide
df['GroupWalk_q'] = pd.to_numeric(df['GroupWalk_q'])
idx = df.groupby("database_peptide")['GroupWalk_q'].idxmax()
best_peptides = df.loc[idx]

with open(GROUPWALK_ALL, "w") as f:
    # Filter out non relevant column and save to tsv
    tmp_df = best_peptides[['database_peptide', 'GroupWalk_q', 'psm_score']]
    tmp_df.columns = ['peptide', 'q_value', 'score']
    check_df(tmp_df, "all groupwalk")
    tmp_df.to_csv(f, sep="\t", index=False)
    
with open(GROUPWALK_CANON, 'w') as f:
    tmp_df = best_peptides[best_peptides['isCanonical'] == 'Canon']
    tmp_df = tmp_df[['database_peptide', 'GroupWalk_q', 'psm_score']]
    tmp_df.columns = ['peptide', 'q_value', 'score']
    check_df(tmp_df, "canonical groupwalk")
    tmp_df.to_csv(f, sep="\t", index=False)
    
with open(GROUPWALK_NONCANON, 'w') as f:
    tmp_df = best_peptides[best_peptides['isCanonical'] == 'NonCanon']
    tmp_df = tmp_df[['database_peptide', 'GroupWalk_q', 'psm_score']]
    tmp_df.columns = ['peptide', 'q_value', 'score']
    check_df(tmp_df, "noncanonical groupwalk")
    tmp_df.to_csv(f, sep="\t", index=False)