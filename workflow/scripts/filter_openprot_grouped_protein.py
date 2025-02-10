import os
from pathlib import Path
import re
import pandas as pd

# TODO: Find a more robust way to deal with the output file names
INFILE = snakemake.input['csv']
OUTPUTS = {
    'groupwalk': {
        'all': [file_ for file_ in snakemake.output['groupwalk'] if 'all_' in file_][0],
        'canon': [file_ for file_ in snakemake.output['groupwalk'] if 'canonical_' in file_][0],
        'noncanon': [file_ for file_ in snakemake.output['groupwalk'] if 'noncanonical_' in file_][0]
    },
    'groupwise': {
        'all': [file_ for file_ in snakemake.output['groupwise'] if 'all_' in file_][0],
        'canon': [file_ for file_ in snakemake.output['groupwise'] if 'canonical_' in file_][0],
        'noncanon': [file_ for file_ in snakemake.output['groupwise'] if 'noncanonical_' in file_][0]
    }
}

q_value_col = {
    'groupwalk': 'GroupWalk_q',
    'groupwise': 'groupwise_qvalue'
}            

# Make sure filename were successfuly attributed
for file_ in [GROUPWALK_ALL, GROUPWALK_CANON, GROUPWALK_NONCANON, GROUPWISE_ALL,
              GROUPWISE_CANON, GROUPWISE_NONCANON]:
    if file_ == '':
        raise ValueError("Something went wrong with the file names")

def check_df(df, cat):
    if df.shape[0] == 0:
        raise ValueError(f"{cat} Dataframe is empty")

# Read data
with open(INFILE, "r") as f:
    sep = ',(?!.*")'
    df = pd.read_csv(f, sep=sep, engine="python")

# Clean data from double quotes
df.columns = [colname.strip("\"") for colname in df.columns]
df = df.apply(lambda x: x.str.strip("\"") if x.dtype == "object" else x)

# Remove contaminants and decoys
df = df[df.proteins.str.contains("CONTAMINANT") == False]
df = df[df.proteins.str.contains("decoy_") == False]

# Write files
for approach, files in OUTPUTS.items():
    q_col = q_value_col[approach]
        
        # Write all proteins identified
        with open(files['all'], 'w') as f:
            tmp_df = df[['proteins', q_col, 'psm_score']]
            tmp_df.columns = ['protein', 'q_value', 'score']
            tmp_df.to_csv(f, sep='\t', index=False)
            
        # Write canonical proteins identified
        with open(files['canon'], 'w') as f:
            tmp_df = df[df.FDRGroup == 'Canon']
            tmp_df = tmp_df[['proteins', q_col, 'psm_score']]
            tmp_df.columns = ['protein', 'q_value', 'score']
            tmp_df.to_csv(f, sep='\t', index=False)
            
        # Write noncanonical proteins identified
        with open(files['noncanon'], 'w') as f:
            tmp_df = df[df.FDRGroup == 'NonCanon']
            tmp_df = tmp_df[['proteins', q_col, 'psm_score']]
            tmp_df.columns = ['protein', 'q_value', 'score']
            tmp_df.to_csv(f, sep='\t', index=False)
