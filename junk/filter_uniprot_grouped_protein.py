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
    sep = ',(?!.*")'
    df = pd.read_csv(f, sep=sep, engine="python")
    
# Clean data from double quotes
df.columns = [colname.strip("\"") for colname in df.columns]
df = df.apply(lambda x: x.str.strip("\"") if x.dtype == "object" else x)

# Remove contaminants and decoys
df = df[df.proteins.str.contains("CONTAMINANT") == False]
df = df[df.proteins.str.contains("decoy_") == False]

with open(GROUPWISE, 'w') as f:
    tmp_df = df[['proteins', 'groupwise_qvalue', 'psm_score']]
    tmp_df.columns = ['protein', 'q_value', 'score']
    tmp_df.to_csv(f, sep='\t', index=False)
    
with open(GROUPWALK, 'w') as f:
    tmp_df = df[['proteins', 'GroupWalk_q', 'psm_score']]
    tmp_df.columns = ['protein', 'q_value', 'score']
    tmp_df.to_csv(f, sep='\t', index=False)