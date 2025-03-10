"""
Convert csv to tsv, reorganize columns order and modify column names.
"""

import pandas as pd

INFILE = snakemake.input['csv']
OUTFILE = snakemake.output['tsv']

with open(INFILE, 'r', encoding='utf-8') as f:
    df = pd.read_csv(f, sep=',')

# Make sure all rows of each protein group have the same q-value before keeping
# only the first row of each group
if not df.groupby("protein_group")['protein_group_q-value'].nunique().eq(1).all():
    raise Exception("Not all protein groups have the same q-value")

# Keep only the first row of each protein group
df.drop_duplicates(subset="protein_group", keep="first", inplace=True)

# Remove contaminants
df = df[~df['protein_group'].str.contains("CONTAMINANT")]

# Extract relevant columns and save to tsv
with open(OUTFILE, 'w', encoding='utf-8') as f:
    outdf = df[['protein_group', 'protein_group_q-value', 'protein_group_PEP']]
    outdf.columns = ['protein', 'q_value', 'score']
    outdf.to_csv(f, sep='\t', index=False)
