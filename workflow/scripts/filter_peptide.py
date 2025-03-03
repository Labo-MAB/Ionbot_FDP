"""
Convert csv to tsv, reorganize columns order and modify column names.
"""

import pandas as pd

INFILE = snakemake.input['csv']
OUTFILE = snakemake.output['tsv']

with open(INFILE, 'r', encoding='utf-8') as f:
    df = pd.read_csv(f)

df = df[['database_peptide', 'q-value', 'peptide_score', 'proteins']]
df.columns = ['peptide', 'q_value', 'score', 'proteins']

with open(OUTFILE, 'w', encoding='utf-8') as f:
    df.to_csv(f, sep='\t', index=False)
