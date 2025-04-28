"""
Format csv to tsv for FDRBench compatibility and also split identified petpides
with OpenProt into three subsets: common, unique canonical and unique non-canonical
"""

import os
import warnings
import pandas as pd

# Ignore pandas DtypeWarning
warnings.filterwarnings('ignore', category=pd.errors.DtypeWarning)

IDENTIFIED_PEPTIDES = snakemake.input['ionbot']
DEGENERACY = snakemake.input['degeneracy']
PAIRS = snakemake.input['pairs']
OUTDIR = snakemake.params['base_outdir']
TRACKERS = snakemake.output['tracker']
DATASET = snakemake.wildcards['pride_id']

# Read input files
with open(IDENTIFIED_PEPTIDES, 'r', encoding='utf-8') as f:
    df = pd.read_csv(f)
    df = df[df['database'] == 'T'] # Drop out decoy peptides

with open(PAIRS, 'r', encoding='utf-8') as f:
    pairs = pd.read_csv(f, sep='\t')

    # Create a dict to map entrapment peptides to target corresponding peptides
    target_pairs = pairs.sequence[pairs.peptide_type == 'target']
    entrap_pairs = pairs.sequence[pairs.peptide_type == 'p_target']
    pairs_dict = dict(zip(entrap_pairs, target_pairs))

with open(DEGENERACY, 'r', encoding='utf-8') as f:
    degeneracy_df = pd.read_csv(f, sep='\t', header=None)
    degeneracy = dict(zip(degeneracy_df[0], degeneracy_df[1]))

# Add column that mention which peptide are unique
is_unique = []
for i, row in df.iterrows():
    if row.entrap_proteins.endswith('p_target'):
        is_unique.append(degeneracy[pairs_dict[row.database_peptide]])
    else:
        is_unique.append(degeneracy[row.database_peptide])
df['is_unique'] = is_unique

# Dict to map FDR approach with its corresponding column
q_values_names = {
    'groupwalk': 'GroupWalk_q',
    'groupwise': 'groupwise_qvalue',
    'classic': 'global_qvalue'
}

# Loop through files and approach to save the corresponding peptides and q-values
files = list(df.spectrum_file.unique())
for file_ in files:

    # Get all identified peptides with the given spectrum file and make sure there's no duplicates
    file_df = df[df.spectrum_file == file_].groupby('database_peptide', as_index=False).first()

    # Output file basename
    # For PXD003594 remove b1369p080_ prefix to match the protein level file nomenclature
    basename = file_.rstrip('.mgf').replace('b1369p080_', '') + '.tsv'

    for approach, q_col in q_values_names.items():
        dir_ = OUTDIR + f'{approach}_peptide/{DATASET}/'

        # Common peptides
        outfile = os.path.join(dir_, 'common', basename)
        with open(outfile, 'w', encoding='utf-8') as f:
            tmp_df = file_df[~file_df.is_unique]
            tmp_df = file_df[['database_peptide', 'global_qvalue', 'psm_score']]
            tmp_df.columns = ['peptide', 'q_value', 'score']
            tmp_df.to_csv(f, sep='\t', index=False)

        # Unique canonical peptides
        outfile = os.path.join(dir_, 'unique_canonical', basename)
        with open(outfile, 'w', encoding='utf-8') as f:
            tmp_df = file_df[file_df.is_unique & file_df.isCanonical == 'Canon']
            tmp_df = file_df[['database_peptide', 'global_qvalue', 'psm_score']]
            tmp_df.columns = ['peptide', 'q_value', 'score']
            tmp_df.to_csv(f, sep='\t', index=False)

        # Unique non-canonical peptides
        outfile = os.path.join(dir_, 'unique_noncanonical', basename)
        with open(outfile, 'w', encoding='utf-8') as f:
            tmp_df = file_df[file_df.is_unique & file_df.isCanonical == 'NonCanon']
            tmp_df = file_df[['database_peptide', 'global_qvalue', 'psm_score']]
            tmp_df.columns = ['peptide', 'q_value', 'score']
            tmp_df.to_csv(f, sep='\t', index=False)

for tracker_path in TRACKERS:
    with open(tracker_path, 'w', encoding='utf-8') as f:
        f.write('')
