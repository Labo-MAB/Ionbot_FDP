"""
Convert csv to tsv, reorganize columns order and modify column names.
"""

import sys
import os
import pandas as pd
import numpy as np

sys.path.append('./utils/')
from Kiwi.digestion import Digestion

IDENTIFIED_PEPTIDES = snakemake.input['ionbot']
FASTA = snakemake.input['fasta']
PAIRS = snakemake.input['pairs']

DATASET = snakemake.wildcards['dataset']
DB = snakemake.wildcards['database']


with open(IDENTIFIED_PEPTIDES, 'r', encoding='utf-8') as f:
    df = pd.read_csv(f)
    df = df[df['database'] == 'T'] # Drop out decoy peptides

with open(PAIRS, 'r', encoding='utf-8') as f:
    pairs = pd.read_csv(f, sep='\t')

    # Create a dict to map entrapment peptides to target corresponding peptides
    target_pairs = pairs.sequence[pairs.peptide_type == 'target']
    entrap_pairs = pairs.sequence[pairs.peptide_type == 'p_target']
    pairs_dict = dict(zip(entrap_pairs, target_pairs))


## Digest the fasta file to find which peptides are unique
# Initate digestion object
digestion = Digestion(FASTA)

# Set digestion parameters
digestion.set_clip_nterm_m(True)
digestion.set_max_length(30)
digestion.set_max_miscleavages(2)
digestion.set_max_mass(float('inf'))

# Digest the proteins
digestion.cleave_proteins()
digestion.check_peptide_uniqueness()


## Make sure all identified peptides are present in the digested fasta file
identified_peptides = df.database_peptide[~df.entrap_proteins.str.contains('p_target')].unique()
fasta_peptides = np.array(list(digestion.is_unique.keys()))

matching = np.intersect1d(identified_peptides, fasta_peptides)
missing = np.setdiff1d(identified_peptides, matching)

if missing.size > 0:
    raise ValueError(f'{missing.size} peptides are missing from the fasta file')


## Make sure all identified peptides are present in the entrapment database
identified_peptides = df.database_peptide.unique()
pairs_peptides = pairs.sequence.unique()

matching = np.intersect1d(identified_peptides, pairs_peptides)
missing = np.setdiff1d(identified_peptides, matching)

if missing.size > 0:
    raise ValueError('Not all identified peptides found in pairs file')

# Add column that mention which peptide are unique
is_unique = []
for i, row in df.iterrows():
    if row.entrap_proteins.endswith('p_target'):
        is_unique.append(digestion.is_unique[pairs_dict[row.database_peptide]])
    else:
        is_unique.append(digestion.is_unique[row.database_peptide])
df['is_unique'] = is_unique

# Dict to map FDR approach with its corresponding column
q_values_names = {
    'groupwalk': 'GroupWalk_q',
    'groupwise': 'groupwise_qvalue',
}


# Loop through files and approach to save the corresponding peptides and q-values
files = [file_ for file_ in df.spectrum_file.unique()]
for file_ in files:

    # Get all identified peptides with the given spectrum file
    file_df = df[df.spectrum_file == file_]

    # If the database was OpenProt, also get the following subsets
    if DB == 'open':
        common_df = file_df[~file_df.is_unique]
        unique_canonical_df = file_df[file_df.is_unique & file_df.isCanonical == 'Canon']
        unique_non_canonical_df = file_df[file_df.is_unique & file_df.isCanonical == 'NonCanon']

    # Output file basename
    basename = file_.rstrip('.mgf') + '.tsv'

    for approach, q_col in q_values_names.items():

        # Results directory
        dir_ = '/home/francis/Documents/Projects/Ionbot/data/runs/' +\
               f'{approach}_peptide/{DATASET}-{DB}'

        # Create the directory if it does not exist
        if DB == 'open':
            subdirs = ['all', 'common', 'unique_canonical', 'unique_non_canonical']
        else:
            subdirs = ['all']
        for subdir in subdirs:
            os.makedirs(os.path.join(dir_, subdir), exist_ok=True)

        # Save all peptide identified with given approach
        outfile = os.path.join(dir_, 'all', basename)
        with open(outfile, 'w', encoding='utf-8') as f:
            tmp_df = file_df[['database_peptide', 'global_qvalue', 'psm_score']]
            tmp_df.columns = ['peptide', 'qvalue', 'score']
            file_df.to_csv(f, sep='\t', index=False)

        # If the database was OpenProt, also save the different subsets
        if DB == 'open':

            # Common peptides
            outfile = os.path.join(dir_, 'common', basename)
            with open(outfile, 'w', encoding='utf-8') as f:
                tmp_df = file_df[~file_df.is_unique]
                tmp_df = file_df[['database_peptide', 'global_qvalue', 'psm_score']]
                tmp_df.columns = ['peptide', 'qvalue', 'score']
                common_df.to_csv(f, sep='\t', index=False)

            # Unique canonical peptides
            outfile = os.path.join(dir_, 'unique_canonical', basename)
            with open(outfile, 'w', encoding='utf-8') as f:
                tmp_df = file_df[file_df.is_unique & file_df.isCanonical == 'Canon']
                tmp_df = file_df[['database_peptide', 'global_qvalue', 'psm_score']]
                tmp_df.columns = ['peptide', 'qvalue', 'score']
                unique_canonical_df.to_csv(f, sep='\t', index=False)

            # Unique non-canonical peptides
            outfile = os.path.join(dir_, 'unique_non_canonical', basename)
            with open(outfile, 'w', encoding='utf-8') as f:
                tmp_df = file_df[file_df.is_unique & file_df.isCanonical == 'NonCanon']
                tmp_df = file_df[['database_peptide', 'global_qvalue', 'psm_score']]
                tmp_df.columns = ['peptide', 'qvalue', 'score']
                unique_non_canonical_df.to_csv(f, sep='\t', index=False)
