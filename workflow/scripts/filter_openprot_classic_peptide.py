import warnings; warnings.simplefilter(action='ignore', category=UserWarning)
from collections import defaultdict
import re
import pandas as pd
from tqdm import tqdm


PAIRS = snakemake.input['pairs']
RESULTS = snakemake.input['results']
ALL_PEPTIDES = snakemake.output['all_peptides']
CANON_PEPTIDES = snakemake.output['canonical_peptides']
NONCANON_PEPTIDES = snakemake.output['noncanonical_peptides']


def check_entrapment_prop(df, cat):
    """ Check if the given df has the same number of target peptides and
        entrapment peptides. This is important to not bias the analysis. """
    target = df[df['peptide_type'] == 'target'].shape
    entrap = df[df['peptide_type'] == 'p_target'].shape
    
    if target[0] == entrap[0]:
        return ''
    else:
        RaiseError(f'The number of target and entrapment peptides are not the same in "{cat}" category')


def check_peptide_allin_cat(all_, canon, entrap):
    """ Check if all the peptides identified are mapping to a category (canonical
    or non-canonical) in the entrapment file. """
    
    if all_.shape[0] == canon.shape[0] + entrap.shape[0]:
        return ''
    else:
        RaiseError('Not all peptides were mapped to canonical or non-canonical category')
       

with open(PAIRS, 'r') as f:
    pairs = pd.read_csv(f, sep='\t')
    
# If a peptide has a parent protein with id not starting with 'IP' or 'II', then it is
# considered canonical
pat = 'op\|(?!(IP|II))'
pairs['IsCanon'] = pairs['proteins'].str.contains(pat)

# Check the entrapment sequence in each group
check_entrapment_prop(pairs[pairs["IsCanon"]], 'canonical')
check_entrapment_prop(pairs[~pairs["IsCanon"]], 'non-canonical')

# Keep only the sequences and the category
pairs = pairs[['sequence', 'IsCanon']]

# Get the identified peptides
with open(RESULTS, 'r') as f:
    results = pd.read_csv(f)
    results = results[~results['proteins'].str.contains('decoy_')]
    results = results[['database_peptide', 'q-value', 'peptide_score']]
    results.columns = ['peptide', 'q_value', 'score']


# NOTE: Some peptides were digested before the MS search and so their are not
# found in the pairs file. So we need to digest the peptides in the pairs file
# to see if the identified peptides come from canonical or non-canonical protein(s).

pat = re.compile('(?<=[RK])(?!$)') # Trypsin digestion
digested = defaultdict(list)
for i, row in tqdm(pairs[['sequence', 'IsCanon']].iterrows(), total=pairs.shape[0]):
    seq, is_canon = row
    digested_seq = [s for s in pat.split(seq) if len(s) > 6]
    for s in digested_seq:
        digested[s].append(is_canon)
        
digested = {k: any(v) for k, v in digested.items()}
digested_pairs = pd.DataFrame(digested.items(), columns=['sequence', 'IsCanon'])
updated_pairs = pd.concat([pairs, digested_pairs], axis=0)

# Make sure there is no duplicate
updated_pairs = updated_pairs.groupby('sequence').first().reset_index()

# Split df into canonical and non-canonical peptides
canon_peptide = updated_pairs[updated_pairs['IsCanon']]
noncanon_peptide = updated_pairs[~updated_pairs['IsCanon']]


# Write all peptides csv
with open(ALL_PEPTIDES, 'w') as f:
    results.to_csv(f, index=False)
    
# Write canonical peptides csv
with open(CANON_PEPTIDES, 'w') as f:
    canon_results = results[results['peptide'].isin(canon_peptide['sequence'])]
    canon_peptides.to_csv(f, index=False)
    
# Write non-canonical peptides csv
with open(NONCANON_PEPTIDES, 'w') as f:
    noncanon_results = results[results['peptide'].isin(noncanon_peptide['sequence'])]
    noncanon_peptides.to_csv(f, index=False)

check_peptide_allin_cat(results['peptide'], canon_results['peptide'], noncanon_results['peptide'])
    