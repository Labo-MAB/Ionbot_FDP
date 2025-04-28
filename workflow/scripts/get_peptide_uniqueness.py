"""
Digested the given protein sequences and check check which peptides are unique.
Save the results in a tsv.
"""

import sys

sys.path.append('./workflow/scripts/utils')
from Kiwi.digestion import Digestion

FASTA = snakemake.input['fasta']
OUTFILE = snakemake.output['degeneracy']

## Digest the fasta file to find which peptides are unique
# Initate digestion object
digestion = Digestion(FASTA)

# Set digestion parameters
digestion.set_clip_nterm_m(True)
digestion.set_max_length(30)
digestion.set_max_miscleavages(2)
digestion.set_max_mass(float('inf'))

# Tryptic digestion + also cleave after X since FDRBench dit it
digestion.set_enzyme_regex('(?<=[RKX])')

# Digest the proteins
digestion.cleave_proteins()
digestion.check_peptide_uniqueness()

with open(OUTFILE, 'w', encoding='utf-8') as f:
    for peptide, is_unique in digestion.is_unique.items():
        f.write(f'{peptide}\t{is_unique}\n')
