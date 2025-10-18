## Changes

- implement tpp and fragpipe raw data transformation into pipeline (for now they run only if all other rule all input files are commented)
- config: add groupwalk aprouch and q-value
tpp/msfragger_prepare_to_fdrbench.py :
 - remove modifications from FDRGroup
 - Create .tracker to guide snakemake
 - Remove fval from scores sorting
 - Move to peptide level right here
 - accaunt for peptides mapping for both canonical and noncanon 
filter_peptide/subsets_csv.py :
 - remove the jump to peptide level
