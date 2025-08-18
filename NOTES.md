## Plot to redo

- Classic FDR with all databases (peptide-level)
- Groupwise FDR with all databases (peptide-level)
- Classic FDR (peptide-level) with the following columns:

  1. Canonical
  2. Non-canonical

## Optimisation

- move peptides and score column name to config
- move q_value_mapping to config
- move db_mapper to config
- move group_mapper to config
- not relevent: add is_unique column not through dictionary looping but dataframe merge
- done: add sorting of .csv files prior to saving as .tsv (just in case)
- done: add to rules selecting best FDR threshold for 1% FDP (if not available, show min FDR value).
- done: add rule for stats on non-smoothed (no rolling window) data
- done: move input/output directories to config