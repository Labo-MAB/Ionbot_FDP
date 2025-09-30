## Changes

- map q-value column name in config
- leave only classic q-value
- no PTM grouping anymore, only canonical/non-canonical
- calculate again PEP
- sort IDs with q-values and PEP as in https://github.com/Noble-Lab/FDRBench_manuscript/blob/main/run_fdp_calc.R
- entrapment peptides are not removed according to https://zenodo.org/records/15073580 figure4_data.zip
- set score as a row number of sorted peptide level (starts from 1)
- change in FDRBench cmb to score:0
- collect stats for 1% FDR and 1% paired FDP threshold
- maybe we should have add "-Convert I to L" in FDRBench database generation.... -_-
- recalculate q-value for peptide level
