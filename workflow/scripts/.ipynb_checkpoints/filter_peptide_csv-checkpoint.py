"""
Convert csv to tsv, reorganize columns order and modify column names.
"""

import os
import warnings
import pandas as pd
import numpy as np
import pyteomics.auxiliary as aux

# Ignore pandas DtypeWarning
warnings.filterwarnings("ignore", category=pd.errors.DtypeWarning)

IDENTIFIED_PEPTIDES = snakemake.input["ionbot"]
PAIRS = snakemake.input["pairs"]
OUTDIR = snakemake.params["outdir"]
try:
    SAMPLE = snakemake.wildcards["sample"]
except:
    SAMPLE = f'{snakemake.wildcards["pride_id"]}_{snakemake.wildcards['database']}_bydataset'
q_values_names = snakemake.params["q_values_names"]


with open(IDENTIFIED_PEPTIDES, "r", encoding="utf-8") as f:
    df = pd.read_csv(f)
    df = df.sort_values('psm_score',ascending=False)
    df = df.groupby("database_peptide", as_index=False).first()  # Remove duplicates
    # Calculate q-value for peptide level - classic
    df = aux.target_decoy.qvalues(
                df, key="psm_score", reverse=True,
                is_decoy=(df.database == "D"),
                q_label=f"q_value", formula=1, full_output=True
            )
    df = df[df["database"] == "T"]  # Drop out decoy peptides
    df = df[df["leadprot"] != "contaminant"] # Remove contaminant

with open(PAIRS, "r", encoding="utf-8") as f:
    pairs = pd.read_csv(f, sep="\t")

    # Create a dict to map entrapment peptides to target corresponding peptides
    target_pairs = pairs.sequence[pairs.peptide_type == "target"]
    entrap_pairs = pairs.sequence[pairs.peptide_type == "p_target"]
    pairs_dict = dict(zip(entrap_pairs, target_pairs))

## Make sure all identified peptides are present in the entrapment database
identified_peptides = df.database_peptide.unique()
matching = np.intersect1d(identified_peptides, pairs.sequence.unique())
missing = np.setdiff1d(identified_peptides, matching)
if missing.size > 0:
    raise ValueError("Not all identified peptides found in pairs file")

for approach, q_col in q_values_names.items():
    # Save all peptide identified with given approach
    outfile = os.path.join(OUTDIR, approach, SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[["database_peptide", q_col, "psm_score"]]
        # score is the row number according to https://github.com/Noble-Lab/FDRBench_manuscript/blob/main/run_fdp_calc.R
        # sort by both q_value and search engine score as in FDRBench_manuscript/../run_fdp_calc.R
        # caution, psm_score is higher-better
        tmp_df = tmp_df.sort_values(by=[q_col, 'psm_score'], ascending=[True, False])
        tmp_df["score"] = np.arange(1, len(tmp_df) + 1) # starts from 1 as in FDRBench data in zenedo (figure4_data.zip)
        tmp_df.columns = ["peptide", "q_value", "psm_score", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)