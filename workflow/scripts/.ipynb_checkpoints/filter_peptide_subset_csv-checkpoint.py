"""
Format csv to tsv for FDRBench compatibility and also split identified petpides
with OpenProt into three subsets: common, unique canonical and unique non-canonical
"""

import os
import warnings
import pandas as pd
import numpy as np

import ast
import re
import warnings
import pyteomics.auxiliary as aux

# Ignore pandas DtypeWarning
warnings.filterwarnings("ignore", category=pd.errors.DtypeWarning)

IDENTIFIED_PEPTIDES = snakemake.input["ionbot"]
PAIRS = snakemake.input["pairs"]
OUTDIR = snakemake.params["outdir"]
try:
    SAMPLE = snakemake.wildcards["sample"]
except:
    SAMPLE = f'{snakemake.wildcards["pride_id"]}_{snakemake.wildcards["database"]}_bydataset'
q_values_names = snakemake.params["q_values_names"]

# Read input files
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

# Output file basename
for approach, q_col in q_values_names.items():
    dir_ = os.path.join(OUTDIR, approach)
    
    # Canonical peptides
    outfile = os.path.join(dir_, "subsets", "canonical_" + SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[(df.isCanonical == "Canon")]
        tmp_df = tmp_df[["database_peptide", q_col, "psm_score"]]
        tmp_df = tmp_df.sort_values(by=[q_col, 'psm_score'], ascending=[True, False])
        tmp_df["score"] = np.arange(1, len(tmp_df) + 1)
        tmp_df.columns = ["peptide", "q_value", "psm_score", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)

    # Non-canonical peptides
    outfile = os.path.join(dir_, "subsets", "noncanonical_" + SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[(df.isCanonical == "NonCanon")]
        tmp_df = tmp_df[["database_peptide", q_col, "psm_score"]]
        tmp_df = tmp_df.sort_values(by=[q_col, 'psm_score'], ascending=[True, False])
        tmp_df["score"] = np.arange(1, len(tmp_df) + 1)
        tmp_df.columns = ["peptide", "q_value", "psm_score", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)