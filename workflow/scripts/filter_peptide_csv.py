"""
Convert csv to tsv, reorganize columns order and modify column names.
"""

import os
import warnings
import pandas as pd
import numpy as np

# Ignore pandas DtypeWarning
warnings.filterwarnings("ignore", category=pd.errors.DtypeWarning)

IDENTIFIED_PEPTIDES = snakemake.input["ionbot"]
DEGENERACY = snakemake.input["degeneracy"]
PAIRS = snakemake.input["pairs"]
OUTDIR = snakemake.params["base_outdir"]
TRACKERS = snakemake.output["tracker"]
DATASET = snakemake.wildcards["pride_id"]
DB = snakemake.wildcards["database"]


with open(IDENTIFIED_PEPTIDES, "r", encoding="utf-8") as f:
    df = pd.read_csv(f)
    df = df[df["database"] == "T"]  # Drop out decoy peptides

with open(PAIRS, "r", encoding="utf-8") as f:
    pairs = pd.read_csv(f, sep="\t")

    # Create a dict to map entrapment peptides to target corresponding peptides
    target_pairs = pairs.sequence[pairs.peptide_type == "target"]
    entrap_pairs = pairs.sequence[pairs.peptide_type == "p_target"]
    pairs_dict = dict(zip(entrap_pairs, target_pairs))

with open(DEGENERACY, "r", encoding="utf-8") as f:
    degeneracy_df = pd.read_csv(f, sep="\t", header=None)
    degeneracy = dict(zip(degeneracy_df[0], degeneracy_df[1]))


## Make sure all identified peptides are present in the digested fasta file
identified_peptides = df.database_peptide[
    ~df.entrap_proteins.str.contains("p_target")
].unique()
matching = np.intersect1d(identified_peptides, np.array(list(degeneracy.keys())))
missing = np.setdiff1d(identified_peptides, matching)
if missing.size > 0:
    raise ValueError(f"{missing.size} peptides are missing from the fasta file")


## Make sure all identified peptides are present in the entrapment database
identified_peptides = df.database_peptide.unique()
matching = np.intersect1d(identified_peptides, pairs.sequence.unique())
missing = np.setdiff1d(identified_peptides, matching)
if missing.size > 0:
    raise ValueError("Not all identified peptides found in pairs file")


# Add column that mention which peptide are unique
is_unique = []
for i, row in df.iterrows():
    if row.entrap_proteins.endswith("p_target"):
        is_unique.append(degeneracy[pairs_dict[row.database_peptide]])
    else:
        is_unique.append(degeneracy[row.database_peptide])
df["is_unique"] = is_unique


# Dict to map FDR approach with its corresponding column
q_values_names = {
    "groupwalk": "GroupWalk_q",
    "groupwise": "groupwise_qvalue",
    "classic": "global_qvalue",
}


# Loop through files and approach to save the corresponding peptides and q-values
files = list(df.spectrum_file.unique())
for file_ in files:
    # Get all identified peptides with the given spectrum file
    file_df = (
        df[df.spectrum_file == file_]
        .groupby("database_peptide", as_index=False)
        .first()
    )

    # Output file basename
    # For PXD003594 remove b1369p080_ prefix to match the protein level file nomenclature
    basename = file_.rstrip(".mgf").replace("b1369p080_", "") + ".tsv"

    for approach, q_col in q_values_names.items():
        # Save all peptide identified with given approach
        dir_ = OUTDIR + f"{approach}_peptide/{DATASET}/{DB}"
        outfile = os.path.join(dir_, basename)
        with open(outfile, "w", encoding="utf-8") as f:
            tmp_df = file_df[["database_peptide", "global_qvalue", "psm_score"]]
            tmp_df.columns = ["peptide", "q_value", "score"]
            tmp_df.to_csv(f, sep="\t", index=False)

# Create empty file to help snakemake track rule order
for tracker_path in TRACKERS:
    with open(tracker_path, "w", encoding="utf-8") as f:
        f.write("")
