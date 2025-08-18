"""
Format csv to tsv for FDRBench compatibility and also split identified petpides
with OpenProt into three subsets: common, unique canonical and unique non-canonical
"""

import os
import warnings
import pandas as pd

# Ignore pandas DtypeWarning
warnings.filterwarnings("ignore", category=pd.errors.DtypeWarning)

IDENTIFIED_PEPTIDES = snakemake.input["ionbot"]
#DEGENERACY = snakemake.input["degeneracy"]
PAIRS = snakemake.input["pairs"]
OUTDIR = snakemake.params["outdir"]
SAMPLE = snakemake.wildcards["sample"]

# Read input files
with open(IDENTIFIED_PEPTIDES, "r", encoding="utf-8") as f:
    df = pd.read_csv(f)
    df = df[df["database"] == "T"]  # Drop out decoy peptides
    df = df[df["leadprot"] != "contaminant"]  # Remove contaminant
    df = df.groupby("database_peptide", as_index=False).first()

with open(PAIRS, "r", encoding="utf-8") as f:
    pairs = pd.read_csv(f, sep="\t")

    # Create a dict to map entrapment peptides to target corresponding peptides
    target_pairs = pairs.sequence[pairs.peptide_type == "target"]
    entrap_pairs = pairs.sequence[pairs.peptide_type == "p_target"]
    pairs_dict = dict(zip(entrap_pairs, target_pairs))

#with open(DEGENERACY, "r", encoding="utf-8") as f:
#    degeneracy_df = pd.read_csv(f, sep="\t", header=None)
#    degeneracy = dict(zip(degeneracy_df[0], degeneracy_df[1]))

## Add column that mention which peptide are unique
#is_unique = []
#for i, row in df.iterrows():
#    if row.entrap_proteins.endswith("p_target"):
#        is_unique.append(degeneracy[pairs_dict[row.database_peptide]])
#    else:
#        is_unique.append(degeneracy[row.database_peptide])
#df["is_unique"] = is_unique

# Dict to map FDR approach with its corresponding column
q_values_names = {
    "groupwalk": "GroupWalk_q",
    "groupwise": "groupwise_qvalue",
    "classic": "global_qvalue",
}

# Output file basename
for approach, q_col in q_values_names.items():
    dir_ = os.path.join(OUTDIR, approach)

    ## Common peptides
    #outfile = os.path.join(dir_, "subsets", "common_" + SAMPLE + ".tsv")
    #with open(outfile, "w", encoding="utf-8") as f:
    #    tmp_df = df[~df.is_unique]
    #    tmp_df = tmp_df[["database_peptide", q_col, "psm_score"]]
    #    tmp_df.columns = ["peptide", "q_value", "score"]
    #    tmp_df.to_csv(f, sep="\t", index=False)
    #
    ## Unique canonical peptides
    #outfile = os.path.join(dir_, "subsets", "unique_canonical_" + SAMPLE + ".tsv")
    #with open(outfile, "w", encoding="utf-8") as f:
    #    tmp_df = df[df.is_unique & (df.isCanonical == "Canon")]
    #    tmp_df = tmp_df[["database_peptide", q_col, "psm_score"]]
    #    tmp_df.columns = ["peptide", "q_value", "score"]
    #    tmp_df.to_csv(f, sep="\t", index=False)
    #
    ## Unique non-canonical peptides
    #outfile = os.path.join(dir_, "subsets", "unique_noncanonical_" + SAMPLE + ".tsv")
    #with open(outfile, "w", encoding="utf-8") as f:
    #    tmp_df = df[df.is_unique & (df.isCanonical == "NonCanon")]
    #    tmp_df = tmp_df[["database_peptide", q_col, "psm_score"]]
    #    tmp_df.columns = ["peptide", "q_value", "score"]
    #    tmp_df.to_csv(f, sep="\t", index=False)
    
    # Canonical peptides
    outfile = os.path.join(dir_, "subsets", "canonical_" + SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[(df.isCanonical == "Canon")]
        tmp_df = tmp_df[["database_peptide", q_col, "psm_score"]]
        tmp_df.columns = ["peptide", "q_value", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)

    # Non-canonical peptides
    outfile = os.path.join(dir_, "subsets", "noncanonical_" + SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[(df.isCanonical == "NonCanon")]
        tmp_df = tmp_df[["database_peptide", q_col, "psm_score"]]
        tmp_df.columns = ["peptide", "q_value", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)