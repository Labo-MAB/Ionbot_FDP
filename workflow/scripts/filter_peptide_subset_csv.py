"""
Format csv to tsv for FDRBench compatibility and also split identified petpides
with OpenProt into three subsets: common, unique canonical and unique non-canonical
"""

import os
import warnings
import pandas as pd

# Ignore pandas DtypeWarning
warnings.filterwarnings("ignore", category=pd.errors.DtypeWarning)

IDENTIFIED_PEPTIDES = snakemake.input["engine"]
#DEGENERACY = snakemake.input["degeneracy"]
PAIRS = snakemake.input["pairs"]
OUTDIR = snakemake.params["outdir"]
SAMPLE = snakemake.wildcards["sample"]

# Read input files
with open(IDENTIFIED_PEPTIDES, "r", encoding="utf-8") as f:
    df = pd.read_csv(f)
    df = df.sort_values('fval',ascending=False)
    df = df[~df.remove] #Remove decoys and contaminants
    #df = df[df["database"] == "T"]  # Drop out decoy peptides
    #df = df[df["leadprot"] != "contaminant"] # Remove contaminant
    df = df.groupby("peptide", as_index=False).first()  # Remove duplicates (work on peptide level). Peptide score has to correspond to highest PSM score. As PSMs are prior sorted by fval/q-value - it works. (Does it?)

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
    "groupwise": "custom_q",
    "classic": "global_q",
}

# Output file basename
for approach, q_col in q_values_names.items():
    dir_ = os.path.join(OUTDIR, approach)

    # Canonical peptides
    outfile = os.path.join(dir_, "subsets", "canonical_" + SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[(df.isCanonical == "Canonical")]
        tmp_df = tmp_df[["peptide", q_col, "fval"]]
        tmp_df.columns = ["peptide", "q_value", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)

    # Non-canonical peptides
    outfile = os.path.join(dir_, "subsets", "noncanonical_" + SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[(df.isCanonical == "NonCanonical")]
        tmp_df = tmp_df[["peptide", q_col, "fval"]]
        tmp_df.columns = ["peptide", "q_value", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)
