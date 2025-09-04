"""
Convert csv to tsv, reorganize columns order and modify column names.
"""

import os
import warnings
import pandas as pd
import numpy as np

import ast
import re
import warnings

# Ignore pandas DtypeWarning
warnings.filterwarnings("ignore", category=pd.errors.DtypeWarning)

IDENTIFIED_PEPTIDES = snakemake.input["engine"]
#DEGENERACY = snakemake.input["degeneracy"]
PAIRS = snakemake.input["pairs"]
OUTDIR = snakemake.params["outdir"]
SAMPLE = snakemake.wildcards["sample"]


with open(IDENTIFIED_PEPTIDES, "r", encoding="utf-8") as f:
    df = pd.read_csv(f)
    df = df.sort_values('peptideprophet_probability',ascending=False)
    df = df[~df.remove] #Remove decoys and contaminants
    #df = df[df["database"] == "T"]  # Drop out decoy peptides
    #df = df[df["leadprot"] != "contaminant"] # Remove contaminant
    df = df.groupby("peptide", as_index=False).first()  # Remove duplicates (work on peptide level). Peptide score has to correspond to highest PSM score. As PSMs are prior sorted by peptideprophet_probability/q-value - it works. (Does it?)
    df = df.sort_values('peptideprophet_probability',ascending=False)

with open(PAIRS, "r", encoding="utf-8") as f:
    pairs = pd.read_csv(f, sep="\t")

    # Create a dict to map entrapment peptides to target corresponding peptides
    target_pairs = pairs.sequence[pairs.peptide_type == "target"]
    entrap_pairs = pairs.sequence[pairs.peptide_type == "p_target"]
    pairs_dict = dict(zip(entrap_pairs, target_pairs))

#with open(DEGENERACY, "r", encoding="utf-8") as f:
#    degeneracy_df = pd.read_csv(f, sep="\t", header=None)
#    degeneracy = dict(zip(degeneracy_df[0], degeneracy_df[1]))


## Make sure all identified peptides are present in the digested fasta file
#identified_peptides = df.database_peptide[
#    ~df.entrap_proteins.str.contains("p_target")
#].unique()
#matching = np.intersect1d(identified_peptides, np.array(list(degeneracy.keys())))
#missing = np.setdiff1d(identified_peptides, matching)
#if missing.size > 0:
#    raise ValueError(f"{missing.size} peptides are missing from the fasta file")


## Make sure all identified peptides are present in the entrapment database
identified_peptides = df.peptide.unique()
matching = np.intersect1d(identified_peptides, pairs.sequence.unique())
missing = np.setdiff1d(identified_peptides, matching)

if missing.size > 0:
    warnings.warn(
            f"Not all identified peptides found in pairs file: {missing.size} are missing. Possibly L->I substitution problem"
        )
    
    tmp=df[(df.peptide.isin(missing))]
    
    # Parse protein lists
    tmp["protein"] = tmp.protein.apply(ast.literal_eval)
    
    # Build regex match function (I ↔ L tolerance)
    def find_headers(peptide, strings):
        if "I" not in peptide:
            return [peptide]
        pattern = "".join("[IL]" if c == "I" else c for c in peptide)
        regex = re.compile(f"^{pattern}$")
        return [s for s in strings if regex.match(s)]
    
    # Apply header matching
    tmp["closest_header"] = tmp.apply(
        lambda r: find_headers(r.peptide, r.get("proteins", r.protein)), axis=1
    )
    
    # Check for duplicates
    n_double = (tmp["closest_header"].str.len() != 1).sum()
    if n_double:
        pct = round(n_double / len(df) * 100, 2)
        warnings.warn(
            f"Duplicated headers: more than 1 closest header while correcting L->I mapping for {n_double} peptides"
        )
        warnings.warn(
            f"Risk of altered FDR: keeping first header out of duplicated headers for {pct}% peptides"
        )
    
    # Select first header
    tmp["selected_header"] = tmp["closest_header"].str[0]
    
    # Merge and correct peptides
    df = df.merge(tmp[["peptide", "selected_header"]], on="peptide", how="left")
    df["corrected_peptide"] = df["selected_header"].where(
        df["selected_header"].apply(lambda x: isinstance(x, str)),
        df["peptide"]
    )
    
    # Final sanity check
    if (df["peptide"] != df["corrected_peptide"]).sum() != len(tmp):
        raise ValueError("Not all corrected peptides were substituted")
    
    identified_peptides = df.corrected_peptide.unique()
    matching = np.intersect1d(identified_peptides, pairs.sequence.unique())
    missing = np.setdiff1d(identified_peptides, matching)
    if missing.size > 0:
        raise ValueError("Not all identified peptides found in pairs file even after L->I correction")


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
    "groupwise": "custom_q_peptideprophet_probability",
    "classic": "global_q_peptideprophet_probability",
    "groupwalk" : "group_qval_prob"
}

for approach, q_col in q_values_names.items():
    # Save all peptide identified with given approach
    outfile = os.path.join(OUTDIR, approach, SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        peptide_col="peptide" if not "corrected_peptide" in df.columns.tolist() else "corrected_peptide"
        tmp_df = df[[peptide_col, q_col, "peptideprophet_probability"]]
        tmp_df.columns = ["peptide", "q_value", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)
