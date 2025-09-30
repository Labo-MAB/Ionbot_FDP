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

IDENTIFIED_PEPTIDES = snakemake.input["engine"]
#DEGENERACY = snakemake.input["degeneracy"]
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
    df = df.sort_values('peptideprophet_probability',ascending=False)
    # Remove duplicates (work on peptide level). 
    # Peptide score has to correspond to highest PSM score. 
    # As PSMs are prior sorted by peptideprophet_probability - it works.
    df = df.groupby("peptide", as_index=False).first()  
    df = df.sort_values('peptideprophet_probability',ascending=False)
    df["PEP"] = 1 - df['peptideprophet_probability']
    # Calculate q-value for peptide level - classic
    df = aux.target_decoy.qvalues(
                df, key="PEP", reverse=False,
                is_decoy=(df.isTarget == False),
                q_label=f"q_value", formula=1, full_output=True
            )
    df = df[~df.remove] #Remove decoys and contaminants


with open(PAIRS, "r", encoding="utf-8") as f:
    pairs = pd.read_csv(f, sep="\t")

    # Create a dict to map entrapment peptides to target corresponding peptides
    target_pairs = pairs.sequence[pairs.peptide_type == "target"]
    entrap_pairs = pairs.sequence[pairs.peptide_type == "p_target"]
    pairs_dict = dict(zip(entrap_pairs, target_pairs))

# Make sure all identified peptides are present in the entrapment database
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

# Output file basename
for approach, q_col in q_values_names.items():
    dir_ = os.path.join(OUTDIR, approach)
    
    peptide_col="peptide" if not "corrected_peptide" in df.columns.tolist() else "corrected_peptide"

    # Canonical peptides
    outfile = os.path.join(dir_, "subsets", "canonical_" + SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[(df.isCanonical == "Canonical")]
        # as in FDRBench_manuscript/../run_fdp_calc.R
        tmp_df = tmp_df[[peptide_col, q_col, "PEP"]]
        tmp_df = tmp_df.sort_values(by=[q_col, 'PEP'], ascending=True)
        tmp_df["score"] = np.arange(1, len(tmp_df) + 1)
        tmp_df.columns = ["peptide", "q_value", "PEP", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)

    # Non-canonical peptides
    outfile = os.path.join(dir_, "subsets", "noncanonical_" + SAMPLE + ".tsv")
    with open(outfile, "w", encoding="utf-8") as f:
        tmp_df = df[(df.isCanonical == "NonCanonical")]
        # as in FDRBench_manuscript/../run_fdp_calc.R
        tmp_df = tmp_df[[peptide_col, q_col, "PEP"]]
        tmp_df = tmp_df.sort_values(by=[q_col, 'PEP'], ascending=True)
        tmp_df["score"] = np.arange(1, len(tmp_df) + 1)
        tmp_df.columns = ["peptide", "q_value", "PEP", "score"]
        tmp_df.to_csv(f, sep="\t", index=False)
