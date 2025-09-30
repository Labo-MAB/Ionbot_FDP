"""
Get max IDs ranks by q-value.
"""

import os
import warnings
import pandas as pd
import numpy as np

# Ignore pandas DtypeWarning
warnings.filterwarnings("ignore", category=pd.errors.DtypeWarning)

CSV = snakemake.input["csv"]
CSV_OUT = snakemake.input["csv_out"]
SUBSETS = snakemake.params["subsets"]
THRESHOLD_VALUE = snakemake.params["percent"]
PSM_TO_PEP = snakemake.params["psm_to_pep"]
SAMPLE = snakemake.wildcards["sample"]
APPROACH = snakemake.wildcards["approach"]
SEARCH_TYPE = snakemake.wildcards["search_type"]
PXD = snakemake.wildcards["pride_id"]
DB = snakemake.wildcards["database"]
q_values_names = snakemake.params["q_values_names"]
q_values_name = q_values_names[APPROACH]

qval_score = 'peptideprophet_probability'
qval_score2 = 'PEP'

def custom_subgroup_filter(data, q_values_name, key):
    filtered_subgroups = []
    for c, df in data.groupby("FDRGroup").__iter__():
        tmp = aux.target_decoy.qvalues(df, key=key, reverse=True, is_decoy=df.database=='D',
                                      formula=1, full_output=True, q_label=q_values_name) #custom_q
        filtered_subgroups.append(tmp)
    return pd.concat(filtered_subgroups, ignore_index=True)

def get_score_info(data, q_value, engine_score):
    # sort by q-value and score
    data = data.sort_values(by=[q_value, engine_score], ascending=True)
    data["score"] = np.arange(1, len(data) + 1)
    idx = data.index[data[q_value] <= THRESHOLD_VALUE]
    max_score_cutoff = data["score"][idx].max()
    idx_msc = data.index[data["score"] <= max_score_cutoff]
    count = data["peptide"][idx_msc].unique().shape[0]
    max_score_engine = data[engine_score][idx_msc].max()
    return max_score_cutoff , count, max_score_engine
    

df = pd.read_csv(CSV)
df["PEP"] = 1 - df[qval_score]
df[[q_values_name]] *=100

if PSM_TO_PEP : # transform PSM to peptide
    df = df.sort_values(qval_score,ascending=False)
    df = df.groupby("peptide", as_index=False).first()
    
    if SUBSETS :
        df = custom_subgroup_filter( df , q_values_name , qval_score)
    else:
        # Calculate q-value for peptide level - classic
        df = aux.target_decoy.qvalues(
                    df, key = qval_score, reverse=True,
                    is_decoy=(df.isTarget == False),
                    q_label= q_values_name, formula=1, full_output=True
                )

score_info = {"subset": [] , "max_score_cutoff": [] , "count": [], "max_score_engine": []}

if SUBSETS :
    for subset, df2 in df.groupby('FDRGroup'):
        max_score_cutoff , count, max_score_engine = get_score_info(df2, q_values_name, qval_score2)
        score_info["subset"].append(subset)
        score_info["max_score_cutoff"].append(max_score_cutoff)
        score_info["count"].append(count)
        score_info["max_score_engine"].append(max_score_engine)
        
else:
    max_score_cutoff , count, max_score_engine = get_score_info(df, q_values_name, qval_score2)
    score_info["subset"].append(SUBSETS)
    score_info["max_score_cutoff"].append(max_score_cutoff)
    score_info["count"].append(count)
    score_info["max_score_engine"].append(max_score_engine)
    
score_info_df = pd.DataFrame(score_info).T
score_info_df["sample"] = SAMPLE
score_info_df["approach"] = APPROACH
score_info_df["search_type"] = SEARCH_TYPE
score_info_df["pride_id"] = PXD
score_info_df["database"] = DB
score_info_df.to_csv(CSV_OUT)