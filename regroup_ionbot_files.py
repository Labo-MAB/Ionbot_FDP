import os, re, subprocess
import pandas as pd
from pathlib import Path
import pyteomics.auxiliary as aux

def parse_file_info(filepath: str):
    """
    Parse filepath into (search_type, database).
    """
    path = Path(filepath)

    # Default values
    search_type = "OpenSearch"
    database = ""
    pxd=""
    sample_name=""

    # --- Search type ---
    if "-closed" in str(path):
        search_type = "ClosedSearch"

    # --- Database ---
    # Look for pep-xxx in filename or parent directory
    match = re.search(r"pep-(canon|open|trembl)", str(path), re.IGNORECASE)
    if match:
        database = match.group(1).lower()

    # --- PXD code (first match in path) ---
    match_pxd = re.search(r"(PXD\d+)", str(path))
    if match_pxd:
        pxd = match_pxd.group(1)

    # --- Sample name (before -pep-...-group-walk-output.csv.gz) ---
    match_sample = re.search(r'([^/]+?)(?=-pep)', str(path))
    if match_sample:
        sample_name = match_sample.group(1)

    return search_type, database, pxd, sample_name

def custom_subgroup_filter(df,key):
    filtered_subgroups = []
    for  _,subdf in df.groupby('FDRGroup').__iter__():
        tmp = aux.target_decoy.qvalues(subdf, key=key, reverse=True, is_decoy=subdf.isTarget==False,
                                    formula=1, full_output=True, q_label=f'groupwise_qvalue')
        filtered_subgroups.append(tmp)

    return pd.concat(filtered_subgroups, ignore_index=True)

RAW_DIR = snakemake.params["raw_dir"]
DATA_DIR = snakemake.params["data_dir"]
GROUPWALK_R = snakemake.params["groupwalk_script"]
GROUPWALK_WD = "/".join(GROUPWALK_R.split("/")[:-1])
print("START REGROUPING")
print(RAW_DIR, DATA_DIR)
qval_score='psm_score'
for root, dirs, files in os.walk(RAW_DIR):
    if any("group-walk-input.csv" in f and 'entrap' in root for f in files):
        print("FOUND CSV!!!")
        #print(root, dirs,files)
        for file in files:
            if file == "group-walk-input.csv":
                file_in=os.path.join(root,file)
                search_type, database, pxd, sample_name = parse_file_info(file_in)
                print(search_type, database, pxd, sample_name)
                # go to peptide level
                data = pd.read_csv(file_in)
                data.drop(['q-value','custom_q'],axis=1,inplace=True) # drop PSM-level q-values
                data.drop(['FDRGroup'],axis=1,inplace=True) # drop old FDRGroup (with isMod)
                data['FDRGroup'] = data.isCanonical # new
                data = data.sort_values(qval_score,ascending=False)
                data = data.groupby("database_peptide", as_index=False).first()
                data = data.sort_values(qval_score,ascending=False)
                # compute global q-value
                data = aux.target_decoy.qvalues(
                    data, key=qval_score, reverse=True,
                    is_decoy=(data.isTarget == False),
                    q_label=f"global_qvalue", formula=1, full_output=True
                )
                # compute custom q-value
                data = custom_subgroup_filter(data, qval_score)
                # save - intermediate to raw dir
                IN = os.path.join(root,"group-walk-input-vv-pep.csv")
                OUT = os.path.join(root,"group-walk-output-vv-pep.csv") 
                # save to raw dir
                data.to_csv(IN)
                # compute group-walk (get Enrico code)
                print("GroupWalk run start...")
                cmd = f"module load r/4.5.0 && Rscript {GROUPWALK_R} {GROUPWALK_WD} {IN} {OUT}"
                # Run inside bash shell
                subprocess.run(cmd, shell=True, executable='/bin/bash', check=True)
                # read Group-Walk input - QC
                data_gw = pd.read_csv(OUT)
                print(f'{search_type}, {database}, {pxd}, {sample_name} : "group_qval" column is present {"group_qval" in data_gw.columns.tolist()}')
                # save to data dir
                dir_out=os.path.join(DATA_DIR, f"{search_type}", f"{pxd}-{database}")
                file_out= os.path.join(dir_out, f"{sample_name}.csv")
                os.makedirs(dir_out, exist_ok=True)
                data_gw.to_csv(file_out)
                print("Regrouping run OK")