import os, subprocess
import pandas as pd

RAW_DIR = snakemake.params["raw_dir"]
DATA_DIR = snakemake.params["data_dir"]
RAW_SEARCH_GROUP = snakemake.params["raw_search_group"]
RAW_DB_SUFFIX = snakemake.params["raw_database_suffix"]
PXD_SAMP = snakemake.params["pride_id_sample"]

DATASETS_IN = pd.MultiIndex.from_product([RAW_SEARCH_GROUP.keys(),PXD_SAMP.keys(),RAW_DB_SUFFIX.keys(),PXD_SAMP.values()])

DATASETS_OUT = pd.MultiIndex.from_product([RAW_SEARCH_GROUP.values(),PXD_SAMP.keys(),RAW_DB_SUFFIX.values(),PXD_SAMP.values()])

for raw_search_group, pxd, raw_db, sample in DATASETS_IN:
    
    file_in = os.path.join(RAW_DIR,raw_search_group ,f"{pxd}-{raw_db}",f"{sample}-{RAW_DB_SUFFIX[raw_db]}-group-walk-output.csv.gz")

    dir_out=os.path.join(DATA_DIR, RAW_SEARCH_GROUP[raw_search_group], f"{pxd}-{RAW_DB_SUFFIX[raw_db]}")
    file_out= os.path.join(dir_out, f"{sample}.csv")
    
    if os.path.exists(file_in):
        print(f"The path '{file_in}' exists.")
        os.makedirs(dir_out, exist_ok=True)
        _ = subprocess.run("unzip", "-c", file_in, ">", file_out)
        print("Regrouping run OK =",_.returncode==0)
    else:
        print(f"The path '{file_in}' does NOT exist. Skipping.")
        continue
