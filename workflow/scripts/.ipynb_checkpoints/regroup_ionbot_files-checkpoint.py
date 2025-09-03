import os, re, subprocess
import pandas as pd
from pathlib import Path


def parse_file_info(filepath: str):
    """
    Parse filepath into (search_type, group_type, database).
    """
    path = Path(filepath)

    # Default values
    search_type = "OpenSearch"
    group_type = "PTM"
    database = ""
    pxd=""
    sample_name=""

    # --- Search type ---
    if "noPTMs" in str(path):
        search_type = "ClosedSearch"

    # --- Group type ---
    if "mass-shifts" in str(path):
        group_type = "MassShift"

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
    match_sample = re.search(r"([^/\\]+)-pep-[^-]+-group-walk-output\.csv\.gz$", str(path))
    if match_sample:
        sample_name = match_sample.group(1)

    return search_type, group_type, database, pxd, sample_name

RAW_DIR = snakemake.params["raw_dir"]
DATA_DIR = snakemake.params["data_dir"]
#RAW_SEARCH_GROUP = snakemake.params["raw_search_group"]
#RAW_DB_SUFFIX = snakemake.params["raw_database_suffix"]
#PXD_SAMP = snakemake.params["pride_id_sample"]

#DATASETS_IN = pd.MultiIndex.from_product([RAW_SEARCH_GROUP.keys(),PXD_SAMP.keys(),RAW_DB_SUFFIX.keys()])
#DATASETS_OUT = pd.MultiIndex.from_product([RAW_SEARCH_GROUP.values(),PXD_SAMP.keys(),RAW_DB_SUFFIX.values()])

#for raw_search_group, pxd, raw_db in DATASETS_IN:
#    for sample in PXD_SAMP[pxd]:
#        
#        file_in = os.path.join(RAW_DIR,raw_search_group ,f"{pxd}-{raw_db}",f"{sample}-{RAW_DB_SUFFIX[raw_db]}-group-walk-output.csv.gz")
#    
#        dir_out=os.path.join(DATA_DIR, RAW_SEARCH_GROUP[raw_search_group], f"{pxd}-{RAW_DB_SUFFIX[raw_db]}")
#        file_out= os.path.join(dir_out, f"{sample}.csv")
#        
#        if os.path.exists(file_in):
#            print(f"The path '{file_in}' exists.")
#            os.makedirs(dir_out, exist_ok=True)
#            _ = subprocess.run("unzip", "-c", file_in, ">", file_out)
#            print("Regrouping run OK =",_.returncode==0)
#        else:
#            print(f"The path '{file_in}' does NOT exist. Skipping.")
#            continue

for root, dirs, files in os.walk(RAW_DIR):
    if any(".csv" in f for f in files):
        for f in files:
                file_in=os.path.join(root,f)
                print(file_in)
                search_type, group_type, database, pxd, sample_name = parse_file_info(file_in)
                dir_out=os.path.join(DATA_DIR, f"{search_type}_{group_type}", f"{pxd}-{database}")
                file_out= os.path.join(dir_out, f"{sample_name}.csv")
                os.makedirs(dir_out, exist_ok=True)
                # Copy the file first (optional, depends on your workflow)
                subprocess.run(f"cp {file_in} {file_out}.gz", shell=True, check=True)
                # Decompress the copied file in place
                subprocess.run(f"gunzip -f {file_out}.gz", shell=True, check=True)
                #with open(file_out, "wb") as file_out:
                #    subprocess.run(["gunzip", "-c", file_in], stdout=file_out, check=True)
                print("Regrouping run OK")