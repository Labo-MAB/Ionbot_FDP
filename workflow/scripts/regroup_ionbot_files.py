import os, re, subprocess
import pandas as pd
from pathlib import Path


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
    if "noPTMs" in str(path):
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
    match_sample = re.search(r"([^/\\]+)-pep-[^-]+-group-walk-output\.csv\.gz$", str(path))
    if match_sample:
        sample_name = match_sample.group(1)

    return search_type, database, pxd, sample_name

RAW_DIR = snakemake.params["raw_dir"]
DATA_DIR = snakemake.params["data_dir"]
print("START REGROUPING")
print(RAW_DIR, DATA_DIR)
for root, dirs, files in os.walk(RAW_DIR):
    if any(".csv" in f for f in files):
        print("FOUND CSV!!!")
        for f in files:
                file_in=os.path.join(root,f)
                print(file_in)
                search_type, database, pxd, sample_name = parse_file_info(file_in)
                dir_out=os.path.join(DATA_DIR, f"{search_type}", f"{pxd}-{database}")
                file_out= os.path.join(dir_out, f"{sample_name}.csv")
                os.makedirs(dir_out, exist_ok=True)
                # Copy the file first (optional, depends on your workflow)
                subprocess.run(f"cp {file_in} {file_out}.gz", shell=True, check=True)
                # Decompress the copied file in place
                subprocess.run(f"gunzip -f {file_out}.gz", shell=True, check=True)
                print("Regrouping run OK")