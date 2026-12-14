import sys
import os
import pandas as pd
import math

from utils import get_stats , identify_subset, get_rolling_window, average_runs

#print("START")
INPUT_CSV = snakemake.input["fdp"]

if isinstance(INPUT_CSV, str):
    INFILES = [INPUT_CSV]
else:
    INFILES = INPUT_CSV

ANNOTATION_TXT = snakemake.input["pairs"]
#print(ANNOTATION_TXT)
WINDOW_FACTOR = snakemake.params["window_factor"]

STATS_CSV = snakemake.output["stats_csv"]
PXD = snakemake.wildcards["pride_id"]
#When work on openprot subsets
try:
    DB = snakemake.wildcards["database"]
except:
    DB = "open"
APPROACH = snakemake.wildcards["approach"]
SEARCH_TYPE = snakemake.wildcards["search_type"]


required_cols = ["score","q_value", "lower_bound_fdp", "paired_fdp"]

subsets = ['canonical', 'noncanonical']

# List to hold the stats at 1% FDR for each database-dataset. Will be concat later
stats_series = []

# Extract data
for file_ in INFILES:
    print(file_)
    if not os.path.exists(file_):
        print(f"Warning: {file_} not found, skipping.")
        continue
        
    run_name = os.path.basename(file_).split(".")[0]
    #print(run_name)
    # Extract subset name if present
    subset_name = identify_subset(run_name, subsets)
    print(subset_name)
    with open(file_, "r") as f:
        df = pd.read_csv(f, sep=",")

        for col in required_cols:
            if col not in df.columns:
                print(f"Error: missing column {col} in {file_}")
                continue  # or sys.exit(1)
        if df.empty:
            print(f"Warning: {file_} if empty")
            continue
        
        df[["q_value", "lower_bound_fdp", "paired_fdp"]] *= 100
        
        #select rolling window
        if WINDOW_FACTOR:
            rolling_window = get_rolling_window(df, WINDOW_FACTOR)
        else:
            rolling_window = get_rolling_window(df)
        #smooth
        df = average_runs(df,rolling_window)
        
        stats = get_stats(df, colname="peptide", annotation_txt=ANNOTATION_TXT)
        # Update stats list
        stats.update({"sample": run_name, "subset":subset_name})
        stats_series.append(pd.Series(stats))

# Concat all stats in a df and save to csv
if stats_series:
    stats_df = pd.concat(stats_series, axis=1).transpose()
else:
    stats_df = pd.DataFrame()

stats_df["dataset"] = PXD
stats_df["database"] = DB
stats_df["search_type"] = SEARCH_TYPE
stats_df["approach"] = APPROACH

with open(STATS_CSV, "w") as f:
    stats_df.to_csv(f,index=False)