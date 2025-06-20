import pandas as pd

INPUT_CSV = snakemake.input["stats_csv"]
OUTPUT_CSV = snakemake.output["merged_csv"]

# Read all the csv
df_list = []
for file in INPUT_CSV:
    with open(file, "r") as f:
        df_list.append(pd.read_csv(f))

merged_csv = pd.concat(df_list)

with open(OUTPUT_CSV, "w") as f:
    merged_csv.to_csv(f, index=False)
