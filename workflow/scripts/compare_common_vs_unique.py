import pandas as pd

MERGED_CSV = snakemake.input["merged_csv"]
COUNT = snakemake.output["count"]

with open(MERGED_CSV, "r") as f:
    df = pd.read_csv(f, index_col=0)

filtered_df = df[(df.approach == "classic") & (df.search_type == "OpenSearch")]
filtered_df = filtered_df[["Total discoveries", "dataset", "subset", "group_type"]]
filtered_df.rename(columns={"Total discoveries": "identified"}, inplace=True)

columns = ["common", "unique_canonical", "unique_noncanonical"]
pivot_df = filtered_df.pivot(
    index=["group_type", "dataset"], columns="subset", values="identified"
)

pivot_df["unique"] = pivot_df.unique_canonical + pivot_df.unique_noncanonical
pivot_df["proportion"] = pivot_df.unique / pivot_df.common

pivot_df.index

with open(COUNT, "w") as f:
    pivot_df.to_csv(f)
