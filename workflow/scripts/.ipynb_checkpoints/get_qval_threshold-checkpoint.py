import pandas as pd
import matplotlib.pyplot as plt
import math

from utils import plot_qval_thresholds, get_rolling_window

MERGED_CSV=snakemake.input["merged_csv"] #contains reference file locations according to path_columns
INPUT_DIR=snakemake.input["input_dir"]
THRESHOLDS_CSV=snakemake.output["thresholds_csv"]
THRESHOLDS_SVG=snakemake.output["thresholds_svg"]
try:
    FILTER=snakemake.params["filter"] #dictionary column:value
except:
    FILTER=None
custom_order_search = snakemake.params["custom_order_search"]

#Convert to numeric
stats_df=pd.read_csv(MERGED_CSV)
stats_df["lower_bound"]=stats_df["Lower bound"].apply(lambda x: float(x.replace("%","")))
stats_df["upper_bound"]=stats_df["Paired method"].apply(lambda x: float(x.replace("%","")))

#Filter merged csv if needed; By default all conditions are logicaly AND (&)
if FILTER:
    for column,value in FILTER.items():
        if isinstance(value,list):
            stats_df = stats_df[stats_df[column].isin(value)]
        else:
            stats_df = stats_df[stats_df[column]==value]

#Create output df
path_columns=['sample', 'subset', 'dataset', 'database', 'search_type', 'group_type', 'approach']
threshold_df=pd.DataFrame(columns=path_columns)

for i, row in stats_df.iterrows():
    """
     If cutoff FDP is < 1%, then select either q-value for FDP < 1% or a minimal FDP, which ever is available.
     If cutoff FDP or it's q-value are >5%, then set q-value threshold 0.1%.
    """
    j=len(threshold_df)
    threshold_df.loc[j,path_columns]= row[path_columns]
    
    path = f"{INPUT_DIR}/{row.search_type}_{row.group_type}/{row.dataset}-{row.database}/{row.approach}/subsets/{row['sample']}.csv"
    print(path)
    df = pd.read_csv(path)

    df[["q_value", "paired_fdp", "lower_bound_fdp"]] *= 100

    #apply smoothing
    ROLLING_WINDOW = get_rolling_window(df)
    df=df[["q_value", "paired_fdp", "lower_bound_fdp", "score"]].rolling(window=ROLLING_WINDOW).mean()

    min_fdp, max_score_FDP_cutoff, fdp_cutoff, fdp_cutoff_q_min, fdp_cutoff_q_max, fail_sel_cutoff  = [None]*6

    min_fdp = df.paired_fdp.min()
    max_score_FDP_cutoff=df[(df.paired_fdp.isna()==False)&(df.paired_fdp<=1)].score.max()
    tmp=df[(df.paired_fdp.isna()==False)&(df.score<=max_score_FDP_cutoff)&(df.paired_fdp<=1)]
    fdp_cutoff=tmp.paired_fdp.max()
    fdp_cutoff_q_min=tmp.q_value.min()
    fdp_cutoff_q_max=tmp.q_value.max()
    fail_sel_cutoff= pd.isna(max_score_FDP_cutoff) or fdp_cutoff_q_max > 5

            
    threshold_df.loc[j, [
        "min_fdp", "max_score_FDP_cutoff", "fdp_cutoff", "fdp_cutoff_q_min", "fdp_cutoff_q_max", "fail_sel_cutoff",
    ]] = [
        min_fdp, max_score_FDP_cutoff, fdp_cutoff, fdp_cutoff_q_min, fdp_cutoff_q_max, fail_sel_cutoff
    ]
    
threshold_df["q_sel_final"] = threshold_df.apply(lambda x: 0.1 if x["fail_sel_cutoff"] else x["fdp_cutoff_q_max"], axis=1)
threshold_df["fdp_final"] = threshold_df.apply(lambda x: x["min_fdp"] if x["fail_sel_cutoff"] else x["fdp_cutoff"], axis=1)
threshold_df.to_csv(THRESHOLDS_CSV,index=False)

#custom order on search_type for visualisation
custom_order_search_type = pd.CategoricalDtype(categories=custom_order_search, ordered=True)
threshold_df['search_type'] = threshold_df['search_type'].astype(custom_order_search_type)

#Plot
for (database, approach, subset),data in threshold_df.groupby(["database", "approach", "subset"]):
    suptitle=f"Relationship between selected q-value threshold and corresponding FDP\n in samples for {database} database, {approach} approach ({ 'all' if subset is None else subset} subset)"
    plot_qval_thresholds(data,suptitle)
    plt.savefig(THRESHOLDS_SVG)
    plt.close()
    