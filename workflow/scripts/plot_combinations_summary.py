import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from utils import plot_comb_summary, plot_subsets_n

FDP_DB = snakemake.input["fdp_db"]
FDP_SUB = snakemake.input["fdp_sub"]

SUM_DB = snakemake.output["sum_db"]
SUM_SUB = snakemake.output["sum_sub"]
SUM_SUB_N = snakemake.output["sum_sub_n"]

custom_order_db = snakemake.params["custom_order_db"]
custom_order_sub = snakemake.params["custom_order_sub"]
custom_order_sg = snakemake.params["custom_order_sg"]

#read files
fdp_db=pd.read_csv(FDP_DB)
fdp_sub=pd.read_csv(FDP_SUB)

#custom order of database according to config
custom_order_db_type = pd.CategoricalDtype(categories=custom_order_db, ordered=True)
fdp_db['database'] = fdp_db['database'].astype(custom_order_db_type)

#custom order of subsets according to config
custom_order_sub_type = pd.CategoricalDtype(categories=custom_order_sub, ordered=True)
fdp_sub['subset'] = fdp_sub['subset'].astype(custom_order_sub_type)

#custom order for search_group
fdp_sub["search_group"]=fdp_sub.search_type+"_"+fdp_sub.group_type
custom_order_sg_type=pd.CategoricalDtype(categories=custom_order_sg, ordered=True)
fdp_sub['search_group'] = fdp_sub['search_group'].astype(custom_order_sg_type)

#Convert to numeric 
columns_map={"Lower bound":"lower_bound","Paired method":"upper_bound"}

for old_col, new_col in columns_map.items():
    fdp_db[new_col]=fdp_db[old_col].apply(lambda x: float(x.replace("%","")))
    fdp_sub[new_col]=fdp_sub[old_col].apply(lambda x: float(x.replace("%","")))


#Plot FDP summary
value_vars= list(columns_map.values())

for (colum_cat, df, suptitle, save_path, sharey) in zip(["database","subset", ], [fdp_db, fdp_sub, ] , ["False Discovery Proportion at FDR 1% by database" , "False Discovery Proportion at FDR 1% by peptide class in OpenProt", ], [SUM_DB, SUM_SUB], [True, False]):
    id_vars=[colum_cat, 'search_type', 'group_type', 'approach']
    n_row=len(df.search_type.unique())
    n_col=len(df[colum_cat].unique())
    #print(id_vars,value_vars,n_row,n_col,suptitle,colum_cat,sharey)
    plot_comb_summary(df,id_vars,value_vars,n_row,n_col,suptitle,colum_cat,sharey)
    plt.savefig(save_path)
    plt.close()

#Plot Identifications summary
suptitle="Number of identifications across samples, FDR 1% OpenProt"
plot_subsets_n(fdp_sub,suptitle)
plt.savefig(SUM_SUB_N)
plt.close()