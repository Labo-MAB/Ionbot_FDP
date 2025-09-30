"""
This rule is meant to compare score ranks between entrapment and non-entrapment runs, and different filtering approaches.
Pathes to data are defined in config.yaml.
"""

configfile: "config/config.yaml"

nonentr_data_tpp_dir = os.path.join(config["nonentr_data"]["tpp"])
nonentr_data_fragpipe_dir = os.path.join(config["nonentr_data"]["fragpipe"])

results_peptide_dir = os.path.join(config["results_dir"], config["results_subdirs"]["peptide_level"])

rule get_ranks_nonentr_1fdr_bysamp:
    """
    Get max rank of peptide-level data filtered by 1% classic q-value globaly.
    """
    input:
        csv = expand(
                "{nonentr_data}/{pride_id}/{pride_id}-{database}/groupwalk_output_{{sample}}_{database}_PeptideProphet.csv",
                                search_type=config["search_type"],
                pride_id = config["pride_ids"],
                database = config["db_names"],
                nonentr_data = [nonentr_data_tpp_dir , nonentr_data_fragpipe_dir]
        )
    params:
        subsets = None ,
        q_values_names = config["q_values_names"] ,
        percent = 1 ,
        psm_to_pep = False
    output:
        csv_out = expand(
                results_peptide_dir + "/{search_type}/{pride_id}-{database}/{approach}/{sample}_ranks_nonentr_1fdr.csv",
                approach=config["approach"],
    )
    script:
        "workflow/scripts/get_ranks_fdr.py"

rule group_ranks_nonentr_1fdr_bysamp:
    input:
        stats_csv=expand(
                results_peptide_dir + "/{search_type}/{pride_id}-{database}/{approach}/{sample}_ranks_nonentr_1fdr.csv",
                search_type=config["search_type"],
                approach=config["approach"],
                pride_id=config["pride_ids"],
                database=config["db_names"],
        )
    output:
        merged_csv= results_peptide_dir + "/ranks/ranks_nonentr_1fdr_bysamp.csv"
    script:
        "workflow/scripts/concat_csv.py"