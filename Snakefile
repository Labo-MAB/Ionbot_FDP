"""
This pipeline estimate the False Discovery Proportion with FDRbench on TPP and FragPipe
ms runs. For each FDR approach (classic, groupwise), the pipeline will
generate a figures that compare the FDP across different databases and datasets.
For Openprot, one additional figure will be generated to compare the FDP across
different peptide subsets (i.e. canonical and non-canonical
peptide).

Note, this pipeline uses a modified version of FDRbench (???)

snakemake --cores all --use-conda --resources mem_gb=15
"""

import os


configfile: "config/config.yaml"


#include: "workflow/rules/generate_entrapment_db.smk"

#directories
results_peptide_dir = os.path.join(config["results_dir"], config["results_subdirs"]["peptide_level"])
results_figures_dir = os.path.join(config["results_dir"], config["results_subdirs"]["figures"])
data_runs_peptide_dir = os.path.join(config["data_dir"], config["data_subdirs"]["runs_peptide"])
data_entrapment_dir = os.path.join(config["data_dir"], config["data_subdirs"]["entrapment"])
qc_figures_dir = config["qc_figures"]

def get_fdp_files(wc):
    """
    Get the FDP files for the following wildcards.
    search_type: TPP | FragPipe
    groupe_type: PTM
    approach: classic | groupwise
    """
    files = []
    for pride_id in config["pride_ids"]:
        for sample in config["pride_ids"][pride_id]:
            for database in config["db_names"]:
                files.append(
                    f"{results_peptide_dir}/{wc.search_type}_{wc.group_type}/{pride_id}-{database}/{wc.approach}/{sample}_fdp.csv"
                    )
    return files

def get_subset_fdp_files(wc):
    files = []
    subsets = config["subset"]
    for pride_id in config["pride_ids"]:
        for sample in config["pride_ids"][pride_id]:
            files.extend([
                f"{results_peptide_dir}/{wc.search_type}_{wc.group_type}/{pride_id}-openprot/{wc.approach}/subsets/{subset}_{sample}_fdp.csv"
                for subset in subsets
            ])
    return files


rule all:
    input:
        # To initially generate the entrapment databases
        # expand(
        #     "data/entrapment/{level}_{database}.fasta",
        #     level=["peptide", "protein"],
        #     database=[os.path.splitext(db)[0] for db in config["databases"]]
        # ),
        # To generate the peptide-level FDP figures
        expand(
            results_figures_dir+"/{search_type}_{group_type}/{approach}_peptide_fdp.svg",
            approach=config["approach"],
            search_type=config["search_type"],
            group_type=config["group_type"],
        ),
        # To generate the peptide-level FDP figures for OpenProt and peptide subsets
        expand(
            results_figures_dir+"/{search_type}_{group_type}/{approach}_peptide_openprot_subset.svg",
            approach=config["approach"],
            search_type=config["search_type"],
            group_type=config["group_type"],
        ),
        f"{results_peptide_dir}/all_stats.csv",
        f"{results_peptide_dir}/all_subsets_stats.csv",
        f"{results_peptide_dir}/all_bysample_stats.csv",
        f"{results_peptide_dir}/all_bysample_stats_subsets.csv",
        # To visualise FDP across parameters combinations
        #f"{results_figures_dir}/all_bysample_stats.svg",
        #f"{results_figures_dir}/all_bysample_stats_subsets.svg",
        #f"{results_figures_dir}/all_bysample_stats_subsets_n.svg",
        #To select thresholds per sample
        #f"{results_peptide_dir}/noncanonical_groupwise_qvalue_thresholds.csv",
        #f"{results_figures_dir}/noncanonical_groupwise_qvalue_thresholds.svg",

#
rule filter_peptide_csv:
    """ Format the data into tsv
        to make it compatible with FDRbench. For the runs with OpenProt, also
        split data into canonical and non-canonical peptides
        categories. """
    input:
        engine= data_runs_peptide_dir + "/{search_type}/{pride_id}-{database}/groupwalk_output_{database}-{sample}_prep.csv",
        pairs=lambda wc: f"{data_entrapment_dir}/peptide_{config['db_names'][wc.database]}.txt",
    output:
        expand(
            results_peptide_dir + "/{{search_type}}/{{pride_id}}-{{database}}/{approach}/{{sample}}.tsv",
            approach=config["approach"]
        )
    params:
        # Directory use to generate output path in script
        outdir = results_peptide_dir + "/{search_type}/{pride_id}-{database}/",
        q_values_names = config["q_values_names"],
    wildcard_constraints:
        pride_id="PXD[0-9]{6}",
    resources:
        mem_gb=8,
    script:
        "workflow/scripts/filter_peptide_csv.py"


rule filter_peptide_subset_csv:
    """ For each tsv of identified peptides with OpenProt, split the data into
        multiple files based on the peptide subset (canonical, non-canonical). """
    input:
        engine= data_runs_peptide_dir + "/{search_type}/{pride_id}-openprot/groupwalk_output_openprot-{sample}_prep.csv",
        #degeneracy=f'data/fasta/{config["db_names"]['openprot']}_degeneracy.tsv',
        pairs=f"{data_entrapment_dir}/peptide_{config['db_names']['openprot']}.txt",
    output:
        expand(
            results_peptide_dir + "/{{search_type}}/{{pride_id}}-openprot/{approach}/subsets/{subset}_{{sample}}.tsv",
            approach=config["approach"],
            subset=config["subset"]
        )
    params:
        outdir = results_peptide_dir + "/{search_type}/{pride_id}-openprot/",
        q_values_names = config["q_values_names"],
    resources:
        mem_gb=8,
    script:
        "workflow/scripts/filter_peptide_subset_csv.py"


rule calculate_peptide_fdp:
    " Calculate the peptide-level FDP. Ignore the "
    input:
        tsv = results_peptide_dir + "/{search_type}/{pride_id}-{database}/{approach}/{sample}.tsv",
        pairs = lambda wc: f"{data_entrapment_dir}/peptide_{config['db_names'][wc.database]}.txt",
    output:
        fdp = results_peptide_dir + "/{search_type}/{pride_id}-{database}/{approach}/{sample}_fdp.csv"
    params:
        fdrbench = config["path"]["fdrbench"],
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
        approach="|".join(config["approach"]),
        sample="[A-Za-z0-9\-_]*" # Else it matches parent folder name
    resources:
        mem_gb=10,
    shell:
        "java -Xmx10g -jar {params.fdrbench} "
        "-i {input.tsv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        '-score "score:0"'


rule calculate_subset_peptide_fdp:
    """
    Calculate the peptide-level FDP for the identified peptide subsets with 
    OpenProt.
    NOTE: Some subsets in some runs will contain no identified peptides. In these
          cases, we create empty files to not break the workflow.
    """
    input:
        tsv = results_peptide_dir + "/{search_type}/{pride_id}-openprot/{approach}/subsets/{subset}_{sample}.tsv",
        pairs = f"{data_entrapment_dir}/peptide_{config['db_names']['openprot']}.txt",
    output:
        fdp = results_peptide_dir + "/{search_type}/{pride_id}-openprot/{approach}/subsets/{subset}_{sample}_fdp.csv",
    params:
        fdrbench = config["path"]["fdrbench"],
        fdp_header = "peptide,q_value,score,combined_fdp,n_t,n_p,paired_fdp,n_p_t_s,n_p_s_t,vt,lower_bound_fdp"
    resources:
        mem_gb=10,
    shell:
        """
        if [[ $(wc -l < {input.tsv}) -gt 1 ]]
        then
            java -Xmx10g -jar {params.fdrbench} \
            -i {input.tsv} \
            -fold 1 \
            -pep {input.pairs} \
            -level peptide \
            -o {output.fdp} \
            -score \"score:0\"
        else
            echo {params.fdp_header} > {output.fdp}
        fi
        """


rule plot_peptide_fdp:
    """ Plot the averaged FDP across samples for peptide level. Each column
        represents a different database and each row a different dataset Also
        produc a QC figure to check the FDP figure for all individual samples."""
    input:
        fdp=get_fdp_files,
    output:
        avg_fdp= results_figures_dir + "/{search_type}/{approach}_peptide_fdp.svg",
        qc= qc_figures_dir + "/{search_type}_{approach}_peptide_fdp.pdf",
        stats_csv= results_peptide_dir + "/{search_type}/{approach}_stats.csv"
    params:
        pxd=config["pride_ids"],
        databases=config["db_names"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_classic_peptide_fdp.py"


rule plot_peptide_subset_fdp:
    """ Plot the averaged FDP across samples for peptide level. Each column
        represents a different subset of peptides (canonical and 
        non-canonical) and each row a different dataset. """
    input:
        fdp=get_subset_fdp_files,
    output:
        avg_fdp= results_figures_dir + "/{search_type}/{approach}_peptide_openprot_subset.svg",
        qc= qc_figures_dir + "/{search_type}_{approach}_peptide_openprot_subset.pdf",
        stats_csv= results_peptide_dir + "/{search_type}/{approach}_stats_subset.csv"
    params:
        pxd=config["pride_ids"],
        databases=config["db_names"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_openprot_subset_fdp.py"

rule group_stats_csv:
  """ Merge all the stats of a given search_type, group_type and approach
      combination. """
  input:
      stats_csv=expand(
          results_peptide_dir + "/{search_type}/{approach}_stats.csv",
          search_type = config["search_type"],
          approach = config["approach"],
      )
  output:
      merged_csv= results_peptide_dir + "/all_stats.csv"
  script:
      "workflow/scripts/concat_csv.py"

rule group_subset_stats_csv:
    """ Merge all the stats of subsets of a given search_type, group_type and approach
        combination. """
    input:
        stats_csv=expand(
            results_peptide_dir + "/{search_type}_{group_type}/{approach}_stats_subset.csv",
            search_type = config["search_type"],
            group_type = config["group_type"],
            approach = config["approach"],
        )
    output:
        merged_csv= results_peptide_dir + "/all_subsets_stats.csv"
    script:
        "workflow/scripts/concat_csv.py"


rule get_bysample_stats:
    """ Summarise data of a given search_type, group_type and approach
      combination without smoothing the data. """
    input:
        fdp=lambda wc: [
             results_peptide_dir + f"/{wc.search_type}/{wc.pride_id}-{wc.database}/{wc.approach}/{sample}_fdp.csv"
            for sample in config["pride_ids"][wc.pride_id]
        ]
    output:
        stats_csv= results_peptide_dir + "/{search_type}/{pride_id}-{database}/{approach}/bysample_stats.csv"
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/summarise_bysample_fdp.py"

rule group_bysample_stats:
    input:
        stats_csv=expand(
                results_peptide_dir + "/{search_type}/{pride_id}-{database}/{approach}/bysample_stats.csv",
                search_type=config["search_type"],
                approach=config["approach"],
                pride_id=config["pride_ids"],
                database=config["db_names"],
        )
    output:
        merged_csv= results_peptide_dir + "/all_bysample_stats.csv"
    script:
        "workflow/scripts/concat_csv.py"

rule get_subset_bysample_stats:
    """ Summarise data of a given search_type, group_type, approach and subset in OpenProt
      combination without smoothing the data. """
    input:
        fdp=lambda wc: [
            results_peptide_dir + f"/{wc.search_type}/{wc.pride_id}-openprot/{wc.approach}/subsets/{wc.subset}_{sample}_fdp.csv"
            for sample in config["pride_ids"][wc.pride_id]
        ]
    output:
        stats_csv= results_peptide_dir + "/{search_type}/{pride_id}-openprot/{approach}/subsets/{subset}_bysample_stats_subsets.csv"
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/summarise_bysample_fdp.py"

rule group_subset_bysample_stats:
    input:
        stats_csv=expand(
                results_peptide_dir + "/{search_type}/{pride_id}-openprot/{approach}/subsets/{subset}_bysample_stats_subsets.csv",
                search_type=config["search_type"],
                approach=config["approach"],
                pride_id=config["pride_ids"],
                subset=config["subset"],
        )
    output:
        merged_csv= results_peptide_dir + "/all_bysample_stats_subsets.csv"
    script:
        "workflow/scripts/concat_csv.py"

#rule plot_combinations_summary:
#    """Plot FDP and percentage of subsets total discoveries of a given search_type, group_type, approach and subset combination for FDR 1% threshold. """
#    input:
#        fdp_db = results_peptide_dir + "/all_bysample_stats.csv",
#        fdp_sub = results_peptide_dir + "/all_bysample_stats_subsets.csv"
#    output:
#        sum_db = results_figures_dir + "/all_bysample_stats.svg",
#        sum_sub = results_figures_dir + "/all_bysample_stats_subsets.svg",
#        sum_sub_n = results_figures_dir + "/all_bysample_stats_subsets_n.svg"
#    params:
#        custom_order_db=config["db_names"],
#        custom_order_sub=config["subset"],
#        custom_order_sg=[f"{s}_{g}" for s in config["search_type"] for g in config["group_type"]]
#    conda:
#        "envs/python.yaml"
#    script:
#        "workflow/scripts/plot_combinations_summary.py"

# HERE SELECT RANKS
#rule get_noncanonical_groupwise_qvalue_thresholds:
#    input:
#        merged_csv = results_peptide_dir + "/all_bysample_stats_subsets.csv",
#        input_dir = results_peptide_dir
#    output:
#        thresholds_csv = results_peptide_dir + "/noncanonical_groupwise_qvalue_thresholds.csv",
#        thresholds_svg = results_figures_dir + "/noncanonical_groupwise_qvalue_thresholds.svg"
#    params:
#        filter={"subset":"noncanonical","approach":"groupwise"},
#        custom_order_search=config["search_type"]
#    conda:
#        "envs/python.yaml"
#    script:
#        "workflow/scripts/get_qval_threshold.py"
