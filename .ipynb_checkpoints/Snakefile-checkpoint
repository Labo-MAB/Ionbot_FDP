"""
This pipeline estimate the False Discovery Proportion with FDRbench on Ionbot
ms runs. For each FDR approach (classic, groupwalk, groupwise), the pipeline will
generate a figures that compare the FDP across different databases and datasets.
For Openprot, one additional figure will be generated to compare the FDP across
different peptide subsets (i.e. canonical and non-canonical
peptide).

Note, this pipeline uses a modified version of FDRbench 
"""

import os


configfile: "config/config.yaml"


#include: "workflow/rules/generate_entrapment_db.smk"


#directories
results_peptide_dir = os.path.join(config["results_dir"], config["results_subdirs"]["peptide_level"])
results_figures_dir = os.path.join(config["results_dir"], config["results_subdirs"]["figures"])
data_runs_peptide_dir = os.path.join(config["data_dir"], config["data_subdirs"]["runs_peptide"])
data_entrapment_dir = os.path.join(config["entrapment"])
qc_figures_dir = config["qc_figures"]

def get_fdp_files(wc):
    """
    Get the FDP files for the following wildcards.
    search_type:
    groupe_type: 
    approach: 
    """
    files = []
    for pride_id in config["pride_ids"]:
        for sample in config["pride_ids"][pride_id]:
            for database in config["db_names"]:
                files.append(
                    f"{results_peptide_dir}/{wc.search_type}_{wc.group_type}/{pride_id}-{database}/{wc.approach}/{sample}_fdp.csv"
                    )
    return files

#def get_protein_files(wc):
#    """ Get the FDP files for the given fdr approach. If consider_replicate is True,
#        file names will also contains the replicate number/letter. """
#    files = []
#    for pride_id in config["pride_ids"]:
#        for basename in config["pride_ids"][pride_id]:
#            for database in config["db_names"]:
#                files.append(
#                    f"results/proteins/{pride_id}/{database}/{basename}_fdp.csv"
#                )
#
#    return files

def get_subset_fdp_files(wc):
    files = []
    subsets = config["subset"]
    for pride_id in config["pride_ids"]:
        for sample in config["pride_ids"][pride_id]:
            files.extend([
                f"{results_peptide_dir}/{wc.search_type}_{wc.group_type}/{pride_id}-open/{wc.approach}/subsets/{subset}_{sample}_fdp.csv"
                for subset in subsets
            ])
    return files

#ruleorder: regroup_ionbot_files > filter_peptide_csv > filter_peptide_subset_csv
ruleorder: filter_peptide_csv > filter_peptide_subset_csv

rule all:
    input:
        # To initially generate the entrapment databases
        # expand(
        #     "data/entrapment/{level}_{database}.fasta",
        #     level=["peptide", "protein"],
        #     database=[os.path.splitext(db)[0] for db in config["databases"]]
        # ),
        #To regroup raw files
        #expand(
        #    data_runs_peptide_dir + "/{search_type}_{group_type}/{pride_id}-{database}/{sample}.csv",
        #    search_type=config["search_type"],
        #    group_type=config["group_type"],
        #    pride_id=config["pride_ids"].keys(),
        #    database=config["db_names"].keys(),
        #    sample=[s for pid in config["pride_ids"] for s in config["pride_ids"][pid]]
        #),
        # To generate the peptide-level FDP figures
        expand(
            results_figures_dir + "/{search_type}_{group_type}/{approach}_peptide_fdp.svg",
            approach=config["approach"],
            search_type=config["search_type"],
            group_type=config["group_type"],
        ),
        # To generate the peptide-level FDP figures for OpenProt and peptide subsets
        expand(
            results_figures_dir + "/{search_type}_{group_type}/{approach}_peptide_open_subset.svg",
            approach=config["approach"],
            search_type=config["search_type"],
            group_type=config["group_type"],
        ),
        # To generate the protein-level FDP figures for each databases
        #"results/figures/protein_fdp.svg"
        f"{results_peptide_dir}/all_stats.csv",
        f"{results_peptide_dir}/all_subsets_stats.csv",
        #"results/peptides_level/common_vs_unique.csv",
        f"{results_peptide_dir}/all_nonsmoothed_bysample_stats.csv",
        f"{results_peptide_dir}/all_nonsmoothed_bysample_stats_subsets.csv",
        # To visualise FDP across parameters combinations
        f"{results_figures_dir}/all_nonsmoothed_bysample_stats.svg",
        f"{results_figures_dir}/all_nonsmoothed_bysample_stats_subsets.svg",
        f"{results_figures_dir}/all_nonsmoothed_bysample_stats_subsets_n.svg",
        #To select thresholds per sample
        #f"{results_figures_dir}/noncanonical_groupwise_qvalue_thresholds.csv",
        #f"{results_figures_dir}/noncanonical_groupwise_qvalue_thresholds.svg",
        #f"{results_figures_dir}/noncanonical_groupwalk_qvalue_thresholds.csv",
        #f"{results_figures_dir}/noncanonical_groupwalk_qvalue_thresholds.svg"



#rule get_peptide_uniqueness:
#    """ Digestion each of the fasta file and check which peptides are uniques. """
#    input:
#        fasta="data/fasta/{database}.fasta",
#    output:
#        degeneracy="data/fasta/{database}_degeneracy.tsv",
#    resources:
#        mem_gb=8,
#    script:
#        "workflow/scripts/get_peptide_uniqueness.py"

#rule regroup_ionbot_files:
#    """regroup ionbot output files, received from collaborator, to match wildcard logic of the pipeline."""
#    params:
#        raw_dir=config["raw_dir"],
#        data_dir=data_runs_peptide_dir,
#        raw_search_group=config["raw_to_dataruns_peptide_level"],
#        raw_database_suffix=config["raw_to_dataruns_peptide_level_subdirs_suffix"],
#        pride_id_sample=config["pride_ids"]
#
#        #gwalk_out=expand(
#        #    config["raw_dir"] + "/{search_group}/{pride_id}-{database_sufix}/{{sample}}-{{database}}-group-walk-output.csv.gz",
#        #    search_group=config["raw_to_dataruns_peptide_level"].keys(),
#        #    pride_id=config["pride_ids"].keys(),
#        #    database_sufix=config["raw_to_dataruns_peptide_level_subdirs_suffix"].keys(),
#        #)
#    output:
#        csv=data_runs_peptide_dir + "/{search_type}_{group_type}/{pride_id}-{database}/{sample}.csv"
#    script:
#        "workflow/scripts/regroup_ionbot_files.py"

rule filter_peptide_csv:
    """ Split csv into the different q-value methods and format the data into tsv
        to make it compatible with FDRbench. For the runs with OpenProt, also
        split data into canonical and non-canonical peptides
        categories. """
    input:
        ionbot= data_runs_peptide_dir + "/{search_type}_{group_type}/{pride_id}-{database}/{sample}.csv",
        #degeneracy=lambda wc:f'data/fasta/{config["db_names"][wc.database]}_degeneracy.tsv',
        pairs=lambda wc: f"{data_entrapment_dir}/peptide_{config['db_names'][wc.database]}.txt",
    output:
        expand(
            results_peptide_dir + "/{{search_type}}_{{group_type}}/{{pride_id}}-{{database}}/{approach}/{{sample}}.tsv",
            approach=config["approach"]
        )
    params:
        # Directory use to generate output path in script
        outdir= results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-{database}/",
    wildcard_constraints:
        pride_id="PXD[0-9]{6}",
    resources:
        mem_gb=8,
    script:
        "workflow/scripts/filter_peptide_csv.py"


rule filter_peptide_subset_csv:
    """ For each tsv of identified peptides with open, split the data into
        multiple files based on the peptide subset (canonical, non-canonical) and on the FDR approach (classical,
        groupwise). """
    input:
        ionbot= data_runs_peptide_dir + "/{search_type}_{group_type}/{pride_id}-open/{sample}.csv",
        #degeneracy=f'data/fasta/{config["db_names"]['open']}_degeneracy.tsv',
        pairs=f"{data_entrapment_dir}/peptide_{config['db_names']['open']}.txt",
    output:
        expand(
            results_peptide_dir + "/{{search_type}}_{{group_type}}/{{pride_id}}-open/{approach}/subsets/{subset}_{{sample}}.tsv",
            approach=config["approach"],
            subset=config["subset"]
        )
    params:
        outdir= results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-open/",
    resources:
        mem_gb=8,
    script:
        "workflow/scripts/filter_peptide_subset_csv.py"



#rule filter_protein_csv:
#    " Reformat csv of identified peptide to make it compatible with FDRbench"
#    input:
#        csv="data/runs/proteins/{pride_id}-Prot-{database}/{run_id}-entrap-prot-{database}/ionbot.first.proteins.csv",
#    output:
#        tsv=temp("results/proteins/{pride_id}/{database}/{run_id}.tsv"),
#    wildcard_constraints:
#        database="|".join(config["db_names"].keys()),
#    script:
#        "workflow/scripts/filter_protein_csv.py"


rule calculate_peptide_fdp:
    " Calculate the peptide-level FDP. Ignore the "
    input:
        tsv= results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-{database}/{approach}/{sample}.tsv",
        pairs=lambda wc: f"{data_entrapment_dir}/peptide_{config['db_names'][wc.database]}.txt",
    output:
        fdp= results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-{database}/{approach}/{sample}_fdp.csv"
    params:
        fdrbench=config["path"]["fdrbench"],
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
        '-score "q_value:0"'


rule calculate_subset_peptide_fdp:
    """
    Calculate the peptide-level FDP for the identified peptide subsets with 
    OpenProt.
    NOTE: Some subsets in some runs will contain no identified peptides. In these
          cases, we create empty files to not break the workflow.
    """
    input:
        tsv= results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-open/{approach}/subsets/{subset}_{sample}.tsv",
        pairs=f"{data_entrapment_dir}/peptide_{config['db_names']['open']}.txt",
    output:
        fdp= results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-open/{approach}/subsets/{subset}_{sample}_fdp.csv",
    params:
        fdrbench=config["path"]["fdrbench"],
        fdp_header="peptide,q_value,score,combined_fdp,n_t,n_p,paired_fdp,n_p_t_s,n_p_s_t,vt,lower_bound_fdp"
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
            -score \"q_value:0\"
        else
            echo {params.fdp_header} > {output.fdp}
        fi
        """


#rule calculate_protein_fdp:
#    " Calculate the protein-level FDP for the classic FDR approach. "
#    input:
#        tsv="results/proteins/{pride_id}/{database}/{run_id}.tsv",
#    output:
#        fdp="results/proteins/{pride_id}/{database}/{run_id}_fdp.csv",
#    params:
#        config["path"]["fdrbench"],
#    resources:
#        mem_gb=10,
#    shell:
#        "java -jar {params} PXD"
#        "-i {input.tsv} "
#        "-level protein "
#        "-o {output.fdp} "
#        '-score "q_value:0"'


rule plot_peptide_fdp:
    """ Plot the averaged FDP across samples for peptide level. Each column
        represents a different database and each row a different dataset Also
        produc a QC figure to check the FDP figure for all indididual samples."""
    input:
        fdp=get_fdp_files,
    output:
        avg_fdp= results_figures_dir + "/{search_type}_{group_type}/{approach}_peptide_fdp.svg",
        qc= qc_figures_dir + "/{search_type}_{group_type}_{approach}_peptide_fdp.pdf",
        stats_csv= results_peptide_dir + "/{search_type}_{group_type}/{approach}_stats.csv"
    params:
        pxd=config["pride_ids"],
        databases=config["db_names"]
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
        avg_fdp= results_figures_dir + "/{search_type}_{group_type}/{approach}_peptide_open_subset.svg",
        qc= qc_figures_dir + "/{search_type}_{group_type}_{approach}_peptide_open_subset.pdf",
        stats_csv= results_peptide_dir + "/{search_type}_{group_type}/{approach}_stats_subset.csv"
    params:
        pxd=config["pride_ids"],
        databases=config["db_names"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_openprot_subset_fdp.py"


#rule plot_protein_fdp:
#    """ Plot the averaged FDP across samples for protein level. Each column
#        represents a different database and each row a different dataset Also
#        produc a QC figure to check the FDP figure for all indididual samples."""
#    input:
#        fdp=get_protein_files,
#    output:
#        avg_fdp="results/figures/protein_fdp.svg",
#
#        qc="qc/figures/protein_fdp.pdf",
#    params:
#        samples=config["pride_ids"],  # Sample name for each pride_id,
#        databases=config["db_names"],
#    conda:
#        "envs/python.yaml"
#    script:
#        "workflow/scripts/plot_protein_fdp.py"

rule group_stats_csv:
  """ Merge all the stats of a given search_type, group_type and approach
      combination. """
  input:
      stats_csv=expand(
          results_peptide_dir + "/{search_type}_{group_type}/{approach}_stats.csv",
          search_type = config["search_type"],
          group_type = config["group_type"],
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

#rule compare_common_vs_unique:
#    """ In the OpenProt subsets check how many common and unique peptides are
#        identified at 1% FDR. """
#    input:
#        merged_csv="results/peptide_level/all_stats.csv"
#    output:
#        count="results/peptides_level/common_vs_unique.csv"
#    script:
#        "workflow/scripts/compare_common_vs_unique.py"

rule get_nonsmoothed_bysample_stats:
    """ Summarise data of a given search_type, group_type and approach
      combination without smoothing the data. """
    input:
        fdp=lambda wc: [
            f for sample in config["pride_ids"][wc.pride_id]
            for f in [results_peptide_dir + f"/{wc.search_type}_{wc.group_type}/{wc.pride_id}-{wc.database}/{wc.approach}/{sample}_fdp.csv"]
            if os.path.exists(f)
        ]
    output:
        stats_csv= results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-{database}/{approach}/nonsmoothed_bysample_stats.csv"
    wildcard_constraints:
        pride_id="[A-Z0-9]+",
        database="canon|open|trembl",
        search_type="[A-Za-z]+",
        group_type="[A-Za-z]+",
        approach="classic|groupwise|groupwalk"
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/summarise_nonsmoothed_fdp.py"

rule group_nonsmoothed_bysample_stats:
    input:
        stats_csv=expand(
                results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-{database}/{approach}/nonsmoothed_bysample_stats.csv",
                search_type=config["search_type"],
                group_type=config["group_type"],
                approach=config["approach"],
                pride_id=config["pride_ids"],
                database={"canon" : None, "trembl" : None, "open" : None},
        )
    output:
        merged_csv= results_peptide_dir + "/all_nonsmoothed_bysample_stats.csv"
    script:
        "workflow/scripts/concat_csv.py"

rule get_subset_nonsmoothed_bysample_stats:
    """ Summarise data of a given search_type, group_type, approach and subset in OpenProt
      combination without smoothing the data. """
    input:
        fdp=lambda wc: [
            results_peptide_dir + f"/{wc.search_type}_{wc.group_type}/{wc.pride_id}-open/{wc.approach}/subsets/{wc.subset}_{sample}_fdp.csv"
            for sample in config["pride_ids"][wc.pride_id]
        ]
    output:
        stats_csv= results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-open/{approach}/subsets/{subset}_nonsmoothed_bysample_stats_subsets.csv"
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/summarise_nonsmoothed_fdp.py"

rule group_subset_nonsmoothed_bysample_stats:
    input:
        stats_csv=expand(
                results_peptide_dir + "/{search_type}_{group_type}/{pride_id}-open/{approach}/subsets/{subset}_nonsmoothed_bysample_stats_subsets.csv",
                search_type=config["search_type"],
                group_type=config["group_type"],
                approach=config["approach"],
                pride_id=config["pride_ids"],
                subset=config["subset"],
        )
    output:
        merged_csv= results_peptide_dir + "/all_nonsmoothed_bysample_stats_subsets.csv"
    script:
        "workflow/scripts/concat_csv.py"

rule plot_combinations_summary:
    """Plot FDP and percentage of subsets total discoveries of a given search_type, group_type, approach and subset combination for FDR 1% threshold. """
    input:
        fdp_db = results_peptide_dir + "/all_nonsmoothed_bysample_stats.csv",
        fdp_sub = results_peptide_dir + "/all_nonsmoothed_bysample_stats_subsets.csv"
    output:
        sum_db = results_figures_dir + "/all_nonsmoothed_bysample_stats.svg",
        sum_sub = results_figures_dir + "/all_nonsmoothed_bysample_stats_subsets.svg",
        sum_sub_n = results_figures_dir + "/all_nonsmoothed_bysample_stats_subsets_n.svg"
    params:
        custom_order_db = ["canon","trembl","open"],
        custom_order_sub=config["subset"],
        custom_order_sg=[f"{s}_{g}" for s in config["search_type"] for g in config["group_type"]]
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_combinations_summary.py"

rule get_noncanonical_groupwise_qvalue_thresholds:
    input:
        merged_csv = results_peptide_dir + "/all_nonsmoothed_bysample_stats_subsets.csv",
        input_dir = results_peptide_dir
    output:
        thresholds_csv = results_peptide_dir + "/noncanonical_groupwise_qvalue_thresholds.csv",
        thresholds_svg = results_figures_dir + "/noncanonical_groupwise_qvalue_thresholds.svg"
    params:
        filter={"subset":"noncanonical","approach":"groupwise"},
        custom_order_search=config["search_type"]
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/get_qval_threshold.py"

rule get_noncanonical_groupwalk_qvalue_thresholds:
    input:
        merged_csv = results_peptide_dir + "/all_nonsmoothed_bysample_stats_subsets.csv",
        input_dir = results_peptide_dir
    output:
        thresholds_csv = results_peptide_dir + "/noncanonical_groupwalk_qvalue_thresholds.csv",
        thresholds_svg = results_figures_dir + "/noncanonical_groupwalk_qvalue_thresholds.svg"
    params:
        filter={"subset":"noncanonical","approach":"groupwalk"},
        custom_order_search=config["search_type"]
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/get_qval_threshold.py"
