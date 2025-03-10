"""
This pipeline estimate the False Discovery Proportion with FDRbench on Ionbot
ms runs. This pipeline generate the entrapment databases and estimate the FDP,
but do not run Ionbot itself.

Note, this pipeline uses a modified version of FDRbench 
"""

import os


configfile: "config/config.yaml"


include: "workflow/rules/generate_entrapment_db.smk"


def get_fdp_files(wildcards):
    "Get the FDP files for the given fdr approach "
    files = []
    for pride_id in config["pride_ids"]:
        for basename in config["pride_ids"][pride_id]:
            for database in config["db_names"]:
                files.append(
                    f"results/{wildcards.approach}/{pride_id}/{database}/{basename}.csv"
                )
    return files


def get_grouped_fdp(wildcards):
    files = []
    for pride_id in config["pride_ids"]:
        for basename in config["pride_ids"][pride_id]:
            files.extend([
                f"results/all_{wildcards.approach}/{pride_id}/open/{basename}.csv",
                f"results/canonical_{wildcards.approach}/{pride_id}/open/{basename}.csv",
                f"results/noncanonical_{wildcards.approach}/{pride_id}/open/{basename}.csv",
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
        # To generate the peptide-level FDP
        expand(
            "results/figures/{approach}_{level}_fdp.svg",
            approach=["classic"],
            level=["peptide", "protein"]
        ),


rule filter_csv:
    " Reformat csv of identified peptide to make it compatible with FDRbench"
    input:
        csv="data/runs/{approach}_{level}/{pride_id}-{database}/{run_id}/ionbot.first.{level}s.csv",
    output:
        tsv=temp("results/{approach}_{level}/{pride_id}/{database}/{run_id}.tsv"),
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    script:
        "workflow/scripts/filter_{approach}_{level}.py"


rule filter_grouped_peptide_csv:
    """ Create csv files of identified peptide with the groupwalk and groupwise
        FDR with trembl and swissprot (canon) databases. """
    input:
        csv="data/runs/groupwalk_peptide/{pride_id}-{database}/{run_id}.csv",
    output:
        groupwalk="results/all_groupwalk_peptide/{pride_id}/{database}/{run_id}.tsv",
        groupwise="results/all_groupwise_peptide/{pride_id}/{database}/{run_id}.tsv",
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/filter_uniprot_grouped_peptide.py"


rule filter_subgroup_grouped_peptide_csv:
    """
    Create csv files of identified peptide with groupwalk and groupwise FDR.
    For each input file, create three new files: one with all identified common
    peptides, one with only canonical peptides, and one with only non-canonical peptides.
    This allow to latter evaluate the FDP for each of these categories separately.
    """
    input:
        csv="data/runs/groupwalk_peptide/{pride_id}-open/{run_id}.csv",
    output:
        groupwalk=expand("results/{subset}_groupwalk_peptide/{{pride_id}}/open/{{run_id}}.tsv",
                subset=["common", "unique_canonical", "unique_noncanonical"]),
        groupwise=expand("results/{subset}_groupwise_peptide/{{pride_id}}/open/{{run_id}}.tsv",
                subset=["common", "unique_canonical", "unique_noncanonical"]),
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/filter_openprot_grouped_peptide.py"


rule calculate_peptide_fdp:
    " Calculate the peptide-level FDP. Ignore the "
    input:
        tsv="results/{approach}_peptide/{pride_id}/{database}/{run_id}.tsv",
        pairs=lambda wildcards: f"data/entrapment/peptide_{config['db_names'][wildcards.database]}.txt",
    output:
        fdp="results/{approach}_peptide/{pride_id}/{database}/{run_id}_fdp.csv",
    params:
        config["path"]["fdrbench"],
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
        approach="|".join(["classic", "all_groupwalk", "all_groupwise"]),
    resources:
        mem_gb=15,
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        '-score "q_value:0"'


rule calculate_grouped_openprot_peptide_fdp:
    """ Calculate the peptide-level FDP with the groupwalk and groupwise FDR 
        approach separately for canonical and non-canonical peptides. """
    input:
        tsv="results/{approach}_peptide/{pride_id}/open/{run_id}.tsv",
        pairs=lambda wildcards: f"data/entrapment/peptide_{config['db_names']['open']}.txt",
    output:
        fdp="results/{approach}_peptide/{pride_id}/open/{run_id}_fdp.csv",
    params:
        config["path"]["fdrbench"],
    resources:
        mem_gb=15,
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
        approach="|".join(["canonical_groupwalk", "noncanonical_groupwalk",
                           "canonical_groupwise", "noncanonical_groupwise"]),
    log:
        "logs/calculate_peptide_fdp_{approach}_{pride_id}_{run_id}_open.log",
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        '-score "q_value:0"'


rule calculate_protein_fdp:
    " Calculate the protein-level FDP for the classic FDR approach. "
    input:
        tsv="results/classic_protein/{pride_id}/{database}/{run_id}.tsv",
    output:
        fdp="results/classic_protein/{pride_id}/{database}/{run_id}.csv",
    params:
        config["path"]["fdrbench"],
    resources:
        mem_gb=15,
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-level protein "
        "-o {output.fdp} "
        '-score "q_value:0"'


rule plot_fdp:
    """ Plot the averaged FDP across samples for both peptide and protein levels.
        Each column represents a different database and each row a diffent
        dataset. Also produce a QC figure to check the FDP figure for all 
        individual samples """
    input:
        fdp=get_fdp_files,
    output:
        avg_fdp="results/figures/{approach}_fdp.svg",
    params:
        qc="qc/figures/{approach}_fdp.pdf",
        samples=config["pride_ids"],  # Sample name for each pride_id,
        databases=config["db_names"],
        script=lambda wildcards: config["plot_script"][wildcards.approach],
    wildcard_constraints:
        approach="|".join([
            "classic_peptide", "classic_protein",
            "all_groupwalk_peptide", "all_groupwise_peptide",
        ])
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/{params.script}"


rule plot_grouped_peptides_openprot_fdp:
    """ With the OpenProt results, plot the averaged FDP across samples for both
        peptide and protein levels with the groupwalk and groupwise FDR approach.
        Instead of one column for each database, make one column for each
        of following categories: all identified elements (peptides or proteins),
        canonical elements, and non-canonical elements. """
    input:
        fdp=get_grouped_fdp,
    output:
        avg_fdp="results/figures/{approach}_open_fdp.svg",
    params:
        qc="qc/figures/{approach}_open_fdp.pdf",
        samples=config["pride_ids"],
    wildcard_constraints:
        approach="group(walk|wise)_peptide",
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_grouped_open_fdp.py"
