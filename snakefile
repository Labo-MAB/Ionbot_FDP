"""
This pipeline estimate the False Discovery Proportion with FDRbench on Ionbot
ms runs. This pipeline generate the entrapment databases and estimate the FDP,
but do not run Ionbot itself.
"""

import os

configfile: "config/config.yaml"

include: "workflow/rules/generate_entrapment_db.smk"


def get_fdp_files(wildcards):
    " Get the FDP files for the given fdr approach (used in rule plot_peptide_fdp) "
    files = []
    for pride_id in config["pride_ids"]:
        for database in config["db_names"]:
            for basename in config["pride_ids"][pride_id]:
                files.append(f"results/{wildcards.approach}_peptide/{pride_id}/{database}/{basename}.csv")
    return files

def get_protein_fdp_files(wildcards):
    " Get the FDP files for protein-level (DELETE WHEN PROTEIN RULES ARE MERGED TO PEPTIDE) "
    files = []
    for pride_id in config["pride_ids"]:
        for database in config["db_names"]:
            for basename in config["pride_ids"][pride_id]:
                files.append(f"results/classic_protein/{pride_id}/{database}/{basename}.csv")
    return files

# Generate list of all fdp filenames possible
fdp_outputs = []
for pride_id in config["pride_ids"]:
    for run_id in config["pride_ids"][pride_id]:
        for database in config["db_names"]:
            fdp_outputs.append(f"results/classic_protein/{pride_id}/{database}/{run_id}.csv")


rule all:
    input:
        # To initially generate the entrapment databases
        expand(
            "data/entrapment/{level}_{database}.fasta",
            level=["peptide", "protein"],
            database=[os.path.splitext(db)[0] for db in config["databases"]]
        ),
        # To generate the peptide-level FDP
        expand(
            "results/figures/{approach}_peptide_fdp.svg",
            approach=["classic", "groupwalk"]
        ),
        fdp_outputs,
        "results/figures/protein_fdp.svg"


rule filter_classic_peptide_csv:
    """ Reformat csv of identified peptide with classic FDR approach (i.e not 
        groupwalk) to make it compatible with FDRbench"""
    input:
        csv="data/runs/classic_peptide/{pride_id}-Pep-{database}/{run_id}-entrap-pep-{database}/ionbot.first.peptides.csv",
    output:
        tsv=temp("results/classic_peptide/{pride_id}/{database}/{run_id}.tsv"),
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    shell:
        """
        awk '
            BEGIN {{
                    FS = ",";
                    OFS = "\t"; 
                    {{print "peptide", "q_value", "score", "proteins"}}
            }}
            NR==1 {{
                    for (i=1; i<=NF; i++) {{
                            f[$i] = i
                    }}       
            }}
            NR > 1 && !/decoy_/ {{
                    print $(f["database_peptide"]), $(f["q-value"]), $(f["peptide_score"]), $(f["proteins"]) 
            }}
            ' {input.csv} > {output.tsv}
        """


rule filter_groupwalk_peptide_csv:
    """ Reformat csv of identified peptide with the groupwalk FDR approach to 
        make it compatible with FDRbench """
    input:
        csv="data/runs/groupwalk_peptide/{pride_id}-Pep-{database}/{run_id}.csv"
    output:
        tsv="results/groupwalk_peptide/{pride_id}/{database}/{run_id}.tsv",
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/filter_groupwalk_csv.py"


rule calculate_peptide_fdp:
    """ Calculate the peptide-level FDP for both classic and groupwalk FDR 
        approaches """
    input:
        tsv="results/{approach}_peptide/{pride_id}/{database}/{run_id}.tsv",
        pairs=lambda wildcards:f"data/entrapment/peptide_{config['db_names'][wildcards.database]}.txt",
    output:
        fdp="results/{approach}_peptide/{pride_id}/{database}/{run_id}.csv",
    params:
        config["path"]["fdrbench2"],
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    log:
        "logs/calculate_peptide_fdp_{approach}_{pride_id}_{run_id}_{database}.log",
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        "-score \"q_value:0\""


rule plot_peptide_fdp:
    input:
        fdp=get_fdp_files,
    output:
        avg_fdp="results/figures/{approach}_peptide_fdp.svg",
    params:
        qc="qc/figures/{approach}_peptide_fdp.pdf",
        samples=config["pride_ids"],   # Sample name for each pride_id,
        databases=config["db_names"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_peptide_fdp.py"


rule filter_protein_csv:
    """ Reformat csv of identified peptide with classic FDR approach (i.e not 
        groupwalk) to make it compatible with FDRbench"""
    input:
        csv="data/runs/classic_protein/{pride_id}-Prot-{database}/{run_id}-entrap-prot-{database}/ionbot.first.proteins.csv",
    output:
        tsv="results/classic_protein/{pride_id}/{database}/{run_id}.tsv",
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    script:
        "workflow/scripts/filter_classic_protein.py"


rule calculate_protein_fdp:
    input:
        tsv="results/{approach}_protein/{pride_id}/{database}/{run_id}.tsv",
    output:
        fdp="results/{approach}_protein/{pride_id}/{database}/{run_id}.csv",
    params:
        config["path"]["fdrbench2"],
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-level protein "
        "-o {output.fdp} "
        "-score \"q_value:0\""


rule plot_protein_fdp:
    input:
        fdp=get_protein_fdp_files,
    output:
        avg_fdp="results/figures/protein_fdp.svg",
    params:
        qc="qc/figures/protein_fdp.pdf",
        samples=config["pride_ids"],   # Sample name for each pride_id,
        databases={"canon": "Human_2023_01_canonical", "trembl": "Human_2023_01_trembl"}, # TODO: change back to config["db_names"]
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_protein_fdp.py"
