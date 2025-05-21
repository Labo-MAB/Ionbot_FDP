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
    " Get the FDP files for the given fdr level (i.e protein or peptide) "
    files = []
    for pride_id in config["pride_ids"]:
        for database in config["db_names"]:
            for basename in config["pride_ids"][pride_id]:
                files.append(f"results/{wildcards.level}_level/{pride_id}/{database}/{basename}.csv")
    return files


rule all:
    input:
        # # To initially generate the entrapment databases
        # expand(
        #     "data/entrapment/{level}_{database}.fasta",
        #     level=["peptide", "protein"],
        #     database=[os.path.splitext(db)[0] for db in config["databases"]]
        # ),
        # # To generate the peptide-level FDP
        # expand(
        #     "results/figures/{level}_fdp.svg",
        #     level=["peptide", "protein"]
        # ),
        # Groupwalk peptide FDP
        expand(
            "results/groupwalk_peptide/PXD002057-Pep-open/{run_id}.csv",
            run_id=config["pride_ids"]["PXD002057"]
        )


rule filter_peptide_csv:
    " Reformat csv of identified peptide to make it compatible with FDRbench"
    input:
        csv="data/runs/peptide_level/{pride_id}-Pep-{database}/{run_id}-entrap-pep-{database}/ionbot.first.peptides.csv",
    output:
        tsv=temp("results/peptide_level/{pride_id}/{database}/{run_id}.tsv"),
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


rule filter_protein_csv:
    " Reformat csv of identified protein to make it compatible with FDRbench"
    input:
        csv="data/runs/protein_level/{pride_id}-Prot-{database}/{run_id}-entrap-prot-{database}/ionbot.first.proteins.csv",
    output:
        tsv="results/protein_level/{pride_id}/{database}/{run_id}.tsv",
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    script:
        "workflow/scripts/filter_protein.py"


rule calculate_peptide_fdp:
    " Calculate the peptide-level FDP "
    input:
        tsv="results/peptide_level/{pride_id}/{database}/{run_id}.tsv",
        pairs=lambda wildcards:f"data/entrapment/peptide_{config['db_names'][wildcards.database]}.txt",
    output:
        fdp="results/peptide_level/{pride_id}/{database}/{run_id}.csv",
    params:
        config["path"]["fdrbench"],
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    log:
        "logs/calculate_peptide_fdp_{pride_id}_{run_id}_{database}.log",
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        "-score \"q_value:0\""


rule calculate_protein_fdp:
    " Calculate the protein-level FDP "
    input:
        tsv="results/protein_level/{pride_id}/{database}/{run_id}.tsv",
    output:
        fdp="results/protein_level/{pride_id}/{database}/{run_id}.csv",
    params:
        config["path"]["fdrbench"],
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-level protein "
        "-o {output.fdp} "
        "-score \"q_value:0\""


rule plot_fdp:
    """ Plot the averaged FDP across samples for both peptide and protein levels.
        Also produce a QC figure to check the FDP figure for all individual samples """
    input:
        fdp=get_fdp_files,
    output:
        avg_fdp="results/figures/{level}_fdp.svg",
    params:
        qc="qc/figures/{level}_fdp.pdf",
        samples=config["pride_ids"],   # Sample name for each pride_id,
        databases=config["db_names"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_{wildcards.level}_fdp.py"


rule calculate_peptide_groupwalk_fdp:
    input:
        tsv="data/runs/groupwalk_peptide/{pride_id}/{database}/{group}_{run_id}.tsv",
        pairs=lambda wildcards:f"data/entrapment/peptide_{config['db_names']['open']}.txt",
    output:
        fdp=expand("results/groupwalk_peptide/{pride_id}/{database}/{group}_{run_id}.csv",

    params:
        config["path"]["fdrbench"],
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        "-score \"q_value:0\""

rule test_plot_pep_groupwalk:
    input:
        csv='results/groupwalk_peptide/PXD002057-Pep-open/{run_id}.csv',
    output:
        avg_fdp='results/figures/groupwalk_peptide_fdp.svg',
    params:
    