"""
This pipeline estimate the False Discovery Proportion with FDRbench on Ionbot
ms runs. This pipeline generate the entrapment databases and estimate the FDP,
but do not run Ionbot itself.
"""

import os

configfile: "config/config.yaml"

include: "workflow/rules/generate_entrapment_db.smk"

# Generate list of all fdp filenames possible
fdp_outputs = []
for pride_id in config["pride_ids"]:
    for run_id in config["pride_ids"][pride_id]:
        for database in config["db_names"]:
            fdp_outputs.append(f"results/classic_peptide/{pride_id}/fdp-{database}-{run_id}.csv")

def runfiles(wildcards):
    return expand(
            "results/{{pride_id}}/peptide/fdp-{{database}}-{run_id}.csv",
            run_id=config["pride_ids"][wildcards.pride_id],
        )

rule all:
    input:
        # expand(
        #     "data/entrapment/{level}_{database}.fasta",
        #     level=["peptide", "protein"],
        #     database=[os.path.splitext(db)[0] for db in config["databases"]]
        # ),
        expand(
            "results/figures/pep-{pride_id}-{database}.svg",
            database=config["db_names"],
            pride_id=config["pride_ids"],
        ),
        fdp_outputs

rule filter_classic_peptide_csv:
    """ Reformat csv of identified peptide with classic FDR approach (i.e not 
        groupwalk) to make it compatible with FDRbench"""
    input:
        csv="data/runs/classic_peptide/{pride_id}-Pep-{database}/{run_id}-entrap-pep-{database}/ionbot.first.peptides.csv",
    output:
        csv="results/classic_peptide/{pride_id}/{database}-{run_id}.csv",
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    shell:
        """
        awk '
            BEGIN {{
                    FS = ",";
                    OFS = "\t"; 
                    {{print "peptide", "q_value", "Score", "proteins"}}
            }}
            NR==1 {{
                    for (i=1; i<=NF; i++) {{
                            f[$i] = i
                    }}       
            }}
            NR > 1 && !/decoy_/ {{
                    print $(f["database_peptide"]), $(f["q-value"]), $(f["peptide_score"]), $(f["proteins"]) 
            }}
            ' {input.csv} > {output.csv}
        """


rule calculate_classic_peptide_fdp:
    """ Calculate the peptide-level FDP with the classic FDR approach (i.e not 
        groupwalk) """
    input:
        csv="results/classic_peptide/{pride_id}/{database}-{run_id}.csv",
        pairs=lambda wildcards:f"data/entrapment/peptide_{config['db_names'][wildcards.database]}.txt"
    output:
        fdp="results/classic_peptide/{pride_id}/fdp-{database}-{run_id}.csv",
    params:
        config["path"]["fdrbench2"],
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    log:
        "logs/calculate_peptide_fdp_{pride_id}_{run_id}_{database}.log",
    shell:
        "java -jar {params} "
        "-i {input.csv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        "-score \"Score:1\""


rule plot_peptide_fdp:
    input:
        fdp=runfiles
    output:
        avg_fdp="results/figures/pep-{pride_id}-{database}.svg",
    params:
        qc="qc/figures/pep-{pride_id}-{database}.pdf",
    conda:
        "envs/generate_figures.yaml"
    script:
        "workflow/scripts/plot_pep_fdp.py"


rule filter_groupwalk_peptide:
    """ Reformat csv of identified peptide with the groupwalk FDR approach to 
        make it compatible with FDRbench """
    input:
        csv="data/runs/groupwalk_peptide/{pride_id}.v0.11.4-{database}/"