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
            approach=[
                "classic", "all_groupwalk", "all_groupwise"
                "groupwalk_open", "groupwise_open",
            ],
            level=["peptide", "protein"]
        ),


rule filter_classic_peptide:
    " Reformat csv of identified peptide to make it compatible with FDRbench"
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


rule filter_classic_protein:
    " Reformat csv of identified protein to make it compatible with FDRbench"
    input:
        csv="data/runs/classic_protein/{pride_id}-Prot-{database}/{run_id}-entrap-prot-{database}/ionbot.first.proteins.csv",
    output:
        tsv="results/classic_protein/{pride_id}/{database}/{run_id}.tsv",
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/filter_protein.py"


rule filter_uniprot_grouped_peptide:
    """ Create csv files of identified peptide with the groupwalk and groupwise
        FDR with trembl and swissprot (canon) databases"""
    input:
        csv="data/runs/groupwalk_peptide/{pride_id}-Pep-{database}/{run_id}.csv",
    output:
        groupwalk="results/all_groupwalk_peptide/{pride_id}/{database}/{run_id}.tsv",
        groupwise="results/all_groupwise_peptide/{pride_id}/{database}/{run_id}.tsv",
    wildcard_constraints:
        database="|".join(["canon", "trembl"]),
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/filter_uniprot_grouped_peptide.py"


rule filter_openprot_grouped_peptide:
    " Create csv files of identified peptide with groupwalk and groupwise FDR.  "
    input:
        csv="data/runs/groupwalk_peptide/{pride_id}-Pep-open/{run_id}.csv",
    output:
        groupwalk=expand("results/{subset}_groupwalk_peptide/{{pride_id}}/open/{{run_id}}.tsv",
                subset=["all", "canonical", "noncanonical"]),
        groupwise=expand("results/{subset}_groupwise_peptide/{{pride_id}}/open/{{run_id}}.tsv",
                subset=["all", "canonical", "noncanonical"]),
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/filter_openprot_grouped_peptide.py"


rule filter_uniprot_grouped_protein:
    """ Create tsv file of identified protein with the groupwalk and groupwise
        FDR with trembl and swissprot (canon) databases. The grouped FDR analysis
        was performed on combined runs for each dataset. So the output is a single
        file. """
    input:
        csv="data/runs/groupwalk_protein/{pride_id}-entrapment-Prot-{database}-group-walk-output.csv",
    output:
        groupwalk="results/all_groupwalk_protein/{pride_id}/{database}/combined.tsv",
        groupwise="results/all_groupwise_protein/{pride_id}/{database}/combined.tsv",
    wildcard_constraints:
        database="|".join(["canon", "trembl"]),
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/filter_uniprot_grouped_protein.py"


rule filter_openprot_grouped_protein:
    """ Create csv files of identified protein with the groupwalk and groupwise
        FDR with openprot database. The grouped FDR analysis was performed on 
        combined runs for each dataset. So the output is a single file. """
    input:
        csv="data/runs/groupwalk_protein/{pride_id}-entrapment-Prot-open-group-walk-output.csv",
    output:
        groupwalk=expand("results/{subset}_groupwalk_protein/{{pride_id}}/open/combined.tsv",
                subset=["all", "canonical", "noncanonical"]),
        groupwise=expand("results/{subset}_groupwise_protein/{{pride_id}}/open/combined.tsv",
                subset=["all", "canonical", "noncanonical"]),
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/filter_openprot_grouped_protein.py"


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
    log:
        "logs/calculate_peptide_fdp_{approach}_{pride_id}_{run_id}_{database}.log",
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
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-level protein "
        "-o {output.fdp} "
        '-score "q_value:0"'


rule calculate_grouped_openprot_protein_fdp:
    """ Calculate the peptide-level FDP with the groupwalk and groupwise FDR 
        approach separately for canonical and non-canonical peptides. """
    input:
        tsv="results/{approach}_potein{pride_id}/open/combined.tsv",
    output:
        fdp="results/{approach}_protein/{pride_id}/open/combined_fdp.csv",
    params:
        config["path"]["fdrbench"],
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
        approach="|".join(["canonical_groupwalk", "noncanonical_groupwalk",
                           "canonical_groupwise", "noncanonical_groupwise"]),
    shell:
        "java -jar {params} "
        "-i {input.tsv} "
        "-level protein "
        "-o {output.fdp} "
        '-score "q_value:0"'


rule calculate_all_grouped_protein_fdp:
    """ """
    input:
        tsv="results/all_{approach}_protein/{pride_id}/{database}/combined.tsv",
    output:
        fdp="results/all_{approach}_protein/{pride_id}/{database}/combined_fdp.csv",
    params:
        config["path"]["fdrbench"],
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


rule plot_all_grouped_proteins_fdp:
    """ Plot the FDP for the grouped FDR approaches with all FDR group (canonical
        and non-canonical) proteins. """
    input:
        fdp=expand(
            "results/all_{{approach}}_protein/{pride_id}/{database}/combined_fdp.csv",
            pride_id=config["pride_ids"],
            database=config["db_names"],
        ),
    output:
        plot="results/figures/all_{approach}_protein_fdp.svg",
    params:
        qc="qc/figures/{approach}_protein_fdp.pdf",
        samples=config["pride_ids"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_all_grouped_proteins_fdp.py"


rule plot_grouped_openprot_protein_fdp:
    """ Plot the FDP for the search results with the OpenProt database and the 
        grouped FDR approaches. """
    input:
        fdp=expand(
            "results/{{approach}}_protein/{pride_id}/{{database}}/combined_fdp.csv",
            pride_id=config["pride_ids"],
            database=config["db_names"],
        ),
    output:
        plot="results/figures/{approach}_protein_fdp.svg",
    params:
        samples=config["pride_ids"],
    wildcard_constraints:
        approach="|".join(["groupwalk_protein", "groupwise_protein"])
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_grouped_openprot_protein_fdp.py"