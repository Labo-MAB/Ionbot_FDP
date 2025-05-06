"""
This pipeline estimate the False Discovery Proportion with FDRbench on Ionbot
ms runs. For each FDR approach (classic, groupwalk, groupwise), the pipeline will
generate a figures that compare the FDP across different databases and datasets.
For Openprot, one additional figure will be generated to compare the FDP across
different peptide subsets (i.e. common, unique canonical and unique non-canonical
peptide).

Note, this pipeline uses a modified version of FDRbench 
"""

import os


configfile: "config/config.yaml"


include: "workflow/rules/generate_entrapment_db.smk"


def get_fdp_files(wildcards, level, consider_replicate=False):
    """ Get the FDP files for the given fdr approach. If consider_replicate is True,
        file names will also contains the replicate number/letter. """
    files = []
    for pride_id in config["pride_ids"]:
        for basename in config["pride_ids"][pride_id]:
            for database in config["db_names"]:

                if consider_replicate and pride_id in ['PXD003594', 'PXD014258']:
                    files.extend([
                        f"results/{wildcards.approach}_{level}/{pride_id}/{database}/{basename+rep}_fdp.csv"
                        for rep in config["pride_ids"][pride_id][basename]
                    ])
                else:
                    files.append(
                        f"results/{wildcards.approach}_{level}/{pride_id}/{database}/{basename}_fdp.csv"
                    )

    return files

def get_protein_files(wc):
    """ Get the FDP files for the given fdr approach. If consider_replicate is True,
        file names will also contains the replicate number/letter. """
    files = []
    for pride_id in config["pride_ids"]:
        for basename in config["pride_ids"][pride_id]:
            for database in config["db_names"]:
                files.append(
                    f"results/proteins/{pride_id}/{database}/{basename}_fdp.csv"
                )

    return files

def get_subset_fdp_files(wildcards):
    files = []
    subsets = ['common', 'unique_canonical', 'unique_noncanonical']
    for pride_id in config["pride_ids"]:
        for basename in config["pride_ids"][pride_id]:
            if pride_id in ['PXD003594', 'PXD014258']:
                for rep in config["pride_ids"][pride_id][basename]:
                    files.extend([
                        f'results/OpenProt_subset/{wildcards.approach}_peptide/{pride_id}/{subset}/{basename+rep}_fdp.csv'
                        for subset in subsets
                    ])
            else:
                    files.extend([
                        f'results/OpenProt_subset/{wildcards.approach}_peptide/{pride_id}/{subset}/{basename}_fdp.csv'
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
        # To generate the peptide-level FDP figures for each databases
        expand(
            "results/figures/{approach}_peptide_fdp.png",
            approach=["classic", "groupwalk", "groupwise"],
        ),
        # To generate the peptide-level FDP figures for OpenProt and peptide subsets
        expand(
            "results/figures/{approach}_peptide_openprot_subset.png",
            approach=["classic", "groupwalk", "groupwise"],
        ),
        # To generate the protein-level FDP figures for each databases
        "results/figures/protein_fdp.svg"


rule get_peptide_uniqueness:
    """ Digestion each of the fasta file and check which peptides are uniques. """
    input:
        fasta="data/fasta/{database}.fasta",
    output:
        degeneracy="data/fasta/{database}_degeneracy.tsv",
    resources:
        mem_gb=8,
    script:
        "workflow/scripts/get_peptide_uniqueness.py"


rule filter_peptide_csv:
    """ Split csv into the different q-value methods and format the data into tsv
        to make it compatible with FDRbench. For the runs with OpenProt, also
        split data into common, unique canonical, and unique non-canonical peptides
        categories. """
    input:
        ionbot="data/runs/peptides/{pride_id}-entrapment-Pep-{database}.csv",
        degeneracy=lambda wc:f'data/fasta/{config["db_names"][wc.database]}_degeneracy.tsv',
        pairs=lambda wc: f"data/entrapment/peptide_{config['db_names'][wc.database]}.txt",
    output:
        # Empty tracker files for snakemake to know when to execute the rule. The
        # real output paths are defined in the script.
        tracker=expand("results/{approach}_peptide/{{pride_id}}/{{database}}/.tracker.txt",
                approach=["classic", "groupwalk", "groupwise"]),
    params:
        base_outdir="results/",
    wildcard_constraints:
        pride_id="PXD[0-9]{6}",
    resources:
        mem_gb=8,
    script:
        "workflow/scripts/filter_peptide_csv.py"


rule filter_peptide_subset_csv:
    """ For each tsv of identified peptides with OpenProt, split the data into
        multiple files based on the peptide subset (common, unique canonical, and
        unique non-canonical) and on the FDR approach (classical, groupwalk and
        groupwise). """
    input:
        ionbot="data/runs/peptides/{pride_id}-entrapment-Pep-open.csv",
        degeneracy=f'data/fasta/{config["db_names"]['open']}_degeneracy.tsv',
        pairs=f"data/entrapment/peptide_{config['db_names']['open']}.txt",
    output:
        # Empty tracker files for snakemake to know when to execute the rule. The
        # real output paths are defined in the script.
        tracker=expand("results/OpenProt_subset/{approach}_peptide/{{pride_id}}/{subset}/.tracker.txt",
                    approach=["classic", "groupwalk", "groupwise"],
                    subset=['common', 'unique_canonical', 'unique_noncanonical']),
    params:
        base_outdir="results/OpenProt_subset/",
    resources:
        mem_gb=8,
    script:
        "workflow/scripts/filter_peptide_subset_csv.py"


rule filter_protein_csv:
    " Reformat csv of identified peptide to make it compatible with FDRbench"
    input:
        csv="data/runs/proteins/{pride_id}-Prot-{database}/{run_id}-entrap-prot-{database}/ionbot.first.proteins.csv",
    output:
        tsv=temp("results/proteins/{pride_id}/{database}/{run_id}.tsv"),
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
    script:
        "workflow/scripts/filter_protein_csv.py"


rule calculate_peptide_fdp:
    " Calculate the peptide-level FDP. Ignore the "
    input:
        tracker="results/{approach}_peptide/{pride_id}/{database}/.tracker.txt",
        pairs=lambda wc: f"data/entrapment/peptide_{config['db_names'][wc.database]}.txt",
    output:
        fdp="results/{approach}_peptide/{pride_id}/{database}/{run_id}_fdp.csv",
    params:
        # File generated by filter_peptide_csv rule along tracker file
        tsv="results/{approach}_peptide/{pride_id}/{database}/{run_id}.tsv",
        fdrbench=config["path"]["fdrbench"],
    wildcard_constraints:
        database="|".join(config["db_names"].keys()),
        approach="|".join(["classic", "groupwalk", "groupwise"]),
    resources:
        mem_gb=10,
    shell:
        "java -jar {params.fdrbench} "
        "-i {params.tsv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        '-score "q_value:0"'


rule calculate_subset_peptide_fdp:
    """ Calculate the peptide-level FDP for the identified peptide subsets with 
        OpenProt. """
    input:
        tracker="results/OpenProt_subset/{approach}_peptide/{pride_id}/{subset}/.tracker.txt",
        pairs=f"data/entrapment/peptide_{config['db_names']['open']}.txt",
    output:
        fdp="results/OpenProt_subset/{approach}_peptide/{pride_id}/{subset}/{run_id}_fdp.csv",
    params:
        # File generated by filter_peptide_csv rule along tracker file
        tsv="results/OpenProt_subset/{approach}_peptide/{pride_id}/{subset}/{run_id}.tsv",
        fdrbench=config["path"]["fdrbench"],
    resources:
        mem_gb=10,
    shell:
        "java -jar {params.fdrbench} "
        "-i {params.tsv} "
        "-fold 1 "
        "-pep {input.pairs} "
        "-level peptide "
        "-o {output.fdp} "
        '-score "q_value:0"'


rule calculate_protein_fdp:
    " Calculate the protein-level FDP for the classic FDR approach. "
    input:
        tsv="results/proteins/{pride_id}/{database}/{run_id}.tsv",
    output:
        fdp="results/proteins/{pride_id}/{database}/{run_id}_fdp.csv",
    params:
        config["path"]["fdrbench"],
    resources:
        mem_gb=10,
    shell:
        "java -jar {params} PXD"
        "-i {input.tsv} "
        "-level protein "
        "-o {output.fdp} "
        '-score "q_value:0"'


rule plot_peptide_fdp:
    """ Plot the averaged FDP across samples for peptide level. Each column
        represents a different database and each row a different dataset Also
        produc a QC figure to check the FDP figure for all indididual samples."""
    input:
        fdp=lambda wc: get_fdp_files(wc, 'peptide', consider_replicate=True),
    output:
        avg_fdp="results/figures/{approach}_peptide_fdp.png",
    params:
        qc="qc/figures/peptide_fdp.pdf",
        pxd=config["pride_ids"],
        databases=config["db_names"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_classic_peptide_fdp.py"


rule plot_peptide_subset_fdp:
    """ Plot the averaged FDP across samples for peptide level. Each column
        represents a different subset of peptides (common, unique canonical and 
        unique non-canonical) and each row a different dataset. """
    input:
        fdp=get_subset_fdp_files,
    output:
        avg_fdp="results/figures/{approach}_peptide_openprot_subset.png",
    params:
        qc="qc/figures/{approach}_peptide_openprot_subset.pdf",
        pxd=config["pride_ids"],
        databases=config["db_names"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_openprot_subset_fdp.py"


rule plot_protein_fdp:
    """ Plot the averaged FDP across samples for protein level. Each column
        represents a different database and each row a different dataset Also
        produc a QC figure to check the FDP figure for all indididual samples."""
    input:
        fdp=get_protein_files,
    output:
        avg_fdp="results/figures/protein_fdp.svg",
    params:
        qc="qc/figures/protein_fdp.pdf",
        samples=config["pride_ids"],  # Sample name for each pride_id,
        databases=config["db_names"],
    conda:
        "envs/python.yaml"
    script:
        "workflow/scripts/plot_protein_fdp.py"


# rule plot_grouped_peptides_openprot_fdp:
#     """ With the OpenProt results, plot the averaged FDP across samples for both
#         peptide and protein levels with the groupwalk and groupwise FDR approach.
#         Instead of one column for each database, make one column for each
#         of following categories: all identified elements (peptides or proteins),
#         canonical elements, and non-canonical elements. """
#     input:
#         fdp=get_grouped_fdp,
#     output:
#         avg_fdp="results/figures/{approach}_open_fdp.svg",
#     params:
#         qc="qc/figures/{approach}_open_fdp.pdf",
#         samples=config["pride_ids"],
#     wildcard_constraints:
#         approach="group(walk|wise)_peptide",
#     conda:
#         "envs/python.yaml"
#     script:
#         "workflow/scripts/plot_grouped_open_fdp.py"
