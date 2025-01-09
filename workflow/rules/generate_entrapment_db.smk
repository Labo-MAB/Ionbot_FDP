"""
This rule is meant to generate the entrapment databases at peptide and protein
level for the database mention in config.yaml
"""

rule generate_peptide_db:
    input:
        fasta="data/{database}.fasta",
    output:
        fasta="data/entrapment/peptide_{database}.fasta",
        txt="data/entrapment/peptide_{database}.txt",
    params:
        config["path"]["fdrbench1"],
    log:
        "logs/generate_peptide_entrapment_{database}.log",
    shell:
        "("
        "java -jar {params} "
        "-enzyme 2 "
        "-miss_c 2 "
        "-fix_nc c "
        "-level peptide "
        "-db {input.fasta} "
        "-o {output.txt} "
        "-uniprot "
        "-minLength 7 "
        "-maxLength 30 "
        "-check"
        ") > {log}"


rule generate_protein_db:
    input:
        fasta="data/{database}.fasta",
    output:
        fasta="data/entrapment/protein_{database}.fasta",
    params:
        config["path"]["fdrbench1"],
    log:
        "logs/generate_protein_entrapment_{database}.log",
    shell:
        "("
        "java -jar {params} "
        "-fix_nc c "
        "-level protein "
        "-db {input.fasta} "
        "-o {output.fasta} "
        "-uniprot "
        "-check"
        ") > {log}"
        