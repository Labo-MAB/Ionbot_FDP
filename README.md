# Estimation of the False Discovery Proportion with Ionbot

__Email__: Francis.Bourassa@USherbrooke.ca

## Description

This repository contains all the scripts used to estimate the FDP in the following article:

**Add name and ref here**

## Dependancies

To run this pipeline, one would need the following software:
- [Snakemake](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html)
- [Conda](https://docs.conda.io/projects/conda/en/latest/user-guide/getting-started.html)
- [FDRBench](https://github.com/Noble-Lab/FDRBench) (the path to the executable should be added in *config/config.yaml*)
- Java (to run FDRBench)

## Input files

All data have been uploaded on OneDrive [here](https://usherbrooke-my.sharepoint.com/:u:/r/personal/bouf2026_usherbrooke_ca/Documents/Documents/ProjectsData/IonbotData.tar.gz?csf=1&web=1&e=W3sb6i). If the link is broken, you can write to the email adress mentionned above to receive a new one.

## Running the pipeline

Once the dependancies are installed and the input data acquired, the pipeline can be run with the following command:

```{bash}
snakemake --cores all --use-conda
```

## Plot to redo

- Classic FDR with all databases (peptide-level)
- Groupwalk FDR with all databases (peptide-level)
- Groupwise FDR with all databases (peptide-level)
- Classic FDR (peptide-level) with the following columns:

  1. Common peptides
  2. Canonical unique
  3. Non-canonical unique