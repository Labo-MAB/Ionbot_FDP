# Estimation of the False Discovery Proportion with Ionbot

__Author__: Francis Bourassa

__Email__: Francis.Bourassa@USherbrooke.ca

## Description

This repository contains all the scripts used to estimate the FDP with [FDRBench](https://github.com/Noble-Lab/FDRBench) at the peptide-level and protein-level.

## Dependancies

To run this pipeline, one would need the following software:

- [Snakemake](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html)
- [Conda](https://docs.conda.io/projects/conda/en/latest/user-guide/getting-started.html)
- [FDRBench](https://github.com/Noble-Lab/FDRBench) (the path to the executable should be added in *config/config.yaml*)
- Java (to run FDRBench)

## Input files

All data have been uploaded on OneDrive [here](TODO: add updated link). If the link is broken, you can write to the email adress mentionned above to receive a new one.

## Running the pipeline

Once the dependancies are installed and the input data acquired, the pipeline can be run with the following command:

```{bash}
snakemake --cores all --use-conda
```

Because multiple FDRBench instances can be simultaneously called by snakemake and that it can be memory heavy, I recommend capping the resources available with the `--resources mem_gb=<ram>` argument, where <ram> is the quantity of gb of RAM you want to allow. Each rules calling FDRBench were tagged as using 15 gb of RAM.

## Overview of the method

All entrapment databases were generated with FDRbench by shuffling the target sequences. The peptide-level databases were digested by FDRBench using trypsin as enzyme and by keeping only peptides longer than 6 and shorter than 31 a.a. and with a maximum of 2 miscleavages. Only one entrapment sequence was generated for each target sequence (r=1).

The FDP was calculated both at the peptide- and protein-level with FDRBench. For the plots, all curves were obtained by averaging the FDP across dataset's samples using a rolling window of 250 values. The wide band on the plots were obtained by calculting the standard deviation across samples with a rollowing window of 250 values.
