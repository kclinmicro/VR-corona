# Overview

This is the repository for the project: Molecular epidemiology of humana coronavirus

# Set up the nf-core/viralrecon on Bianca

The analysis is performed on the Bianca project: naiss2026-4-549. The `assets` folder contains the scripts used to run the analysis with `nf-core/viralrecon -r 3.0.0`

The setu of the pipeline on Bianca follows this documentation: https://hackmd.io/@pmitev/nfcore_pipelines_Bianca

Before running the pipeline, please set those nf-core variables in your environment:

```sh
nano ~/.bashrc
export NXF_OFFLINE=TRUE
export NXF_HOME=/proj/naiss2026-4-549/nobackup/analysis/nextflow/
export PATH=${NXF_HOME}:${PATH}
export NXF_TEMP=$SNIC_TMP
export NXF_LAUNCHER=$SNIC_TMP
export NXF_SINGULARITY_CACHEDIR=/proj/naiss2026-4-549/assets/nf-core-viralrecon_3.0.0/singularity-images/
export NXF_VER=25.04.8

source ~/.bashrc

```

# Prepare the input

## Samplesheet.csv

- **assets/pp_samplesheet.py**: used to prepare the input samplesheet.csv. This generated samplesheet.csv keeps FASTQ files generated from multi-lane for the same sample, since the viralrecon can concatenate them in the pipeline.

eg:

```sh
module load bioinfo-tools Nextflow/latest
cd /proj/naiss2026-4-549
python3 assets/pp_samplesheet.py test_batch_decompression/ samplesheet.csv

```
## Prepare the references

Downlaod files locally and then sync them to Bianca.

```sh
# sars-cov2 genomes
wget ://github.com/nf-core/test-datasets/raw/viralrecon/genome/MN908947.3/GCA_009858895.3_ASM985889v3_genomic.200409.fna.gz
wget https://github.com/nf-core/test-datasets/raw/viralrecon/genome/MN908947.3/GCA_009858895.3_ASM985889v3_genomic.200409.gff.gz

# artic 3 primers
wget https://github.com/artic-network/artic-ncov2019/raw/master/primer_schemes/nCoV-2019/V1/nCoV-2019.primer.bed

# Install nextclade in your conda env
# Download the latest nextclade dataset
nextclade dataset get --name "nextstrain/sars-cov-2/BA.2.86" --output-dir sars-cov-2_2026-06-16--14-30-45Z --tag 2026-06-16--14-30-45Z

# freyja database

freyja update --outdir frey_db_date

```
# Prepare the scripts

## viralrecon params

- **assets/viralrecon_params.yml**: viralrecon params used in the analysis

## slurm script

- **assets/viralrecon_screening_slurm.sh**: the slurm script used to run the viralrecon pipeline

## Uppamx & custom config

- **assets/uppmax.config**: the config file used to run the viralrecon pipeline on Bianca
