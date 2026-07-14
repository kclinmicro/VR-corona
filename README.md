# Overview

This is the repository for the project: Molecular epidemiology of humana coronavirus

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

- **assets/pp_samplesheet.py**: used to prepare the input samplesheet.csv. This generated samplesheet.csv keeps FASTQ files generated from multi-lane for the same sample, since the viralrecon can concatenate them in the pipeline.

eg:

```sh
module load bioinfo-tools Nextflow/latest
cd /proj/naiss2026-4-549
python3 assets/pp_samplesheet.py test_batch_decompression/ samplesheet.csv

```

- **assets/viralrecon_params.yml**: viralrecon params used in the analysis
- **assets/viralrecon_screening_slurm.sh**: the slurm script used to run the viralrecon pipeline
- **assets/uppmax.config**: the config file used to run the viralrecon pipeline on Bianca
