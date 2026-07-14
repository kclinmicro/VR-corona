#!/usr/bin/env bash

#SBATCH -A naiss2026-4-549
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 10-00:00:00
#SBATCH -J sars-cov2-screening
#SBATCH -o slurm_log/%x_jobID_%j.out
#SBATCH -e slurm_log/%x_jobID_%j.err

module load bioinfo-tools Nextflow/latest

export NXF_VER=25.04.8 # version 25.10 cause the error: ERROR ~ Conversion = '4'

cd /proj/naiss2026-4-549/nobackup/analysis

params_file=/proj/naiss2026-4-549/assets/viralrecon_params.yml
config_file=/proj/naiss2026-4-549/assets/uppmax.config
#config_file=/proj/naiss2026-4-549/assets/custom.config

samplesheet=$1
output_dir=$2
work_dir=$3

nextflow run /proj/naiss2026-4-549/assets/nf-core-viralrecon_3.0.0/3_0_0/main.nf \
  --project naiss2026-4-549 \
  -params-file $params_file \
  -c $config_file \
  --input $samplesheet \
  --outdir results/screening/$output_dir \
  -work-dir viralrecon_work_dir/$work_dir

#in screen window
#nextflow run /proj/naiss2026-4-549/assets/nf-core-viralrecon_3.0.0/3_0_0/main.nf --project naiss2026-4-549 -params-file /proj/naiss2026-4-549/assets/viralrecon_params.yml -c /proj/naiss2026-4-549/assets/uppmax.config --input viralrecon_samplesheet/viralrecon_test.csv --outdir results/screening/viralrecon_test/ -work-dir viralrecon_work_dir/viralrecon_test
