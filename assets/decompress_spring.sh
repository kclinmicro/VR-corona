#!/bin/bash
#SBATCH -A naiss2026-4-549
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 10:00:00
#SBATCH --mem=50G
#SBATCH -J spring_decompression
#SBATCH -o slurm_log/%x_jobID_%j.out
#SBATCH -e slurm_log/%x_jobID_%j.err

conda init
source activate /proj/naiss2026-4-549/conda_env/bioinfotools

INPUT_DIR="/proj/naiss2026-4-549/test_batch_1_50_samples"

find "$INPUT_DIR" -type f -name "*.spring" | while read -r f; do
    base=${f%.spring}

    spring -d -i "$f" \
        -o "${base}_R1_001.fastq" "${base}_R2_001.fastq"

    pigz "${base}_R1_001.fastq" "${base}_R2_001.fastq"
done
