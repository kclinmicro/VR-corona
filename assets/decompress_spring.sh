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

with open("lineages.tsv", "w", newline="") as out:
    writer = csv.writer(out, delimiter="\t")
    writer.writerow(["filename", "lineages"])

    for file in sorted(input_dir.glob("*.tsv")):
        lineage = ""

        with open(file) as f:
            for line in f:
                if line.startswith("lineages"):
                    parts = line.split(None, 1)
                    if len(parts) > 1:
                        lineage = parts[1].strip()
                    break

        writer.writerow([file.stem, lineage])
