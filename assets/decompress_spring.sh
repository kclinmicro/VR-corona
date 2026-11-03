#!/bin/bash
#SBATCH -A naiss2026-4-549
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 10:00:00
#SBATCH --mem=50G
#SBATCH -J spring_decompression
#SBATCH -o slurm_log/%x_jobID_%j.out
#SBATCH -e slurm_log/%x_jobID_%j.err

set -uo pipefail

INPUT_DIR="/path/to/folder"

TMP_BASE="/path/to/nobackup/analysis"
JOB_TMP="${TMP_BASE}/tmp_${SLURM_JOB_ID}"

mkdir -p "$JOB_TMP"

export TMPDIR="$JOB_TMP"
export TMP="$JOB_TMP"
export TEMP="$JOB_TMP"

# Remove temporary files when the job exits
trap 'rm -rf "$JOB_TMP"' EXIT


conda activate /proj/naiss2026-4-549/conda_env/bioinfotools 

echo "Starting SPRING decompression: $(date)"
echo "Input directory: $INPUT_DIR"
echo "Temporary directory: $JOB_TMP"

echo "Available temporary storage:"
df -h "$TMP_BASE"

completed=0
skipped=0
failed=0


while IFS= read -r -d '' f; do

    base="${f%.spring}"

    r1="${base}_R1_001.fastq"
    r2="${base}_R2_001.fastq"

    gz1="${r1}.gz"
    gz2="${r2}.gz"

    echo "----------------------------------------"
    echo "Sample: $(basename "$base")"

    # 1. Skip samples with two valid compressed FASTQs

    if [[ -s "$gz1" && -s "$gz2" ]] &&
       gzip -t "$gz1" 2>/dev/null &&
       gzip -t "$gz2" 2>/dev/null; then

        echo "SKIPPED: Both compressed FASTQs are valid."
        ((skipped+=1))
        continue
    fi

    # 2. Do not overwrite incomplete compressed outputs

    if [[ -e "$gz1" || -e "$gz2" ]]; then

        echo "ERROR: Partial or invalid compressed pair."
        ((failed+=1))
        continue

    fi

    # 3. Check existing uncompressed FASTQs

    if [[ -s "$r1" && -s "$r2" ]]; then

        echo "Existing uncompressed FASTQs found."
        echo "Skipping SPRING decompression."

    else

        # Do not overwrite partial FASTQ outputs

        if [[ -e "$r1" || -e "$r2" ]]; then

            echo "ERROR: Partial uncompressed FASTQ pair."
            ((failed+=1))
            continue

        fi

        # 4. Create temporary working directory

        WORK_DIR=$(mktemp -d "$JOB_TMP/spring.XXXXXX")

        echo "Temporary working directory: $WORK_DIR"
        echo "Running SPRING decompression..."

        # Run SPRING from temporary directory
        # Final FASTQs remain in the original sample directory

        (
            cd "$WORK_DIR" || exit 1

            spring -d -i "$f" -o "$r1" "$r2"
        )

        status=$?

        # 5. Validate SPRING output

        if [[ $status -ne 0 ]] ||
           [[ ! -s "$r1" || ! -s "$r2" ]]; then

            echo "ERROR: SPRING decompression failed."

            rm -f "$r1" "$r2"
            rm -rf "$WORK_DIR"

            ((failed+=1))
            continue

        fi

        echo "SPRING decompression successful."

        # Remove internal SPRING extraction files
        rm -rf "$WORK_DIR"

    fi

    # 6. Compress FASTQs
    # -k keeps original FASTQs until validation succeeds

    echo "Compressing with pigz..."

    if ! pigz -p 2 -k "$r1" "$r2"; then

        echo "ERROR: pigz compression failed."

        rm -f "$gz1" "$gz2"

        ((failed+=1))
        continue

    fi

    # 7. Validate compressed FASTQs

    if [[ -s "$gz1" && -s "$gz2" ]] &&
       gzip -t "$gz1" 2>/dev/null &&
       gzip -t "$gz2" 2>/dev/null; then

        echo "SUCCESS: Both FASTQs compressed and validated."

        # 8. Delete uncompressed FASTQs only after validation

        rm -f "$r1" "$r2"

        ((completed+=1))

    else

        echo "ERROR: Compressed FASTQ validation failed."

        # Keep original FASTQs for recovery
        rm -f "$gz1" "$gz2"

        ((failed+=1))

    fi

done < <(find "$INPUT_DIR" -type f -name "*.spring" -print0)


echo "SPRING decompression finished: $(date)"

echo "Newly completed: $completed"
echo "Already completed (skipped): $skipped"
echo "Failed: $failed"

if [[ $failed -gt 0 ]]; then
    echo "WARNING: Some samples need inspection."
    exit 1
fi

echo "All samples successfully processed."
