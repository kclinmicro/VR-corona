#!/usr/bin/env python3

from pathlib import Path
import argparse
import csv


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Create a paired-end samplesheet with one row per sequencing lane. "
            "The sample name is taken from the name of the sample directory."
        )
    )

    parser.add_argument(
        "samples_dir",
        type=Path,
        help="Parent directory containing one subdirectory per sample",
    )

    parser.add_argument(
        "samplesheet",
        type=Path,
        help="Path to the output samplesheet CSV file",
    )

    return parser.parse_args()


def main():
    args = parse_args()

    samples_dir = args.samples_dir.resolve()
    output_file = args.samplesheet.resolve()

    rows = []

    # Each immediate subdirectory represents one sample.
    for sample_dir in sorted(
        path for path in samples_dir.iterdir() if path.is_dir()
    ):
        sample = sample_dir.name

        # Keep each lane as a separate samplesheet row.
        read1_files = sorted(sample_dir.glob("*_R1_*.fastq.gz"))

        for read1 in read1_files:
            # Find the matching R2 file by replacing _R1_ with _R2_.
            read2 = read1.with_name(
                read1.name.replace("_R1_", "_R2_", 1)
            )

            rows.append(
                [
                    sample,
                    read1.resolve(),
                    read2.resolve(),
                ]
            )

    output_file.parent.mkdir(parents=True, exist_ok=True)

    with output_file.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample", "fastq_1", "fastq_2"])
        writer.writerows(rows)

    print(
        "Created {} with {} rows".format(
            output_file,
            len(rows),
        )
    )


if __name__ == "__main__":
    main()