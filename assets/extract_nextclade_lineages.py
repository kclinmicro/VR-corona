#!/usr/bin/env python3

import csv
from pathlib import Path

input_dir = Path("path/to/ivar/nextclade")
output_file = Path("nextclade.tsv")

with open(output_file, "w", newline="") as outfile:
    writer = csv.writer(outfile, delimiter="\t")
    writer.writerow(["filename", "totalNonACGTNs"])

    for file in sorted(input_dir.glob("*.csv")):
        with open(file, "r", newline="") as infile:
            reader = csv.DictReader(infile, delimiter=";")

            row = next(reader, None)

            if row is None:
                continue

            value = row.get("totalNonACGTNs")

            if value is not None:
                writer.writerow([file.stem, value])
