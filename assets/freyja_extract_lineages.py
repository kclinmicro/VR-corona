#!/usr/bin/env python3

from pathlib import Path
import csv

input_dir = Path("/path/to/variants/freyja/demix")

with open("lineages.tsv", "w", newline="") as out:
    writer = csv.writer(out, delimiter="\t")
    writer.writerow(["filename", "lineages"])

    for file in sorted(input_dir.glob("*.tsv")):
        lineage = ""

        with open(file) as f:
            for line in f:
                if line.startswith("lineages"):
                    lineage = line.split(None, 1)[1].strip()
                    break

        writer.writerow([file.stem, lineage])
