"""disordered_details_split_processor.py - Splits disorder_details descriptions into one column per disordered site."""

import csv
import re
from ccdc import io
from tqdm import tqdm

INPUT_FILE = "5. crystal_structures_disorder_with_occupancy.csv"
OUTPUT_FILE = "6. crystal_structures_disorder_with_occupancy_split.csv"
SPLIT_PATTERN = re.compile(r";|\.(?=\s+[A-Z])")


def split_sentence(sentence):
    """Split text at semicolons or sentence-ending periods followed by space and uppercase letter."""
    if not sentence:
        return []

    parts = [part.strip() for part in SPLIT_PATTERN.split(sentence) if part.strip()]
    return [part[:-1].strip() if part.endswith(".") else part for part in parts]


def process_data():
    """Read input entries, retrieve and split CSD disorder_details, and export aligned columns."""
    with open(INPUT_FILE, "r", encoding="utf-8", newline="") as infile:
        reader = csv.reader(infile)
        headers = next(reader)
        rows = list(reader)

    records = []
    max_new_columns = 0

    with io.CrystalReader("CSD") as csd_reader:
        for row in tqdm(rows, desc="Processing entries", unit="entry"):
            identifier = row[0]
            try:
                entry = csd_reader.entry(identifier)
                details = str(entry.disorder_details) if entry.disorder_details else ""
                parts = split_sentence(details)
                max_new_columns = max(max_new_columns, len(parts))
                records.append((row[:3], parts, False))
            except Exception as e:
                print(f"Error: {identifier} - {e}")
                records.append((row[:3], ["ERROR"], True))

    new_headers = headers[:3] + [f"disorder{i + 1}" for i in range(max_new_columns)]

    with open(OUTPUT_FILE, "w", newline="", encoding="utf-8") as outfile:
        writer = csv.writer(outfile)
        writer.writerow(new_headers)

        for prefix, parts, is_error in records:
            if is_error:
                writer.writerow(prefix + ["ERROR"] + [""] * (max_new_columns - 1))
            else:
                writer.writerow(prefix + parts + [""] * (max_new_columns - len(parts)))


if __name__ == "__main__":
    process_data()
