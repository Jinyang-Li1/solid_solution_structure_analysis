"""extract_disorder_details.py - Extract disorder details from the CSD for deduplicated identifiers."""

import csv
from ccdc import io
from tqdm import tqdm

INPUT_CSV = "3. crystal_structures_with_disorder_deduplicate.csv"
OUTPUT_CSV = "4. crystal_structures_disorder_details.csv"


def main():
    with open(INPUT_CSV, "r", encoding="utf-8", newline="") as infile:
        csv_reader = csv.reader(infile)
        headers = next(csv_reader)
        new_headers = headers[:3] + ["disorder detail"]
        data_rows = list(csv_reader)

    with io.CrystalReader("CSD") as csd_reader, \
         open(OUTPUT_CSV, "w", newline="", encoding="utf-8") as outfile:
        csv_writer = csv.writer(outfile)
        csv_writer.writerow(new_headers)

        for row in tqdm(data_rows, desc="Processing rows"):
            identifier = row[0]
            try:
                entry = csd_reader.entry(identifier)
                disorder_details = str(entry.disorder_details).strip() if entry.disorder_details else ""
                csv_writer.writerow(row[:3] + [disorder_details])
            except Exception as e:
                print(f"Error processing {identifier}: {e}")
                csv_writer.writerow(row[:3] + [""])


if __name__ == "__main__":
    main()
