"""deduplicate_disordered_structures.py - Deduplicate disordered structures by retaining the lowest-numbered Refcode entry per stem."""

import csv

INPUT_CSV = "2. crystal_structures_with_disorder.csv"
OUTPUT_CSV = "3. crystal_structures_with_disorder_deduplicate.csv"


def main():
    unique_codes = {}

    with open(INPUT_CSV, "r", encoding="utf-8", newline="") as infile:
        reader = csv.reader(infile)
        header = next(reader)

        for row in reader:
            identifier = row[0]
            if len(identifier) > 6 and identifier[6:].isdigit():
                code = identifier[:6]
                number = int(identifier[6:])
                if code in unique_codes:
                    existing_identifier = unique_codes[code][0]
                    if len(existing_identifier) > 6 and existing_identifier[6:].isdigit():
                        existing_number = int(existing_identifier[6:])
                        if number < existing_number:
                            unique_codes[code] = row
                else:
                    unique_codes[code] = row
            else:
                unique_codes[identifier] = row

    with open(OUTPUT_CSV, "w", newline="", encoding="utf-8") as outfile:
        writer = csv.writer(outfile)
        writer.writerow(header)
        writer.writerows(unique_codes.values())


if __name__ == "__main__":
    main()
