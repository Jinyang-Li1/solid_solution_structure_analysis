"""classify_crystal_disorder.py - Check and classify crystals for valid disordered atom groups."""

import csv
import traceback
from ccdc import io

INPUT_CSV = "1. disordered_crystals_all.csv"
OUTPUT_HAS_DISORDER = "2. crystal_structures_with_disorder.csv"
OUTPUT_NO_DISORDER = "2. crystal_structures_without_disorder.csv"
IDENTIFIER_COLUMN = "Identifier"


def has_disorder_structure(cry_reader, identifier: str) -> bool:
    """Check if a crystal structure contains valid disordered groups (with atoms)."""
    try:
        crystal = cry_reader.crystal(identifier)
        if not (crystal.disorder and crystal.disorder.assemblies):
            return False
        return any(
            group.atoms
            for assembly in crystal.disorder.assemblies
            for group in assembly.groups
        )
    except Exception:
        return False


def main():
    total = 0
    has_disorder_count = 0
    no_disorder_count = 0

    try:
        with io.CrystalReader("CSD") as cry_reader, \
             open(INPUT_CSV, "r", encoding="utf-8", newline="") as in_file:
            reader = csv.DictReader(in_file)
            fieldnames = reader.fieldnames

            if not fieldnames or IDENTIFIER_COLUMN not in fieldnames:
                print(f"Available columns: {', '.join(fieldnames or [])}")
                raise ValueError(f"Identifier column [{IDENTIFIER_COLUMN}] not found")

            with open(OUTPUT_HAS_DISORDER, "w", encoding="utf-8", newline="") as has_file, \
                 open(OUTPUT_NO_DISORDER, "w", encoding="utf-8", newline="") as no_file:

                has_writer = csv.DictWriter(has_file, fieldnames=fieldnames)
                no_writer = csv.DictWriter(no_file, fieldnames=fieldnames)
                has_writer.writeheader()
                no_writer.writeheader()

                for row in reader:
                    total += 1
                    identifier = row[IDENTIFIER_COLUMN].strip()
                    if not identifier:
                        continue

                    if has_disorder_structure(cry_reader, identifier):
                        has_writer.writerow(row)
                        has_disorder_count += 1
                    else:
                        no_writer.writerow(row)
                        no_disorder_count += 1

                    if total % 1000 == 0:
                        print(
                            f"Processed {total} rows | With disorder: {has_disorder_count} | "
                            f"Without disorder: {no_disorder_count}"
                        )

    except FileNotFoundError:
        print(f"Input file [{INPUT_CSV}] not found")
    except Exception as e:
        print(f"Program error: {e}")
        traceback.print_exc()

    print("\n" + "=" * 60)
    print(f"Processing complete | Total rows: {total}")
    print(f"-> With disorder: {has_disorder_count} rows (saved to {OUTPUT_HAS_DISORDER})")
    print(f"-> Without disorder: {no_disorder_count} rows (saved to {OUTPUT_NO_DISORDER})")
    print("=" * 60)


if __name__ == "__main__":
    main()
