"""csd_formula_solid_solution_analysis.py - Classifies CSD refcodes by comparing ordered and disordered molecular formulas."""

import csv
from ccdc.io import EntryReader

INPUT_CSV = "7. refcodes_any_different.csv"
SAME_PATH = "9. same_molecular_formula_in_same_atom_disorder.csv"
DIFFERENT_PATH = "9. different_molecular_formula_in_same_atom_disorder.csv"


def classify_formula_comparison(input_csv):
    """Classify refcodes into same/different formulas via CSD formula comparison."""
    output_headers = ["refcode", "molecule_formula", "disordered_molecule_formula"]

    try:
        with open(input_csv, "r", encoding="utf-8-sig", newline="") as f:
            reader = csv.reader(f)
            next(reader)
            refcodes = [row[0].strip() for row in reader if row and row[0].strip()]

        if not refcodes:
            print("No valid refcodes found (check input CSV)")
            return
        total = len(refcodes)
    except FileNotFoundError:
        print(f"Input file not found: {input_csv}")
        return
    except Exception as e:
        print(f"Failed to read input: {e}")
        return

    error_count = 0
    try:
        with EntryReader("CSD") as csd_reader, \
             open(SAME_PATH, "w", newline="", encoding="utf-8-sig") as same_f, \
             open(DIFFERENT_PATH, "w", newline="", encoding="utf-8-sig") as different_f:

            same_writer = csv.DictWriter(same_f, fieldnames=output_headers)
            different_writer = csv.DictWriter(different_f, fieldnames=output_headers)
            same_writer.writeheader()
            different_writer.writeheader()

            for refcode in refcodes:
                try:
                    entry = csd_reader.entry(refcode)
                    reg_formula = entry.molecule.formula.strip()
                    dis_formula = entry.disordered_molecule.formula.strip()

                    data = {
                        "refcode": refcode,
                        "molecule_formula": reg_formula,
                        "disordered_molecule_formula": dis_formula,
                    }
                    if reg_formula == dis_formula:
                        same_writer.writerow(data)
                        print(f"Processed: {refcode} -> Same formula")
                    else:
                        different_writer.writerow(data)
                        print(f"Processed: {refcode} -> Different formula")

                except Exception as e:
                    error_count += 1
                    err_msg = f"{str(e)[:30]}..." if len(str(e)) > 30 else str(e)
                    print(f"Error processing {refcode}: {err_msg}")
    except Exception as e:
        print(f"CSD EntryReader init failed: {e}")
        return

    success = total - error_count
    print("\n===== Done =====")
    print(f"Total Refcodes: {total} | Success: {success} | Errors: {error_count}")
    print("\nOutputs:")
    print(f"- Same formula: {SAME_PATH}")
    print(f"- Different formula: {DIFFERENT_PATH}")


if __name__ == "__main__":
    classify_formula_comparison(INPUT_CSV)
