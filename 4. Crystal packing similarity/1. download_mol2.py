"""download_mol2.py - Exports MOL2 structure files from the CSD and strips CRYSIN and SUBSTRUCTURE records."""

import os
import sys
import pandas as pd
from ccdc import io

CSV_FILE_PATH = "refcode.csv"
OUTPUT_DIR = "mol2_output"


def strip_crysin_and_substructure(file_path):
    """Remove @<TRIPOS>CRYSIN and @<TRIPOS>SUBSTRUCTURE blocks from a MOL2 file."""
    with open(file_path, "r", encoding="utf-8") as f:
        lines = f.readlines()

    filtered_lines = []
    skip_section = False

    for line in lines:
        if line.startswith("@<TRIPOS>CRYSIN") or line.startswith("@<TRIPOS>SUBSTRUCTURE"):
            skip_section = True
            continue

        if skip_section:
            if line.startswith("@"):
                skip_section = False
                filtered_lines.append(line)
            continue

        filtered_lines.append(line)

    with open(file_path, "w", encoding="utf-8") as f:
        f.writelines(filtered_lines)


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    try:
        df = pd.read_csv(CSV_FILE_PATH)
    except Exception as e:
        print(f"Failed to read CSV: {e}")
        sys.exit(1)

    failed_codes = []
    with io.EntryReader("CSD") as reader:
        for idx, row in df.iterrows():
            code = str(row.iloc[0]).strip()
            refcode = code

            try:
                if not refcode or len(refcode) < 6 or not refcode[:6].isalnum():
                    print(f"Skipping invalid identifier (row {idx + 1}): '{code}'")
                    failed_codes.append({"code": code, "reason": "Invalid identifier format", "row": idx + 1})
                    continue

                entry = reader.entry(refcode)
            except KeyError:
                if len(refcode) > 6:
                    truncated_refcode = refcode[:6]
                    print(f"Full identifier '{refcode}' not found, trying truncated '{truncated_refcode}'")
                    try:
                        entry = reader.entry(truncated_refcode)
                        refcode = truncated_refcode
                    except KeyError:
                        print(f"Entry not found (row {idx + 1}): {code} (both full and truncated refcodes invalid)")
                        failed_codes.append({"code": code, "reason": "CSD entry not found", "row": idx + 1})
                        continue
                else:
                    print(f"Entry not found (row {idx + 1}): {code}")
                    failed_codes.append({"code": code, "reason": "CSD entry not found", "row": idx + 1})
                    continue

            try:
                if hasattr(entry, "molecule") and entry.molecule is not None:
                    molecule = entry.molecule
                elif hasattr(entry, "crystal") and entry.crystal is not None:
                    molecule = entry.crystal.to_molecule()
                else:
                    raise ValueError("Entry contains no molecule or crystal information")

                molecule.identifier = refcode
                file_path = os.path.join(OUTPUT_DIR, f"{code}.mol2")

                with io.MoleculeWriter(file_path) as writer:
                    writer.write(molecule)
                    print(f"Successfully saved: {code} -> {file_path}")

                strip_crysin_and_substructure(file_path)
                print(f"Removed crystal and substructure information for {code}")
            except Exception as e:
                print(f"Processing failed (row {idx + 1}): {code} - Error: {e}")
                failed_codes.append({"code": code, "reason": str(e), "row": idx + 1})

    if failed_codes:
        print("\n=== Processing Failure Report ===")
        for failure in failed_codes:
            print(f"Row {failure['row']}: {failure['code']} - {failure['reason']}")

        report_path = os.path.join(OUTPUT_DIR, "failure_report.csv")
        pd.DataFrame(failed_codes).to_csv(report_path, index=False)
        print(f"\nDetailed failure report saved to: {report_path}")
    else:
        print("\nAll entries processed successfully!")


if __name__ == "__main__":
    main()
