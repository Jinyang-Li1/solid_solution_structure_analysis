"""filter_and_copy_mol2.py - Filters and copies MOL2 files based on entries listed in refcode.txt, handling A/B/C component suffixes."""

from collections import defaultdict
import os
import shutil
import sys

SS_FILE_PATH = "refcode.txt"
SOURCE_FOLDER = "mol2_output"
TARGET_FOLDER = "2. The_selected_mol2_file"
SUFFIX_MARKERS = (" A.", " B.", " C.", "_A.", "_B.", "_C.")


def extract_base_entry(filename):
    """Extract base Refcode stem from a MOL2 filename, stripping A/B/C component suffixes."""
    for marker in SUFFIX_MARKERS:
        if marker in filename:
            return filename.split(marker)[0]
    return os.path.splitext(filename)[0]


def main():
    if not os.path.exists(SS_FILE_PATH):
        print(f"Error: Entry file not found - {SS_FILE_PATH}")
        sys.exit(1)

    if not os.path.exists(SOURCE_FOLDER):
        print(f"Error: MOL2 source directory not found - {SOURCE_FOLDER}")
        sys.exit(1)

    with open(SS_FILE_PATH, "r", encoding="utf-8") as f:
        target_entries = [line.strip() for line in f if line.strip()]
    print(f"Read {len(target_entries)} target entries")

    os.makedirs(TARGET_FOLDER, exist_ok=True)

    mol2_files = [f for f in os.listdir(SOURCE_FOLDER) if f.lower().endswith(".mol2")]
    if not mol2_files:
        print(f"Warning: No .mol2 files found in {SOURCE_FOLDER}")
        sys.exit(1)
    print(f"Found {len(mol2_files)} .mol2 files in source")

    mol2_file_groups = defaultdict(list)
    for filename in mol2_files:
        mol2_file_groups[extract_base_entry(filename)].append(filename)

    copied_count = 0
    unmatched_entries = []

    for entry in target_entries:
        if entry in mol2_file_groups:
            for file_to_copy in mol2_file_groups[entry]:
                shutil.copy2(
                    os.path.join(SOURCE_FOLDER, file_to_copy),
                    os.path.join(TARGET_FOLDER, file_to_copy),
                    follow_symlinks=False,
                )
            copied_count += len(mol2_file_groups[entry])
        else:
            unmatched_entries.append(entry)

    print("\nProcessing complete")
    matched_count = sum(1 for e in target_entries if e in mol2_file_groups)
    print(f"Copied {copied_count} files (covers {matched_count} unique entries)")
    print(f"Saved to: {TARGET_FOLDER}")

    unique_unmatched = list(set(unmatched_entries))
    if unique_unmatched:
        print(f"Unmatched entries ({len(unique_unmatched)} total):")
        tail = f", +{len(unique_unmatched) - 10}" if len(unique_unmatched) > 10 else ""
        print(f"  First 10: {', '.join(unique_unmatched[:10])}{tail}")


if __name__ == "__main__":
    main()
