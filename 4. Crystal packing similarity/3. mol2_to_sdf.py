"""mol2_to_sdf.py - Converts MOL2 files to SDF format using Open Babel."""

import os
import subprocess

INPUT_FOLDER = "2. The_selected_mol2_file"
OUTPUT_FOLDER = "3. The_generated_sdf_file"


def main():
    if not os.path.exists(INPUT_FOLDER):
        print(f"Error: Input folder '{INPUT_FOLDER}' not found")
        return

    os.makedirs(OUTPUT_FOLDER, exist_ok=True)
    mol2_files = sorted(f for f in os.listdir(INPUT_FOLDER) if f.lower().endswith(".mol2"))
    total = len(mol2_files)

    if not mol2_files:
        print(f"No .mol2 files found in {INPUT_FOLDER}")
        return

    print(f"Starting conversion: {total} file(s) to process")
    for i, filename in enumerate(mol2_files, 1):
        input_path = os.path.join(INPUT_FOLDER, filename)
        output_path = os.path.join(OUTPUT_FOLDER, os.path.splitext(filename)[0] + ".sdf")
        subprocess.run(["obabel", input_path, "-O", output_path], check=True)
        print(f"Processed {i}/{total}: {filename}")

    print(f"Conversion complete. Output saved to {OUTPUT_FOLDER}")


if __name__ == "__main__":
    main()
