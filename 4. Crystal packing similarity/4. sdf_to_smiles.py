"""sdf_to_smiles.py - Batch converts SDF files to canonical SMILES using RDKit."""

import argparse
import logging
import os
import time
import pandas as pd
from rdkit import Chem
from rdkit.Chem import SanitizeFlags
from tqdm import tqdm


def setup_logger(log_file):
    """Configure logger to record processing details and errors."""
    logger = logging.getLogger("sdf_to_smiles")
    logger.setLevel(logging.INFO)

    if not logger.handlers:
        formatter = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setLevel(logging.INFO)
        file_handler.setFormatter(formatter)

        console_handler = logging.StreamHandler()
        console_handler.setLevel(logging.INFO)
        console_handler.setFormatter(formatter)

        logger.addHandler(file_handler)
        logger.addHandler(console_handler)

    return logger


def check_molecule_validity(mol):
    """Check molecular structure validity and return issue message or None."""
    atom_count = mol.GetNumAtoms()
    if atom_count < 3:
        return "Too few atoms (<3), possibly a fragment"

    h_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 1)
    if h_count > atom_count * 0.5:
        return "High proportion of hydrogen atoms, potential structure issue"

    common_atoms = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in common_atoms:
            return f"Contains uncommon atom type: {atom.GetAtomicNum()}"

    return None


def convert_sdf_to_smiles(sdf_path, logger, add_hydrogens=False, strict=False):
    """Convert single SDF file to canonical SMILES string."""
    try:
        if not os.path.exists(sdf_path):
            return None, None, f"File not found: {sdf_path}"

        mol_supplier = Chem.SDMolSupplier(sdf_path, removeHs=not add_hydrogens)
        mol = next(iter(mol_supplier), None)
        if mol is None:
            return None, None, "Failed to read SDF file: possibly invalid format"

        validity_check = check_molecule_validity(mol)
        if validity_check:
            if strict:
                return None, None, f"Structure validation failed: {validity_check}"
            logger.warning(f"Structure warning: {validity_check}, continuing processing")

        sanitize_flags = SanitizeFlags.SANITIZE_ALL
        try:
            Chem.SanitizeMol(mol, sanitize_flags)
        except ValueError as e:
            try:
                Chem.SanitizeMol(mol, sanitize_flags ^ SanitizeFlags.SANITIZE_KEKULIZE)
                logger.warning(f"Molecule required non-standard processing: {sdf_path}, error: {e}")
            except Exception:
                return None, None, f"Molecular structure unrecoverable: {e}"

        try:
            canonical_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
            if not canonical_smiles:
                raise ValueError("Empty SMILES generated")
            return canonical_smiles, canonical_smiles, None
        except Exception as e:
            logger.error(f"Failed to generate SMILES: {sdf_path}, error: {e}")
            return None, None, f"SMILES generation failed: {e}"

    except Exception as e:
        logger.error(f"Error processing file {sdf_path}: {e}")
        return None, None, f"Processing exception: {e}"


def extract_base_refcode(filename):
    """Extract base Refcode stem from an SDF filename, stripping extensions and A/B/C suffixes."""
    stem = filename[:-7] if filename.lower().endswith(".sdf.gz") else os.path.splitext(filename)[0]
    for suffix in (" A", " B", " C", "_A", "_B", "_C"):
        if stem.endswith(suffix):
            return stem[: -len(suffix)]
    return stem


def batch_convert_sdf_to_smiles(
    input_dir, output_dir, success_csv, fail_csv, log_file,
    add_hydrogens=False, strict=False, start_time=None,
):
    """Batch convert SDF files to SMILES with separate success/failure tracking."""
    os.makedirs(output_dir, exist_ok=True)
    success_csv = os.path.join(output_dir, success_csv)
    fail_csv = os.path.join(output_dir, fail_csv)
    log_file = os.path.join(output_dir, log_file)

    logger = setup_logger(log_file)
    logger.info(f"Input directory: {input_dir}")
    logger.info(f"Success results saved to: {success_csv}")
    logger.info(f"Failure results saved to: {fail_csv}")

    if not os.path.exists(input_dir):
        logger.error(f"Input directory does not exist: {input_dir}")
        print(f"Error: Input directory '{input_dir}' does not exist")
        return

    sdf_files = sorted(f for f in os.listdir(input_dir) if f.endswith((".sdf", ".sdf.gz")))
    total = len(sdf_files)
    if total == 0:
        logger.warning("No SDF files found in input directory")
        print("Warning: No SDF files found")
        return

    success_results = []
    fail_results = []
    success = 0
    error_categories = {}

    if start_time is None:
        start_time = time.time()

    print(f"Starting processing of {total} files...")
    for sdf_file in tqdm(sdf_files, desc="Conversion progress"):
        path = os.path.join(input_dir, sdf_file)
        raw_smiles, std_smiles, error = convert_sdf_to_smiles(path, logger, add_hydrogens, strict)

        refcode = extract_base_refcode(sdf_file)
        result = {
            "refcode": refcode,
            "filename": sdf_file,
            "smiles": raw_smiles,
            "standardized_smiles": std_smiles,
            "error": error,
        }

        if error:
            fail_results.append(result)
            error_type = error.split(":")[0] if ":" in error else error
            error_categories[error_type] = error_categories.get(error_type, 0) + 1
        else:
            success_results.append(result)
            success += 1

    elapsed = time.time() - start_time
    print(f"\nProcessing complete: {success}/{total} successful")
    print(f"Time elapsed: {elapsed:.2f} seconds")
    print("\nError statistics:")
    for error_type, count in sorted(error_categories.items(), key=lambda x: x[1], reverse=True):
        print(f"  {error_type}: {count}")

    try:
        if success_results:
            pd.DataFrame(success_results).to_csv(success_csv, index=False)
            print(f"Success results saved to: {success_csv}")
        if fail_results:
            pd.DataFrame(fail_results).to_csv(fail_csv, index=False)
            print(f"Failure results saved to: {fail_csv}")
    except Exception as e:
        print(f"Failed to save files: {e}")


def main():
    parser = argparse.ArgumentParser(description="Batch convert SDF files to SMILES using RDKit")
    parser.add_argument("-i", "--input", default="3. The_generated_sdf_file", help="Input directory containing SDF files")
    parser.add_argument("-o", "--output", default="4. sdf_to_smiles_output", help="Output directory for results")
    parser.add_argument("-sc", "--success-csv", default="success.csv", help="Filename for successful conversions CSV")
    parser.add_argument("-fc", "--fail-csv", default="fail.csv", help="Filename for failed conversions CSV")
    parser.add_argument("--addh", action="store_true", help="Keep hydrogen atoms (remove by default)")
    parser.add_argument("--strict", action="store_true", help="Strict mode: terminate on problematic molecules")

    args = parser.parse_args()
    batch_convert_sdf_to_smiles(
        args.input,
        args.output,
        args.success_csv,
        args.fail_csv,
        "sdf_to_smiles.log",
        add_hydrogens=args.addh,
        strict=args.strict,
        start_time=time.time(),
    )


if __name__ == "__main__":
    main()
