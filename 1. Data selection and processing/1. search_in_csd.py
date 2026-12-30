"""search_in_csd.py - Filters entries that meet specific criteria from the CSD (including solvates/hydrates)."""

import csv
from ccdc import io
from ccdc.search import Search
from rdkit import Chem
from tqdm import tqdm

# -------------------------- Base filtering criteria --------------------------
base_settings = Search.Settings()
base_settings.has_3d_coordinates = True  # With 3D coordinates
base_settings.only_organic = True        # Organic compounds only
base_settings.not_polymeric = True       # Non-polymeric
base_settings.no_powder = True           # No powder diffraction structures
base_settings.max_r_factor = 15          # R-factor <= 15
base_settings.no_metals = True           # No metals
base_settings.must_not_have_elements = [
    'As', 'Te', 'At', 'He', 'Ne', 'Ar', 'Kr', 'Xe', 'Rn',
    'B', 'Al', 'Ga', 'In', 'Tl', 'Si', 'Ge', 'Sn', 'Pb', 'Sb', 'Po'
]

# -------------------------- Disorder structure settings --------------------------
disorder_settings = Search.Settings()
disorder_settings.no_disorder = True  # Test pass -> no disorder; Test fail -> has disorder


def search_and_filter_csd():
    """Perform CSD search and filtering, outputting all qualified crystals and the disordered subset."""
    output_paths = {
        "all_crystals": "1. small_molecule_crystals_all.csv",
        "disorder_crystals": "1. disordered_crystals_all.csv",
    }

    with io.EntryReader("CSD") as csd_reader, \
         open(output_paths["all_crystals"], "w", newline="", encoding="utf-8") as f_all, \
         open(output_paths["disorder_crystals"], "w", newline="", encoding="utf-8") as f_disorder:

        writer_all = csv.writer(f_all)
        writer_disorder = csv.writer(f_disorder)

        header = ["Identifier", "SMILES", "Canonical_SMILES"]
        writer_all.writerow(header)
        writer_disorder.writerow(header)

        for entry in tqdm(csd_reader, desc="Searching & Filtering CSD", unit="entry"):
            if not base_settings.test(entry):
                continue

            if entry.molecule.molecular_weight > 1300:
                continue

            try:
                # Note: Solvates and hydrates are retained.
                raw_smiles = entry.molecule.smiles
                if not raw_smiles:
                    print(f"Entry {entry.identifier}: No valid SMILES, skipping")
                    continue

                rdkit_mol = Chem.MolFromSmiles(raw_smiles)
                canonical_smiles = Chem.MolToSmiles(rdkit_mol, canonical=True) if rdkit_mol else ""

                writer_all.writerow([entry.identifier, raw_smiles, canonical_smiles])

                if not disorder_settings.test(entry):
                    writer_disorder.writerow([entry.identifier, raw_smiles, canonical_smiles])

            except Exception as err:
                print(f"Error processing entry {entry.identifier}: {err}")


if __name__ == "__main__":
    search_and_filter_csd()
