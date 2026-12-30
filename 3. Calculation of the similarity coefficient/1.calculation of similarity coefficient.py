"""calculation_of_similarity_coefficient.py - Computes similarity coefficients between disordered site models using analytical van der Waals volumes."""

from collections import defaultdict
import os
import re
import numpy as np
import pandas as pd
from ccdc import io

EXCEL_PATH = "refcode.xlsx"
OUTPUT_CSV = "similarity_coefficient_with_disorder_site.csv"


class AtomInfo:
    """Encapsulates atomic information, including atoms in disordered groups."""

    def __init__(self, ccdc_atom, occupancy=None):
        self.label = ccdc_atom.label
        self.atomic_symbol = ccdc_atom.atomic_symbol
        self.coordinates = ccdc_atom.coordinates
        self.occupancy = occupancy if occupancy is not None else ccdc_atom.occupancy
        self.vdw_radius = ccdc_atom.vdw_radius


def calculate_sphere_volume(radius_angstrom):
    """Volume of a single van der Waals sphere in A^3."""
    return (4 / 3) * np.pi * radius_angstrom ** 3


def calculate_overlap_volume(r1, r2, distance):
    """Overlap volume of two spheres in A^3."""
    if distance >= r1 + r2:
        return 0.0

    if distance <= abs(r1 - r2):
        return calculate_sphere_volume(min(r1, r2))

    h1 = r1 - (r1 ** 2 - r2 ** 2 + distance ** 2) / (2 * distance)
    h2 = r2 - (r2 ** 2 - r1 ** 2 + distance ** 2) / (2 * distance)

    return (1.0 / 3.0) * np.pi * (h1 ** 2 * (3.0 * r1 - h1) + h2 ** 2 * (3.0 * r2 - h2))


def calculate_analytic_vdw_volume(atom_group):
    """Analytical van der Waals volume subtracting pairwise sphere overlaps."""
    total_volume = 0.0
    overlap_volume = 0.0

    valid_atoms = [
        a for a in atom_group
        if a.coordinates and a.vdw_radius and a.vdw_radius > 0
    ]
    if not valid_atoms:
        return 0.0

    for i, atom1 in enumerate(valid_atoms):
        r1 = atom1.vdw_radius
        total_volume += calculate_sphere_volume(r1)
        coord1 = np.array([atom1.coordinates.x, atom1.coordinates.y, atom1.coordinates.z])

        for atom2 in valid_atoms[i + 1:]:
            r2 = atom2.vdw_radius
            coord2 = np.array([atom2.coordinates.x, atom2.coordinates.y, atom2.coordinates.z])
            distance = np.linalg.norm(coord1 - coord2)
            overlap_volume += calculate_overlap_volume(r1, r2, distance)

    return max(total_volume - overlap_volume, 0.0)


def parse_group(group_str):
    """Parse elemental composition of one group."""
    elem_count = defaultdict(int)
    group_str = re.sub(r"[+-]\d*$", "", group_str).replace("-", "")
    for elem, num in re.findall(r"([A-Z][a-z]?)(\d*)", group_str):
        if elem:
            elem_count[elem] += int(num) if num else 1
    return dict(elem_count)


def _accumulate_elements(tokens):
    """Accumulate elemental counts across a sequence of group tokens."""
    elems = defaultdict(int)
    for token in tokens:
        for elem, count in parse_group(token).items():
            elems[elem] += count
    return dict(elems)


def parse_disorder_site(disorder_site_str):
    """Parse disorder site strings (e.g., H/OH, CH3/Cl, CH3 Br/Cl I, H Cl)."""
    if pd.isna(disorder_site_str) or str(disorder_site_str).strip() == "":
        return None, None

    disorder_site_str = str(disorder_site_str).strip()

    if "/" in disorder_site_str:
        groups = [g.strip() for g in disorder_site_str.split("/") if g.strip()]
        if len(groups) == 2:
            return _accumulate_elements(groups[0].split()), _accumulate_elements(groups[1].split())

    groups = [g.strip() for g in disorder_site_str.split() if g.strip()]
    if len(groups) >= 2:
        mid = len(groups) // 2
        return _accumulate_elements(groups[:mid]), _accumulate_elements(groups[mid:])

    return None, None


def get_atoms_by_element(atom_list, target_elems):
    """Select disordered atoms according to required elemental counts."""
    if not target_elems:
        return []

    elem_counter = defaultdict(list)
    for atom in atom_list:
        if atom.atomic_symbol in target_elems and atom.coordinates and atom.occupancy != 1.0:
            elem_counter[atom.atomic_symbol].append(atom)

    selected_atoms = []
    for elem, req_count in target_elems.items():
        available = elem_counter.get(elem, [])
        if len(available) < req_count:
            return []
        available_sorted = sorted(
            available,
            key=lambda x: x.occupancy if x.occupancy is not None else 0.0,
            reverse=True,
        )
        selected_atoms.extend(available_sorted[:req_count])

    return selected_atoms


def _atom_key(atom):
    """Deduplication key preserving substitutional atoms with different labels/elements at the same coords."""
    coords = (
        (round(atom.coordinates.x, 4), round(atom.coordinates.y, 4), round(atom.coordinates.z, 4))
        if atom.coordinates
        else None
    )
    return (atom.label, atom.atomic_symbol, coords)


def deduplicate_atoms(disorder_atoms, main_atoms):
    """Merge disorder and main atoms without duplicating shared atoms, preferring disorder group occupancy."""
    deduped = []
    seen = set()
    for atom in disorder_atoms + main_atoms:
        key = _atom_key(atom)
        if key not in seen:
            seen.add(key)
            deduped.append(atom)
    return deduped


def select_disorder_groups(assemblies_groups, non_one_atoms, group1_elems, group2_elems):
    """Select disjoint atom sets for group 1 and group 2, preferring distinct crystallographic disorder groups."""
    # 1. Prefer distinct groups within the same disorder assembly, then across assemblies
    candidate_pairs = []
    for groups in assemblies_groups:
        for i in range(len(groups)):
            for j in range(len(groups)):
                if i != j:
                    candidate_pairs.append((groups[i], groups[j]))

    all_groups = [g for groups in assemblies_groups for g in groups]
    for i, g1 in enumerate(all_groups):
        for j, g2 in enumerate(all_groups):
            if i != j:
                candidate_pairs.append((g1, g2))

    for g1_pool, g2_pool in candidate_pairs:
        sel1 = get_atoms_by_element(g1_pool, group1_elems)
        sel2 = get_atoms_by_element(g2_pool, group2_elems)
        if sel1 and sel2:
            keys1 = {_atom_key(a) for a in sel1}
            keys2 = {_atom_key(a) for a in sel2}
            if keys1.isdisjoint(keys2):
                return sel1, sel2

    # 2. Fallback: select from all partial-occupancy atoms while keeping the two sets strictly disjoint
    sel1 = get_atoms_by_element(non_one_atoms, group1_elems)
    if not sel1:
        return [], []
    used_keys = {_atom_key(a) for a in sel1}
    remaining = [a for a in non_one_atoms if _atom_key(a) not in used_keys]
    sel2 = get_atoms_by_element(remaining, group2_elems)
    return sel1, sel2


def process_single_crystal(cry_reader, crystal_id, disorder_site_str):
    """Process one crystal and calculate the similarity coefficient."""
    result = {
        "crystal_id": crystal_id,
        "disorder_site": disorder_site_str,
        "vdw_volume_group1": None,
        "vdw_volume_group2": None,
        "delta": None,
        "tau": None,
        "similarity_coefficient": None,
        "status": "Pending calculation",
    }

    try:
        cry = cry_reader.crystal(crystal_id)
        mol = cry.molecule

        main_atoms = [AtomInfo(atom) for atom in mol.atoms if atom.coordinates]
        disorder_atoms = []
        assemblies_groups = []
        if cry.disorder:
            for assembly in cry.disorder.assemblies:
                asm_groups = []
                for group in assembly.groups:
                    group_occupancy = group.occupancy
                    grp_atoms = [
                        AtomInfo(ccdc_atom, occupancy=group_occupancy)
                        for ccdc_atom in group.atoms
                        if ccdc_atom.coordinates
                    ]
                    if grp_atoms:
                        asm_groups.append(grp_atoms)
                        disorder_atoms.extend(grp_atoms)
                if asm_groups:
                    assemblies_groups.append(asm_groups)

        all_atoms = deduplicate_atoms(disorder_atoms, main_atoms)

        group1_elems, group2_elems = parse_disorder_site(disorder_site_str)
        if not group1_elems or not group2_elems:
            result["status"] = "Failed (invalid disorder site format)"
            return result

        non_one_atoms = [
            atom for atom in all_atoms
            if atom.occupancy is not None and abs(atom.occupancy - 1.0) > 1e-6
        ]

        selected_group1, selected_group2 = select_disorder_groups(
            assemblies_groups, non_one_atoms, group1_elems, group2_elems
        )
        if not selected_group1 or not selected_group2:
            result["status"] = "Failed (insufficient disordered atoms/element mismatch)"
            return result

        all_occ1_atoms = [
            atom for atom in all_atoms
            if atom.occupancy is not None and abs(atom.occupancy - 1.0) <= 1e-6
        ]
        vol1 = calculate_analytic_vdw_volume(all_occ1_atoms + selected_group1)
        vol2 = calculate_analytic_vdw_volume(all_occ1_atoms + selected_group2)

        if vol1 <= 0 or vol2 <= 0:
            result["status"] = "Failed (abnormal volume calculation, result <= 0)"
            return result

        delta = abs(vol1 - vol2)
        tau = min(vol1, vol2)
        similarity = round(1 - delta / tau, 4)

        result["vdw_volume_group1"] = round(vol1, 2)
        result["vdw_volume_group2"] = round(vol2, 2)
        result["delta"] = round(delta, 2)
        result["tau"] = round(tau, 2)
        result["similarity_coefficient"] = similarity
        result["status"] = "Success"

    except Exception as e:
        error_msg = str(e)[:60] + "..." if len(str(e)) > 60 else str(e)
        result["status"] = f"Failed ({error_msg})"

    return result


def read_excel_crystal_data(excel_path):
    """Read crystal IDs and disorder sites from Excel."""
    if not os.path.exists(excel_path):
        raise FileNotFoundError(f"Excel file not found: {excel_path}")

    df = pd.read_excel(excel_path, sheet_name="Sheet1")
    required_cols = ["Identifier", "disorder site"]
    if not all(col in df.columns for col in required_cols):
        raise ValueError("Excel file missing required columns: must contain 'Identifier' and 'disorder site'")

    crystal_data = df[required_cols].dropna().drop_duplicates(subset=required_cols)
    return crystal_data.values.tolist()


def main():
    print("Reading crystal IDs and disorder sites from Excel...")
    try:
        crystal_list = read_excel_crystal_data(EXCEL_PATH)
        print(f"Successfully read {len(crystal_list)} valid crystal entries")
    except Exception as e:
        print(f"Failed to read Excel: {e}")
        return

    print("\nStarting batch calculation of similarity coefficients...")
    results = []
    total = len(crystal_list)

    with io.CrystalReader("CSD") as cry_reader:
        for idx, (crystal_id, disorder_site) in enumerate(crystal_list, 1):
            print(f"Progress: {idx}/{total} | Crystal ID: {crystal_id} | Disorder Site: {disorder_site}")
            results.append(process_single_crystal(cry_reader, crystal_id, disorder_site))

    print(f"\nGenerating result file: {OUTPUT_CSV}")
    column_order = [
        "crystal_id",
        "disorder_site",
        "vdw_volume_group1",
        "vdw_volume_group2",
        "delta",
        "tau",
        "similarity_coefficient",
        "status",
    ]
    df_result = pd.DataFrame(results)[column_order]
    df_result.to_csv(OUTPUT_CSV, index=False, encoding="utf-8-sig")
    print(f"Results saved to: {os.path.abspath(OUTPUT_CSV)}")

    success_count = sum(1 for r in results if r["status"] == "Success")
    print(f"\nCalculation completed! Success: {success_count}, Failed: {total - success_count}")


if __name__ == "__main__":
    main()
