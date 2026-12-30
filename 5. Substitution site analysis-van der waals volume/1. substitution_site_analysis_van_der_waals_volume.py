"""substitution_site_analysis_van_der_waals_volume.py - Interactive tool to compute geometric van der Waals volumes for user-selected disordered atom groups."""

import traceback
import numpy as np
from ccdc import io


class AtomInfo:
    """Minimal atom wrapper used only for volume calculation."""

    def __init__(self, ccdc_atom, occupancy=None):
        self.label = ccdc_atom.label
        self.atomic_symbol = ccdc_atom.atomic_symbol
        self.coordinates = ccdc_atom.coordinates

        occ = occupancy if occupancy is not None else getattr(ccdc_atom, "occupancy", None)
        self.occupancy = occ if occ is not None else 1.0
        self.vdw_radius = getattr(ccdc_atom, "vdw_radius", None)


def calculate_sphere_volume(radius):
    """Volume of a sphere of given radius in A^3."""
    return (4.0 / 3.0) * np.pi * radius ** 3


def calculate_overlap_volume(r1, r2, distance):
    """
    Volume of intersection of two spheres (r1, r2) whose centers are
    `distance` apart, using the two-cap formula:

        V = (pi / 3) * [h1^2 (3 r1 - h1) + h2^2 (3 r2 - h2)]
    """
    if distance >= r1 + r2:
        return 0.0

    if distance <= abs(r1 - r2):
        return calculate_sphere_volume(min(r1, r2))

    h1 = r1 - (r1 ** 2 - r2 ** 2 + distance ** 2) / (2.0 * distance)
    h2 = r2 - (r2 ** 2 - r1 ** 2 + distance ** 2) / (2.0 * distance)

    return (1.0 / 3.0) * np.pi * (
        h1 ** 2 * (3.0 * r1 - h1)
        + h2 ** 2 * (3.0 * r2 - h2)
    )


def calculate_vdw_volume_geometric(atom_group):
    """Compute sum(sphere) - sum(pairwise overlap); returns 0.0 if no valid atom."""
    valid = [
        a for a in atom_group
        if a.coordinates and a.vdw_radius and a.vdw_radius > 0
    ]
    if not valid:
        return 0.0

    total = 0.0
    overlap = 0.0

    for i, a1 in enumerate(valid):
        r1 = a1.vdw_radius
        total += calculate_sphere_volume(r1)
        c1 = np.array([a1.coordinates.x, a1.coordinates.y, a1.coordinates.z])

        for a2 in valid[i + 1:]:
            c2 = np.array([a2.coordinates.x, a2.coordinates.y, a2.coordinates.z])
            d = float(np.linalg.norm(c1 - c2))
            overlap += calculate_overlap_volume(r1, a2.vdw_radius, d)

    return max(total - overlap, 0.0)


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


def main():
    crystal_id = input("Enter CSD refcode (e.g. HOLJAU): ").strip().upper()
    if not crystal_id:
        print("Empty refcode; aborting.")
        return

    try:
        with io.CrystalReader("CSD") as cry_reader:
            cry = cry_reader.crystal(crystal_id)
            if cry is None:
                print(f"Refcode '{crystal_id}' not found in CSD")
                return

            mol = cry.molecule
            if mol is None:
                print(f"Refcode '{crystal_id}' has no molecule object")
                return

            disorder_atoms = []
            disorder = getattr(cry, "disorder", None)
            if disorder:
                for assembly in disorder.assemblies:
                    for group in assembly.groups:
                        occ = getattr(group, "occupancy", None)
                        if occ is None and group.atoms:
                            occ = getattr(group.atoms[0], "occupancy", None)
                        for a in group.atoms:
                            disorder_atoms.append(AtomInfo(a, occupancy=occ))

            all_atoms = deduplicate_atoms(disorder_atoms, [AtomInfo(a) for a in mol.atoms])

            print("\n=== Atoms with occupancy != 1.0 ===")
            n_disordered = 0
            for a in all_atoms:
                if a.occupancy is not None and abs(a.occupancy - 1.0) > 1e-6:
                    n_disordered += 1
                    if a.coordinates:
                        r = a.vdw_radius if a.vdw_radius else 0.0
                        print(f"  {a.label:6s} {a.atomic_symbol:>2s} occ={a.occupancy:.3f}  vdW={r:.2f} A")
                    else:
                        print(f"  {a.label:6s} {a.atomic_symbol:>2s} occ={a.occupancy:.3f}  (missing coords)")

            if n_disordered == 0:
                print("  (no disordered atoms found)")

            def read_group(prompt):
                toks = [t for t in input(prompt).strip().split() if t]
                atoms = [a for a in all_atoms if a.label in toks]
                if len(atoms) != len(toks):
                    print(f"  Note: requested {len(toks)} labels, matched {len(atoms)} atoms")
                return atoms

            g1 = read_group("\nLabels for GROUP 1 (space separated): ")
            g2 = read_group("Labels for GROUP 2 (space separated): ")
            if not g1 and not g2:
                print("No atoms matched; aborting.")
                return

            def report(atoms, name):
                if not atoms:
                    print(f"\n=== {name} ===\n  (empty)")
                    return None
                v = calculate_vdw_volume_geometric(atoms)
                print(f"\n=== {name} ===")
                print(f"  n_atoms: {len(atoms)}")
                print(f"  geometric vdW volume: {v:.2f} A^3")
                return v

            v1 = report(g1, "Group 1")
            v2 = report(g2, "Group 2")

            if v1 and v2 and v1 > 0 and v2 > 0:
                delta = abs(v1 - v2)
                print("\n=== Summary ===")
                print(f"  V_group1 = {v1:.2f} A^3")
                print(f"  V_group2 = {v2:.2f} A^3")
                print(f"  delta    = {delta:.2f} A^3")

    except Exception as e:
        print(f"Error: {e}")
        traceback.print_exc()


if __name__ == "__main__":
    main()
