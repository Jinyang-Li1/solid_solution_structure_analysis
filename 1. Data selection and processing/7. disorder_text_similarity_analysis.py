"""disorder_text_similarity_analysis.py - Analyzes split disorder descriptions to classify textual similarity across sites."""

import csv
import re
import traceback
from tqdm import tqdm

INPUT_FILE = "6. crystal_structures_disorder_with_occupancy_split.csv"
UNMATCHED_FILE = "7. unmatched_rows_atom_disorder_analysis.csv"
SAME_REFCODE_FILE = "7. refcodes_all_same.csv"
DIFFERENT_REFCODE_FILE = "7. refcodes_any_different.csv"

DISORDER_TERMS = [
    "partially disordered", "two-fold disordered", "equally disordered",
    "each disordered", "disordered", "disorder", "refined",
]
TWO_SITES_TERMS = [
    "two sites", "two configurations", "two positions disorder", "two positions", "two equal sites", "two sets",
    "two possible sites", "2 positions", "2 configurations", "2 positions disorder", "2 equal sites",
    "between the two", "disordered between two", "two orientations", "two enantiomers", "twofold disordered",
    "mixed occupancy", "alternate positions", "twofold site", "equal occupancy", "over sites", "0.5:0.5", "1:1 ratio",
    "2 position", "2 site", "2 sites", "2 configuration", "2 equal site", "two position",
]
THREE_SITES_TERMS = [
    "three sites", "three configurations", "three positions", "three sets",
    "triple sites", "three-fold disorder", "three alternative positions", "3 ring sites",
    "3 positions", "3 sites", "3 configurations", "3 positions disorder", "3 equal sites",
]
FOUR_SITES_TERMS = [
    "four sites", "four configurations", "four positions", "four sets",
    "quadruple sites", "four-fold disorder", "four alternative positions",
    "4 positions", "4 sites", "4 configurations", "4 positions disorder", "4 equal sites",
]
FIVE_SITES_TERMS = [
    "five sites", "five configurations", "five positions", "five sets",
    "quintuple sites", "five-fold disorder", "five alternative positions",
    "5 positions", "5 sites", "5 configurations", "5 positions disorder", "5 equal sites",
]

DISORDER_PATTERN = re.compile(
    r"(?i)\b(" + "|".join(map(re.escape, DISORDER_TERMS)) + r")\b"
)
OCCUPANCY_PATTERN = re.compile(
    r"(?:occupancy of|occupation factors of|occupancies of|occupancies|occupancy|s\.o\.f\.s|ratio|mixed|disordered|equal|0\.\d+|1:1)\s*[:,\s-]?\s*((?:\d+\.?\d*[:,\s-]?)+)",
    flags=re.IGNORECASE,
)
IMPLICIT_TWO_PATTERN = re.compile(r"\btwo\b.*?(disorder|occupancy|ratio|mixed|alternate)")

REMOVE_PATTERNS = [
    (r",\s*respectively", "", re.IGNORECASE),
    (r"\s*from\s+[^,]+,", ",", re.IGNORECASE),
    (r"\b(group|groups|on|both|atom|atoms|all|a|an|the|some|any|is|was|were|are|one)\b", "", re.IGNORECASE),
]

ELEMENT_SYMBOLS = {
    "H", "He",
    "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy",
    "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi",
    "Po", "At", "Rn",
    "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf",
    "Es", "Fm", "Md", "No", "Lr",
    "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc",
    "Lv", "Ts", "Og",
}

MULTI_SITE_SPECS = (
    (THREE_SITES_TERMS, 3, "equal (0.33:0.33:0.33)"),
    (FOUR_SITES_TERMS, 4, "equal (0.25:0.25:0.25:0.25)"),
    (FIVE_SITES_TERMS, 5, "equal (0.2:0.2:0.2:0.2:0.2)"),
)


def clean_text(text):
    """Clean input text by applying predefined regex patterns and normalizing punctuation/spaces."""
    if not isinstance(text, str):
        return ""
    for pattern, repl, flags in REMOVE_PATTERNS:
        text = re.sub(pattern, repl, text, flags=flags)
    text = re.sub(r"[,]+", ",", text)
    return re.sub(r"\s+", " ", text).strip()


def analyze_molecule(parts):
    """Analyze textual composition similarity across split disorder segments."""
    if not parts:
        return None
    split_parts = [re.split(r",\s?", part) for part in parts]
    max_length = max(len(sub_parts) for sub_parts in split_parts)
    for sub_parts in split_parts:
        sub_parts.extend([""] * (max_length - len(sub_parts)))

    for i in range(max_length):
        signatures = []
        for sub_parts in split_parts:
            part = sub_parts[i]
            if part:
                first_two_chars = part[:2]
                if first_two_chars in ELEMENT_SYMBOLS:
                    signature = first_two_chars
                elif first_two_chars[0] in ELEMENT_SYMBOLS:
                    signature = first_two_chars[0]
                else:
                    only_letters = "".join(filter(str.isalpha, first_two_chars))
                    if signatures and "".join(filter(str.isalpha, signatures[0])) != only_letters:
                        return "different"
                    signature = only_letters
                signatures.append(signature)
        if signatures and not all(sig == signatures[0] for sig in signatures):
            return "different"
    return "same"


def process_cell(cell):
    """Extract disorder segments, occupancy, and similarity label from a single cell."""
    cell = clean_text(cell)
    parts = [cell]
    occupancy = None
    same_molecule = None
    different_molecule = None
    is_matched = False

    lower_cell = cell.lower()
    disorder_positions = [lower_cell.find(t) for t in DISORDER_TERMS if lower_cell.find(t) != -1]
    if disorder_positions:
        is_matched = True
        first_disorder_pos = min(disorder_positions)
        sub_str = cell[:first_disorder_pos].strip()

        occupancy_match = OCCUPANCY_PATTERN.search(cell)
        has_two_occupancy = bool(occupancy_match and len(occupancy_match.group(1).split(":")) == 2)
        has_two_sites_keyword = any(term in lower_cell for term in TWO_SITES_TERMS)
        has_implicit_two = bool(IMPLICIT_TWO_PATTERN.search(lower_cell))
        has_two_sites = has_two_sites_keyword or has_two_occupancy or has_implicit_two

        fallback_text = DISORDER_PATTERN.sub("", cell).strip()
        effective_text = (sub_str if sub_str else fallback_text).strip()

        if " and " in sub_str or has_two_sites:
            if " and " in sub_str:
                parts = [p.strip() for p in sub_str.split(" and ")]
            else:
                parts = [effective_text] * 2
            if occupancy_match:
                occupancy = occupancy_match.group(1)
            elif "equal" in lower_cell:
                occupancy = "equal (0.5:0.5)"
        else:
            for terms, site_count, equal_label in MULTI_SITE_SPECS:
                if any(term in lower_cell for term in terms):
                    parts = [effective_text] * site_count
                    if occupancy_match:
                        occupancy = occupancy_match.group(1)
                    elif "equal" in lower_cell:
                        occupancy = equal_label
                    break

        valid_parts = [p for p in parts if p]
        if valid_parts:
            similarity = analyze_molecule(valid_parts)
            same_molecule = "same" if similarity == "same" else None
            different_molecule = "different" if similarity != "same" else None

    return parts, occupancy, same_molecule, different_molecule, is_matched


def process_file():
    """Process input CSV column-wise, classify refcodes, and export results."""
    refcode_status = {}
    try:
        with open(INPUT_FILE, "r", newline="", encoding="utf-8") as infile:
            reader = csv.reader(infile)
            header = next(reader)
            data = list(reader)

        row_matched = [False] * len(data)
        for col_index in tqdm(range(3, len(header)), desc="Processing columns"):
            col_results = []
            max_parts = 0

            for row_idx, row in enumerate(tqdm(data, desc=f"Processing column {col_index + 1}", leave=False)):
                cell = row[col_index] if col_index < len(row) else ""
                parts, occupancy, same, different, is_matched = process_cell(cell)
                if is_matched:
                    row_matched[row_idx] = True
                    max_parts = max(max_parts, len(parts))
                    col_results.append((row, cell, parts, occupancy, same, different))

                    refcode = row[0]
                    if same is not None or different is not None:
                        if different == "different":
                            refcode_status[refcode] = "different"
                        elif same == "same" and refcode not in refcode_status:
                            refcode_status[refcode] = "same"

            dynamic_header = (
                header[:3]
                + [header[col_index]]
                + [f"Part {i + 1}" for i in range(max_parts)]
                + ["occupancy", "same molecule", "different molecule"]
            )
            processed_data = [
                row[:3]
                + [cell]
                + parts
                + [""] * (max_parts - len(parts))
                + [occupancy or "", same or "", different or ""]
                for row, cell, parts, occupancy, same, different in col_results
            ]
            processed_data.sort(key=lambda r: 0 if r[-2] == "same" else 1 if r[-1] == "different" else 2)

            output_file = f"7. column {col_index + 1} disorder analysis.csv"
            with open(output_file, "w", newline="", encoding="utf-8") as outfile:
                writer = csv.writer(outfile)
                writer.writerow(dynamic_header)
                writer.writerows(processed_data)

        unmatched_rows = [row for row_idx, row in enumerate(data) if not row_matched[row_idx]]
        with open(UNMATCHED_FILE, "w", newline="", encoding="utf-8") as outfile:
            writer = csv.writer(outfile)
            writer.writerow(header)
            writer.writerows(unmatched_rows)

        same_refcodes = sorted(rc for rc, status in refcode_status.items() if status == "same")
        different_refcodes = sorted(rc for rc, status in refcode_status.items() if status == "different")

        for filepath, codes in ((SAME_REFCODE_FILE, same_refcodes), (DIFFERENT_REFCODE_FILE, different_refcodes)):
            with open(filepath, "w", newline="", encoding="utf-8") as outfile:
                writer = csv.writer(outfile)
                writer.writerow(["refcode"])
                writer.writerows([[rc] for rc in codes])

        col_range_desc = f"columns 4-{len(header)}" if len(header) > 3 else "no disorder columns"
        print("\nProcessing Complete!")
        print(f"1. Column-wise results: 7. column X disorder analysis.csv ({col_range_desc})")
        print(f"2. Unmatched rows count: {len(unmatched_rows)}, file: {UNMATCHED_FILE}")
        print(f"3. Refcodes (all same) count: {len(same_refcodes)}, file: {SAME_REFCODE_FILE}")
        print(f"4. Refcodes (any different) count: {len(different_refcodes)}, file: {DIFFERENT_REFCODE_FILE}")
        print("Note: Refcodes with both 'same' and 'different' matches are classified as 'different'.")

    except FileNotFoundError:
        print(f"Error: Input file '{INPUT_FILE}' not found. Check the file path.")
        traceback.print_exc()
    except Exception as e:
        print(f"Unexpected error during processing: {e}.")
        traceback.print_exc()


if __name__ == "__main__":
    process_file()
