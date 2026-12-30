"""smiles_Refcode_matcher.py - Matches SMILES to CSD refcodes, grouping SMILES in pairs and classifying matches."""

import itertools
import logging
import os
import time
import pandas as pd
from tqdm import tqdm


def setup_logger(log_file):
    """Configure file/console logger with timestamp."""
    logger = logging.getLogger("smiles_refcode_matcher")
    logger.setLevel(logging.INFO)

    if not logger.handlers:
        formatter = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")
        for handler in (logging.FileHandler(log_file, encoding="utf-8"), logging.StreamHandler()):
            handler.setFormatter(formatter)
            logger.addHandler(handler)

    return logger


def _resolve_column(columns, candidates):
    """Return the first matching column name from candidates, or None."""
    for name in candidates:
        if name in columns:
            return name
    return None


def extract_base_refcode(filename, fallback_refcode=None):
    """Extract base Refcode stem from a component filename (stripping .sdf/.sdf.gz and A/B/C suffixes)."""
    if pd.notna(filename) and str(filename).strip():
        name = str(filename).strip()
        stem = name[:-7] if name.lower().endswith(".sdf.gz") else os.path.splitext(name)[0]
        for suffix in (" A", " B", " C", "_A", "_B", "_C"):
            if stem.endswith(suffix):
                return stem[: -len(suffix)]
        return stem
    return str(fallback_refcode).strip() if pd.notna(fallback_refcode) else ""


def read_sdf_success(sdf_path, logger):
    """Read SDF success data and group component SMILES by base Refcode (falling back to pairs)."""
    try:
        df = pd.read_csv(sdf_path, encoding="utf-8")
        smiles_col = _resolve_column(df.columns, ("Standardized_SMILES", "standardized_smiles"))
        if not smiles_col:
            raise ValueError("Missing 'Standardized_SMILES' (or 'standardized_smiles') column")

        has_filename = "filename" in df.columns
        refcode_col = _resolve_column(df.columns, ("refcode", "Refcode"))

        groups = []
        if has_filename or refcode_col:
            grouped_by_refcode = {}
            for _, row in tqdm(df.iterrows(), total=len(df), desc="Grouping SMILES", unit="line"):
                fname = row["filename"] if has_filename else "unknown_file"
                fallback_rc = row[refcode_col] if refcode_col else ""
                base_rc = extract_base_refcode(fname if has_filename else None, fallback_rc)
                grouped_by_refcode.setdefault(base_rc, []).append((row[smiles_col], fname))

            group_id = 1
            for items in grouped_by_refcode.values():
                if len(items) == 1:
                    s1, f1 = items[0]
                    groups.append({
                        "group_id": group_id,
                        "smiles1": s1,
                        "filename1": f1,
                        "smiles2": None,
                        "filename2": None,
                    })
                    group_id += 1
                else:
                    for (s1, f1), (s2, f2) in itertools.combinations(items, 2):
                        groups.append({
                            "group_id": group_id,
                            "smiles1": s1,
                            "filename1": f1,
                            "smiles2": s2,
                            "filename2": f2,
                        })
                        group_id += 1
        else:
            with tqdm(total=len(df), desc="Grouping SMILES", unit="line") as pbar:
                for i in range(0, len(df), 2):
                    has_second = (i + 1) < len(df)
                    groups.append({
                        "group_id": i // 2 + 1,
                        "smiles1": df.iloc[i][smiles_col],
                        "filename1": "unknown_file_1",
                        "smiles2": df.iloc[i + 1][smiles_col] if has_second else None,
                        "filename2": "unknown_file_2" if has_second else None,
                    })
                    pbar.update(2 if has_second else 1)

        logger.info(f"Read {sdf_path} | Total groups: {len(groups)}")
        return groups
    except Exception as e:
        logger.error(f"Read SDF failed: {e}")
        return []


def build_smiles_to_refcode(csd_path, logger):
    """Build SMILES -> unique refcodes mapping."""
    try:
        df = pd.read_csv(csd_path, encoding="utf-8")
        smiles_col = _resolve_column(df.columns, ("Standardized_SMILES", "standardized_smiles"))
        refcode_col = _resolve_column(df.columns, ("refcode", "Refcode"))
        if not smiles_col or not refcode_col:
            missing = []
            if not smiles_col:
                missing.append("Standardized_SMILES/standardized_smiles")
            if not refcode_col:
                missing.append("refcode")
            raise ValueError(f"Missing columns: {missing}")

        smiles_map = {}
        for _, row in tqdm(df.iterrows(), total=len(df), desc="Building SMILES-refcode map", unit="entry"):
            raw_smiles = row[smiles_col]
            refcode = row[refcode_col]
            if pd.notna(raw_smiles) and pd.notna(refcode):
                smiles = str(raw_smiles).strip()
                if smiles:
                    ref_list = smiles_map.setdefault(smiles, [])
                    if refcode not in ref_list:
                        ref_list.append(refcode)

        logger.info(f"Map built | Unique SMILES: {len(smiles_map)}")
        return smiles_map
    except Exception as e:
        logger.error(f"Build map failed: {e}")
        return {}


def split_complex_smiles(smiles):
    """Split SMILES by '.' into components."""
    if pd.notna(smiles) and "." in str(smiles):
        return [s.strip() for s in str(smiles).split(".")]
    return [str(smiles).strip()] if pd.notna(smiles) else []


def match_smiles_components(smiles, smiles_map):
    """Match SMILES components against smiles_map and return (joined_ids, count)."""
    if pd.isna(smiles):
        return None, 0
    ids = []
    for comp in split_complex_smiles(smiles):
        if comp in smiles_map:
            ids.extend(smiles_map[comp])
    unique_ids = list(set(ids))
    if unique_ids:
        return ", ".join(unique_ids), len(unique_ids)
    return None, 0


def main():
    sdf_path = "5. smiles-success_preprocessed.csv"
    csd_path = "1.CSD_ALL_11_preprocessed.csv"
    output_matched = "6. smiles_refcode_matched.csv"
    output_unmatched = "6. smiles_refcode_unmatched.csv"
    log_file = "6. smiles_refcode_matching.log"

    logger = setup_logger(log_file)
    logger.info("=== Starting SMILES-refcode Matching ===")
    start = time.time()

    logger.info("Step 1/3: Reading SMILES data")
    groups = read_sdf_success(sdf_path, logger)
    if not groups:
        logger.error("No valid groups; exiting")
        return

    logger.info("Step 2/3: Building mapping")
    smiles_map = build_smiles_to_refcode(csd_path, logger)
    if not smiles_map:
        logger.error("No valid map; exiting")
        return

    logger.info("Step 3/3: Matching SMILES")
    matched, unmatched = [], []

    with tqdm(
        total=len(groups),
        desc="Matching",
        unit="group",
        bar_format="{l_bar}{bar}| {n_fmt}/{total_fmt} groups ({percentage:.1f}%) | ETA: {remaining_s:.1f}s",
    ) as pbar:
        for group in groups:
            id1_str, id1_count = match_smiles_components(group["smiles1"], smiles_map)
            id2_str, id2_count = match_smiles_components(group["smiles2"], smiles_map)

            res = {
                "group_id": group["group_id"],
                "filename1": group["filename1"],
                "smiles1": group["smiles1"],
                "identifier1": id1_str,
                "identifier1_count": id1_count,
                "filename2": group["filename2"],
                "smiles2": group["smiles2"],
                "identifier2": id2_str,
                "identifier2_count": id2_count,
                "match_status": None,
                "notes": None,
            }

            if id1_count > 0 and id2_count > 0:
                res["match_status"] = "fully_matched"
                matched.append(res)
            elif id1_count > 0 or id2_count > 0:
                res["match_status"] = "partially_matched"
                res["notes"] = f"1st molecule: {id1_count} matches; 2nd molecule: {id2_count} matches"
                unmatched.append(res)
            else:
                res["match_status"] = "no_match"
                unmatched.append(res)

            pbar.update(1)

    logger.info("Step 4/4: Saving results")
    try:
        if matched:
            pd.DataFrame(matched).to_csv(output_matched, index=False)
            logger.info(f"Fully matched: {len(matched)} groups -> {output_matched}")
        if unmatched:
            pd.DataFrame(unmatched).to_csv(output_unmatched, index=False)
            logger.info(f"Unmatched: {len(unmatched)} groups -> {output_unmatched}")
    except Exception as e:
        logger.error(f"Save failed: {e}")

    total = len(groups)
    ref1_total = sum(r["identifier1_count"] for r in matched + unmatched)
    ref2_total = sum(r["identifier2_count"] for r in matched + unmatched)
    logger.info("=== Process Complete ===")
    logger.info(f"Total groups: {total} | Fully matched: {len(matched)} | Unmatched: {len(unmatched)}")
    logger.info(f"Refcodes matched: 1st={ref1_total}, 2nd={ref2_total} | Time: {time.time() - start:.2f}s")


if __name__ == "__main__":
    main()
