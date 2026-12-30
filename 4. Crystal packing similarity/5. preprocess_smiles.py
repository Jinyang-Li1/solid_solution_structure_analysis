"""preprocess_smiles.py - Preprocesses SDF-to-SMILES success CSV files to align with the reference CSD SMILES table."""

import argparse
import os
import pandas as pd


def preprocess_sdf_success(sdf_success_path):
    """Read and clean the standardized_smiles column from an SDF-to-SMILES CSV file."""
    df = pd.read_csv(sdf_success_path)

    if "standardized_smiles" not in df.columns:
        raise ValueError("Input file missing required 'standardized_smiles' column")

    df["standardized_smiles"] = df["standardized_smiles"].str.replace('"', "", regex=False).str.strip()
    return df


def main():
    parser = argparse.ArgumentParser(description="Preprocess SDF-to-SMILES CSV to match the reference CSD SMILES table format")
    parser.add_argument(
        "--input",
        default=os.path.join("4. sdf_to_smiles_output", "success.csv"),
        help="Path to input success.csv file",
    )
    parser.add_argument(
        "--output",
        default="5. smiles-success_preprocessed.csv",
        help="Path to save preprocessed CSV file",
    )

    args = parser.parse_args()

    try:
        preprocessed_df = preprocess_sdf_success(args.input)
        preprocessed_df.to_csv(args.output, index=False)
        print(f"Preprocessed file saved to {args.output}")
    except Exception as e:
        print(f"Preprocessing failed: {e}")


if __name__ == "__main__":
    main()
