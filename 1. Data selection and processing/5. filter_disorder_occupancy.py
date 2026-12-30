"""filter_disorder_occupancy.py - Filters disordered crystal structures based on the presence of occupancy information in the disorder details column."""

import csv
import re
from tqdm import tqdm

INPUT_FILE = "4. crystal_structures_disorder_details.csv"
OUTPUT_FILE_WITH_RATIO = "5. crystal_structures_disorder_with_occupancy.csv"
OUTPUT_FILE_WITHOUT_RATIO = "5. crystal_structures_disorder_without_occupancy.csv"

NUM_PATTERN = re.compile(r"(?<![A-Za-z0-9.])\d+\.\d+(?![A-Za-z0-9.])")
RATIO_PATTERN = re.compile(r"\d+:\d+")
FRACTION_PATTERN = re.compile(r"\d+/\d+")
LEADING_DOT_PATTERN = re.compile(r"(?<!\d)\.\d+")

PERCENT_TERMS = ("per cent", "percent")
EQUAL_TERMS = (
    "equal",
    "half-occupancy",
    "half occupancy",
    "half site occupancy",
    "half-occupied",
    "half occupancies",
    "major occupancy",
    "ratio",
)


def is_valid_number(num_str):
    """Return True if num_str parses as a strict fractional occupancy in (0, 1)."""
    try:
        num = float(num_str)
        return 0 < num < 1
    except ValueError:
        return False


def filter_rows():
    """Split entries into two CSV files based on presence of occupancy expressions."""
    with open(INPUT_FILE, "r", encoding="utf-8", newline="") as infile:
        reader = csv.reader(infile)
        headers = next(reader)
        rows = list(reader)

    with open(OUTPUT_FILE_WITH_RATIO, "w", newline="", encoding="utf-8") as outfile_with_ratio, \
         open(OUTPUT_FILE_WITHOUT_RATIO, "w", newline="", encoding="utf-8") as outfile_without_ratio:
        writer_with_ratio = csv.writer(outfile_with_ratio)
        writer_without_ratio = csv.writer(outfile_without_ratio)

        writer_with_ratio.writerow(headers)
        writer_without_ratio.writerow(headers)

        for row in tqdm(rows, desc="Filtering data", unit="row"):
            if len(row) >= 4:
                fourth_column = row[3]
                lower_text = fourth_column.lower()

                has_valid_num = any(is_valid_number(num) for num in NUM_PATTERN.findall(fourth_column))
                has_percentage = "%" in fourth_column
                has_percent_terms = any(term in lower_text for term in PERCENT_TERMS)
                has_equal_terms = any(term in lower_text for term in EQUAL_TERMS)
                has_number_colon_number = RATIO_PATTERN.search(fourth_column)
                has_number_slash_number = FRACTION_PATTERN.search(fourth_column)
                has_dot_without_leading_digit = LEADING_DOT_PATTERN.search(fourth_column)

                if (
                    has_valid_num
                    or has_percentage
                    or has_percent_terms
                    or has_equal_terms
                    or has_number_colon_number
                    or has_number_slash_number
                    or has_dot_without_leading_digit
                ):
                    writer_with_ratio.writerow(row)
                else:
                    writer_without_ratio.writerow(row)


if __name__ == "__main__":
    filter_rows()
