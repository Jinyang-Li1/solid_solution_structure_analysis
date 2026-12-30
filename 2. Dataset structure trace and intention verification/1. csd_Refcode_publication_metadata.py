"""csd_Refcode_publication_metadata.py - Batch-retrieves publication metadata (Year, DOI, Journal Name, Article Title) for CSD Refcodes."""

import os
import pandas as pd
from ccdc.io import EntryReader
from tqdm import tqdm

INPUT_FILE = "refcode.xlsx"
OUTPUT_FILE = "SS_info_result.xlsx"
STDERR_FILE = os.path.splitext(os.path.basename(__file__))[0] + ".stderr.txt"
FAIL_LIST_FILE = "failed_refcode_list.xlsx"


def main():
    print("Start retrieving CSD Refcode information via the official API")
    print(f"Input file: {INPUT_FILE}")
    print(f"Output file: {OUTPUT_FILE}")

    df = pd.read_excel(INPUT_FILE)
    orig_cols = df.columns.tolist()
    refcodes = df.iloc[:, 0].tolist()

    years, dois, journal_names, article_titles = [], [], [], []
    missing_refcodes = []
    fail_table = []

    print("Start processing the Refcode list:")
    with EntryReader("CSD") as csd_reader:
        for idx, refcode in tqdm(enumerate(refcodes), total=len(refcodes), desc="Progress"):
            row_num = idx + 2
            try:
                if pd.isna(refcode) or str(refcode).strip() == "":
                    years.append("")
                    dois.append("")
                    journal_names.append("")
                    article_titles.append("")
                    continue

                ref_clean = str(refcode).strip().upper()
                entry = csd_reader.entry(ref_clean)
                cit = entry.publication

                year = str(cit.year) if cit.year else ""
                doi = cit.doi if cit.doi else ""
                journal_name = (
                    cit.journal.name
                    if cit.journal is not None and hasattr(cit.journal, "name")
                    else ""
                )
                article_title = cit.title if hasattr(cit, "title") and cit.title else ""

                years.append(year)
                dois.append(doi)
                journal_names.append(journal_name)
                article_titles.append(article_title)

            except Exception as e:
                err_msg = f"Row: {row_num}, Refcode: {refcode}, Error: {e}"
                print(f"Processing failed: {err_msg}")
                missing_refcodes.append(err_msg)
                fail_table.append([row_num, refcode, str(e)])
                years.append("")
                dois.append("")
                journal_names.append("")
                article_titles.append("")

    if not (len(df) == len(years) == len(dois) == len(journal_names) == len(article_titles)):
        print("Warning: inconsistent list lengths!")

    df["Year"] = years
    df["DOI"] = dois
    df["Journal Name"] = journal_names
    df["Article Title"] = article_titles

    meta_cols = ["Year", "DOI", "Journal Name", "Article Title"]
    other_cols = [c for c in orig_cols[1:] if c not in meta_cols]
    df = df[orig_cols[:1] + meta_cols + other_cols]

    try:
        df.to_excel(OUTPUT_FILE, index=False, engine="openpyxl")
        print(f"\nFinished! Results saved to: {OUTPUT_FILE}")
    except Exception as e:
        print(f"\nFailed to write main output file! Error: {e}")

    if missing_refcodes:
        with open(STDERR_FILE, "w", encoding="utf-8") as f:
            f.write("List of unsuccessfully processed Refcodes:\n")
            for msg in missing_refcodes:
                f.write(f"{msg}\n")
        print(f"A total of {len(missing_refcodes)} entries failed. Text log: {STDERR_FILE}")
        try:
            df_fail = pd.DataFrame(fail_table, columns=["Row", "Refcode", "Error"])
            df_fail.to_excel(FAIL_LIST_FILE, index=False, engine="openpyxl")
            print(f"Summary table of failed Refcodes: {FAIL_LIST_FILE}")
        except Exception as e:
            print(f"Failed to write failure list! Error: {e}")
    else:
        print("All Refcodes processed successfully, no errors.")


if __name__ == "__main__":
    print("Current working directory:", os.getcwd())
    try:
        main()
    except Exception as e:
        print(f"\nTop-level error in main(), program terminated: {repr(e)}")
