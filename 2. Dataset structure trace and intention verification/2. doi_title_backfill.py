"""doi_title_backfill.py - Backfills missing article titles in SS_info_result.xlsx via the Crossref API."""

import json
import time
import urllib.parse
import urllib.request
import pandas as pd
from tqdm import tqdm

EMAIL = "your_email@example.com"
INPUT_FILE = "SS_info_result.xlsx"
OUTPUT_FILE = "SS_info_result_with_titles.xlsx"


def get_article_title(doi, max_retries=3):
    """Query Crossref API for the article title corresponding to a DOI."""
    if not doi or pd.isna(doi) or str(doi).strip() == "" or str(doi).strip().lower() == "nan":
        return ""
    doi = str(doi).strip()
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi)}?mailto={EMAIL}"
    headers = {"User-Agent": f"Python DOI lookup (mailto:{EMAIL})"}
    for retry in range(max_retries):
        try:
            req = urllib.request.Request(url, headers=headers, method="GET")
            with urllib.request.urlopen(req, timeout=20) as f:
                res_data = json.load(f)
            msg = res_data["message"]
            if "title" in msg and len(msg["title"]) > 0:
                return msg["title"][0]
            return "Title not found"
        except Exception as e:
            if retry < max_retries - 1:
                time.sleep(1.2)
                continue
            return f"Lookup failed: {str(e)[:60]}"


def main():
    try:
        print(f"Reading file: {INPUT_FILE}")
        df = pd.read_excel(INPUT_FILE, sheet_name="Sheet1")

        for col in ("DOI", "Article Title"):
            if col not in df.columns:
                raise ValueError(f"Required column missing: {col}")

        df["Article Title"] = df["Article Title"].astype(str).replace("nan", "")
        df["DOI"] = df["DOI"].astype(str).replace("nan", "")

        print(f"Total {len(df)} records. Filling empty titles while preserving existing ones.\n")

        for idx, row in tqdm(df.iterrows(), total=len(df), desc="DOI lookup progress"):
            if str(row["Article Title"]).strip() != "":
                continue
            doi = str(row["DOI"]).strip()
            if doi == "":
                continue
            new_title = get_article_title(doi)
            df.loc[idx, "Article Title"] = new_title
            print(f"Row {idx + 1} | DOI: {doi} -> {new_title}")
            time.sleep(0.7)

        df.to_excel(OUTPUT_FILE, index=False, engine="openpyxl")
        print(f"\nFinished! Output: {OUTPUT_FILE}")

    except Exception as e:
        print(f"\nError: {e}")


if __name__ == "__main__":
    main()
