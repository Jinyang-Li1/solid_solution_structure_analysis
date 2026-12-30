"""crystal_packing_similarity.py - Computes 15-molecule CSD crystal packing similarity for matched Refcode pairs."""

from collections import defaultdict
import csv
import ccdc.crystal
import ccdc.io
import pandas as pd


class RealTimeReporter:
    """Write detailed results including unit-cell parameters in real time."""

    def __init__(self, detailed_file_path):
        self.detailed_file = detailed_file_path
        self.success_pairs = defaultdict(bool)
        self._init_detailed_file()

    def _init_detailed_file(self):
        """Initialize detailed CSV file and write header."""
        with open(self.detailed_file, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow([
                "group_id", "filename1", "filename2",
                "refcode1", "refcode2",
                "spacegroup1", "a1", "b1", "c1", "alpha1", "beta1", "gamma1",
                "spacegroup2", "a2", "b2", "c2", "alpha2", "beta2", "gamma2",
                "Matched molecules", "RMSD", "Status", "Remarks (failure reason)",
            ])

    def _get_cell_params(self, entry):
        """Extract unit-cell parameters from a single entry as a tuple."""
        try:
            crystal = entry.crystal
            spacegroup = crystal.spacegroup_number_and_setting[0]
            return (
                spacegroup,
                round(crystal.cell_lengths.a, 4),
                round(crystal.cell_lengths.b, 4),
                round(crystal.cell_lengths.c, 4),
                round(crystal.cell_angles.alpha, 2),
                round(crystal.cell_angles.beta, 2),
                round(crystal.cell_angles.gamma, 2),
            )
        except Exception:
            return ("Failed to retrieve", "", "", "", "", "", "")

    def _append_row(self, group_id, filename1, filename2, r1, r2, cell1, cell2, nmatch, rmsd, status, reason):
        with open(self.detailed_file, "a", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow([
                group_id, filename1, filename2,
                r1, r2,
                *cell1,
                *cell2,
                nmatch, rmsd, status, reason,
            ])
            f.flush()

    def add_success(self, group_id, filename1, filename2, entry1, entry2, r1, r2, nmatch, rmsd):
        """Write result for successful comparison (including unit-cell parameters)."""
        cell1 = self._get_cell_params(entry1)
        cell2 = self._get_cell_params(entry2)
        status = "Isomorphic (15/15)" if nmatch == 15 else f"Non-isomorphic ({nmatch}/15)"
        if nmatch == 15:
            self.success_pairs[group_id] = True
        self._append_row(group_id, filename1, filename2, r1, r2, cell1, cell2, nmatch, round(rmsd, 4), status, "")

    def add_failure(self, group_id, filename1, filename2, r1, r2, reason, entry1=None, entry2=None):
        """Write result for failed comparison; extract cell parameters if available."""
        empty_cell = ("", "", "", "", "", "", "")
        cell1 = self._get_cell_params(entry1) if entry1 else empty_cell
        cell2 = self._get_cell_params(entry2) if entry2 else empty_cell
        self._append_row(group_id, filename1, filename2, r1, r2, cell1, cell2, "", "", "Failed", reason)

    def get_summary(self, all_group_info):
        """Generate group-level summary including identifier1 and identifier2."""
        summary = []
        for group_id in sorted(all_group_info.keys()):
            filename1, identifier1, filename2, identifier2 = all_group_info[group_id]
            is_iso = "Yes" if self.success_pairs.get(group_id, False) else "No"
            summary.append((group_id, filename1, identifier1, filename2, identifier2, is_iso))
        return summary


class PairAnalysis:
    def __init__(self, pairs_with_meta, reporter):
        self.pairs_with_meta = pairs_with_meta
        self.reporter = reporter
        if not self.pairs_with_meta:
            raise ValueError("No refcode pairs found for comparison")

        self.ps = ccdc.crystal.PackingSimilarity()
        self.ps.settings.ignore_hydrogen_positions = True
        self.ps.settings.ignore_hydrogen_counts = False
        self.ps.settings.ignore_bond_types = False
        self.ps.settings.ignore_bond_counts = True
        self.ps.settings.match_entire_packing_shell = False
        self.ps.settings.allow_molecular_differences = True
        self.ps.settings.ignore_smallest_components = True
        self.ps.settings.packing_shell_size = 15
        self.ps.settings.timeout_ms = 20000

    def similarity(self, ref_crystal, query_crystal):
        try:
            result = self.ps.compare(ref_crystal, query_crystal)
            return (result.nmatched_molecules, result.rmsd) if result else (None, "Comparison timed out")
        except Exception as e:
            return (None, f"Calculation error: {e}")

    def run(self):
        total_pairs = len(self.pairs_with_meta)
        with ccdc.io.EntryReader("CSD") as reader:
            for idx, (group_id, filename1, filename2, r1, r2) in enumerate(self.pairs_with_meta):
                progress = (idx + 1) / total_pairs * 100
                print(
                    f"[Progress: {progress:.1f}%] Processing pair {idx + 1}/{total_pairs}: "
                    f"group_id={group_id}, {r1} vs {r2}",
                    end="\r",
                )

                entry1 = None
                entry2 = None
                try:
                    entry1 = reader.entry(r1)
                    entry2 = reader.entry(r2)

                    nmatch, rmsd_or_reason = self.similarity(entry1.crystal, entry2.crystal)
                    if nmatch is None:
                        self.reporter.add_failure(
                            group_id, filename1, filename2, r1, r2,
                            reason=rmsd_or_reason, entry1=entry1, entry2=entry2,
                        )
                    else:
                        self.reporter.add_success(
                            group_id, filename1, filename2, entry1, entry2,
                            r1, r2, nmatch, rmsd_or_reason,
                        )
                except Exception as e:
                    self.reporter.add_failure(
                        group_id, filename1, filename2, r1, r2,
                        reason=f"Refcode processing failed: {e}",
                        entry1=entry1, entry2=entry2,
                    )
        print()


def main():
    input_csv = "6. smiles_refcode_matched.csv"
    detailed_file = "detailed_pair_results_with_cell_params.csv"
    summary_file = "filename_isomorphism_summary.csv"

    print("Reading input CSV and organizing data...")
    df = None
    try:
        for encoding in ("utf-8", "utf-8-sig", "gbk", "latin-1", "utf-16"):
            try:
                df = pd.read_csv(input_csv, encoding=encoding)
                print(f"CSV successfully read with encoding: {encoding}")
                break
            except UnicodeDecodeError:
                continue
        if df is None:
            raise ValueError("All encoding attempts failed")
    except Exception as e:
        print(f"Error reading CSV: {e}")
        return

    group_id_col = 0
    filename1_col = 1
    identifier1_col = 3
    filename2_col = 5
    identifier2_col = 7

    pairs_with_meta = []
    all_group_info = {}

    for _, row in df.iterrows():
        group_id = row.iloc[group_id_col]
        filename1 = row.iloc[filename1_col]
        identifier1 = row.iloc[identifier1_col]
        filename2 = row.iloc[filename2_col]
        identifier2 = row.iloc[identifier2_col]

        all_group_info[group_id] = (filename1, identifier1, filename2, identifier2)

        r1_list = [r.strip() for r in str(identifier1).split(",") if r.strip()]
        r2_list = [r.strip() for r in str(identifier2).split(",") if r.strip()]

        for r1 in r1_list:
            for r2 in r2_list:
                pairs_with_meta.append((group_id, filename1, filename2, r1, r2))

    print(f"Generated {len(pairs_with_meta)} refcode pairs, covering {len(all_group_info)} groups")

    print("\nStarting comparison (real-time writing of unit-cell parameters)...")
    reporter = RealTimeReporter(detailed_file_path=detailed_file)
    analysis = PairAnalysis(pairs_with_meta=pairs_with_meta, reporter=reporter)

    try:
        analysis.run()
    except Exception as e:
        print(f"\nComparison interrupted: {e}")
        return

    print("\nComparison finished, generating final summary...")
    summary = reporter.get_summary(all_group_info)
    with open(summary_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["group_id", "filename1", "identifier1", "filename2", "identifier2", "Isomorphic"])
        writer.writerows(summary)

    print("\nOutput files:")
    print(f"   - Detailed results (with cell parameters): {detailed_file}")
    print(f"   - Final summary (with identifiers): {summary_file}")


if __name__ == "__main__":
    main()
