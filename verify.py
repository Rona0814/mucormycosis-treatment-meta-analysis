#!/usr/bin/env python3
"""Verify the release files and compare regenerated analysis tables."""

import argparse
from collections import Counter
import csv
import hashlib
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MISSING = {"", "NA", "NaN", "nan"}


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames
        rows = list(reader)
    if not fields or len(fields) != len(set(fields)):
        raise ValueError(f"Invalid CSV header in {path}")
    if any(None in row or any(value is None for value in row.values()) for row in rows):
        raise ValueError(f"Wrong number of columns in {path}")
    return fields, rows


def check_manifest():
    manifest = ROOT / "SHA256SUMS.txt"
    entries = manifest.read_text(encoding="utf-8").splitlines()
    for entry in entries:
        expected, relative_path = entry.split("  ", 1)
        actual = hashlib.sha256((ROOT / relative_path).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Checksum mismatch for {relative_path}")
    print(f"Verified {len(entries)} archived file checksums.")


def check_data_links():
    _, catalogue = read_table(ROOT / "studies.csv")
    _, primary = read_table(ROOT / "main/reference/T43_table1.csv")
    _, exploratory = read_table(ROOT / "exploratory/data/analysis_rows.csv")
    catalogue_ids = {row["Rec_ID"] for row in catalogue}
    primary_ids = {row["Rec_ID"] for row in primary}
    catalogue_primary_ids = {row["Rec_ID"] for row in catalogue if row["In_primary_quantitative"] == "Yes"}
    extraction_counts = Counter(row["Rec_ID"] for row in exploratory)
    if len(catalogue) != 261 or len(catalogue_ids) != len(catalogue):
        raise ValueError("Expected 261 distinct reports in the catalogue")
    if len(primary) != 46 or len(primary_ids) != 46 or primary_ids != catalogue_primary_ids:
        raise ValueError("The 46 primary reports do not match the catalogue")
    if not set(extraction_counts).issubset(catalogue_ids) or len(exploratory) != 1579:
        raise ValueError("The 1,579 extraction rows do not match the catalogue")
    for row in catalogue:
        if int(row["Extraction_row_count"]) != extraction_counts[row["Rec_ID"]]:
            raise ValueError(f"Extraction count differs for {row['Rec_ID']}")
    print(f"Linked 261 reports, 46 primary quantitative reports, and 1,579 extraction rows across {len(extraction_counts)} reports.")


def same_value(archived, actual):
    if archived == actual:
        return True
    if archived in MISSING and actual in MISSING:
        return True
    try:
        return math.isclose(float(archived), float(actual), rel_tol=1e-8, abs_tol=1e-10)
    except ValueError:
        return False


def compare_tables(reference_dir, output_dir):
    tables = sorted(reference_dir.glob("*.csv"))
    for path in tables:
        expected_fields, expected_rows = read_table(path)
        actual_fields, actual_rows = read_table(output_dir / path.name)
        if expected_fields != actual_fields or len(expected_rows) != len(actual_rows):
            raise ValueError(f"Column names or row counts differ for {path.name}")
        for line, (expected, actual) in enumerate(zip(expected_rows, actual_rows), start=2):
            for field in expected_fields:
                if not same_value(expected[field], actual[field]):
                    raise ValueError(
                        f"{path.name}, row {line}, field {field}: "
                        f"archive {expected[field]!r}, regenerated {actual[field]!r}"
                    )
    print(f"Compared {len(tables)} CSV tables in {output_dir} with the archive.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--main", type=Path, help="Path to regenerated primary outputs")
    parser.add_argument("--exploratory", type=Path, help="Path to regenerated R outputs")
    args = parser.parse_args()
    try:
        check_manifest()
        check_data_links()
        if args.main:
            compare_tables(ROOT / "main/reference", args.main)
        if args.exploratory:
            compare_tables(ROOT / "exploratory/reference_results", args.exploratory)
    except (OSError, ValueError) as error:
        parser.exit(1, f"Verification failed: {error}\n")


if __name__ == "__main__":
    main()
