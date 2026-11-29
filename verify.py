#!/usr/bin/env python3
"""Reproduce the CID analyses and compare the results with the packaged references."""

import argparse
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import os
from pathlib import Path
import subprocess
import sys

from PIL import Image


ROOT = Path(__file__).resolve().parent
MAIN_REFERENCE = ROOT / "main/reference"
T43_REFERENCE = ROOT / "archive/t43_python/reference"
EXPLORATORY_REFERENCE = ROOT / "exploratory/reference_results"
MISSING = {"", "NA", "NaN", "nan"}
PRIMARY_KEYS = {
    "treatment_summary": ("Construct", "Layer"),
    "sensitivity": ("Construct", "Analysis"),
    "loo": ("Construct", "Layer", "Dropped"),
    "egger": ("Layer",),
    "evalues": ("Layer",),
    "treatment_per_study": ("Construct", "Layer", "Rec_ID"),
}
ARCHIVE_ONLY = {
    "treatment_summary": {("combination_af", "adjusted, not severity-adjusted")},
}
CHECK_ONLY = {
    "sensitivity": {
        ("surgery", "Surgery, all, without R070 (time-dependent analysis)"),
        ("combination_af", "Combination, all, without CAN-01247"),
    },
}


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
    entries = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for entry in entries:
        expected, relative_path = entry.split("  ", 1)
        actual = hashlib.sha256((ROOT / relative_path).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Checksum mismatch for {relative_path}")
    print(f"Verified {len(entries)} release file checksums.", flush=True)


def check_data_links():
    catalogue = ROOT / "studies.csv"
    if catalogue.read_bytes() != (ROOT / "main/data/table1_updated.csv").read_bytes():
        raise ValueError("The study catalogue differs from Table 1.")
    _, studies = read_table(catalogue)
    _, summary = read_table(MAIN_REFERENCE / "treatment_summary.csv")
    _, prisma_rows = read_table(ROOT / "main/data/prisma_counts.csv")
    _, audit = read_table(ROOT / "dictionary/screening_audit_sources.csv")
    primary_ids = {row["Rec_ID"] for row in studies}
    summary_ids = {rec_id for row in summary for rec_id in row["Studies"].split()}
    if len(studies) != 49 or len(primary_ids) != 49 or primary_ids != summary_ids:
        raise ValueError("Table 1 and the primary summary must cover the same 49 reports.")
    counts = {row["Item"]: int(row["n"]) for row in prisma_rows}
    if (counts["review"], counts["pooled"], counts["zerocell"], counts["audit_included"]) != (270, 49, 4, 9):
        raise ValueError("PRISMA counts differ from the CID release.")
    audit_ids = {row["Rec_ID"] for row in audit}
    primary_audit = {row["Rec_ID"] for row in studies if row["Source"] == "Screening audit 2026-11"}
    if len(audit) != 9 or len(audit_ids) != 9 or len(primary_audit) != 3 or primary_ids & audit_ids != primary_audit:
        raise ValueError("Screening-audit provenance does not match Table 1.")
    print("Linked 49 Table 1 reports and nine screening-audit reports.", flush=True)


def compare_value(expected, actual, field, tolerance, context, round_archive=False):
    if expected == actual:
        return Decimal(0)
    if tolerance is not None:
        if expected in MISSING and actual in MISSING:
            return Decimal(0)
        if field == "Studies" and round_archive and Counter(expected.split()) == Counter(actual.split()):
            return Decimal(0)
        if field not in {"k", "Rec_ID", "Studies"}:
            try:
                reference = Decimal(expected)
                value = Decimal(actual)
                if reference.is_finite() and value.is_finite():
                    difference = abs(reference - value)
                    if difference <= tolerance:
                        return difference
                    if round_archive and value.quantize(reference) == reference:
                        return difference
            except InvalidOperation:
                pass
    raise ValueError(f"{context}, {field}: reference {expected!r}, reproduced {actual!r}")


def compare_tables(reference, generated, tolerance=None):
    fields, expected = read_table(reference)
    actual_fields, actual = read_table(generated)
    if fields != actual_fields or len(expected) != len(actual):
        raise ValueError(f"Column names or row counts differ for {reference.name}")
    maximum = Decimal(0)
    for line, (left, right) in enumerate(zip(expected, actual), start=2):
        for field in fields:
            difference = compare_value(left[field], right[field], field, tolerance, f"{reference.name}:{line}")
            maximum = max(maximum, difference)
    cells = len(fields) * len(expected)
    print(f"{reference.name}: {cells:,} cells match (maximum absolute difference {maximum:.3g}).", flush=True)


def keyed_rows(rows, keys):
    indexed = {tuple(row[field] for field in keys): row for row in rows}
    if len(rows) != len(indexed):
        raise ValueError(f"Duplicate analysis key using {keys}")
    return indexed


def compare_t43(outputs):
    shared = 0
    maximum = Decimal(0)
    for table, keys in PRIMARY_KEYS.items():
        old_fields, old_rows = read_table(T43_REFERENCE / f"T43_{table}.csv")
        new_fields, new_rows = read_table(outputs / f"{table}.csv")
        allowed_columns = {"Note"} if table == "sensitivity" else set()
        if set(old_fields) - set(new_fields) != allowed_columns or set(new_fields) - set(old_fields):
            raise ValueError(f"Unexpected T43 columns in {table}")
        old = keyed_rows(old_rows, keys)
        new = keyed_rows(new_rows, keys)
        if old.keys() - new.keys() != ARCHIVE_ONLY.get(table, set()) or new.keys() - old.keys() != CHECK_ONLY.get(table, set()):
            raise ValueError(f"Unexpected T43 analysis rows in {table}")
        for key in old.keys() & new.keys():
            for field in set(new_fields) - {"PI_lo", "PI_hi"}:
                difference = compare_value(
                    old[key][field], new[key][field], field, Decimal("0.001"),
                    f"T43 {table} {key}", round_archive=True,
                )
                maximum = max(maximum, difference)
            if table != "treatment_per_study":
                shared += 1
        print(f"T43 {table}.csv: {len(old.keys() & new.keys())} shared rows match.", flush=True)
    # Summary membership and the shared dropped-report keys establish the LOO study sets.
    print(f"T43 numerical bridge: {shared} shared analyses, maximum non-PI difference {maximum:.6g}.", flush=True)


def check_figures(directory, prefix):
    for extension in ("png", "tiff", "pdf"):
        paths = list(directory.glob(f"{prefix}_*.{extension}"))
        if len(paths) != 1:
            raise ValueError(f"Expected one {prefix} {extension.upper()} figure in {directory}")
        path = paths[0]
        if extension == "pdf":
            data = path.read_bytes()
            if not data.startswith(b"%PDF-") or not data.rstrip().endswith(b"%%EOF"):
                raise ValueError(f"Invalid PDF: {path}")
        else:
            with Image.open(path) as image:
                image.load()
        print(f"Generated {path.name}.", flush=True)


def reproduce(output):
    main_output = output / "main"
    s1_output = output / "exploratory"
    plot_config = output / "matplotlib"
    environment = dict(os.environ, MUCOR_MAIN_OUTPUT=str(main_output), MPLCONFIGDIR=str(plot_config))

    def run(*command):
        subprocess.run(command, cwd=ROOT, env=environment, check=True)

    run("Rscript", "main/main.R", "final")
    for table in PRIMARY_KEYS:
        name = f"{table}.csv"
        compare_tables(MAIN_REFERENCE / name, main_output / "out_final" / name, Decimal("0.0001"))
    run("Rscript", "main/main.R", "check")
    compare_t43(main_output / "out_check")
    run("Rscript", "exploratory/s1.R", str(s1_output))
    name = "S1_update_results.csv"
    compare_tables(EXPLORATORY_REFERENCE / name, s1_output / name)
    run(sys.executable, "-B", "main/prisma.py")
    run(sys.executable, "-B", "main/forest.py")
    run(sys.executable, "-B", "exploratory/figS1.py", str(s1_output))
    for prefix in ("Figure1", "Figure2", "Figure3"):
        check_figures(main_output / "fig", prefix)
    check_figures(s1_output / "fig", "FigureS1")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "reproduced", help="Empty directory for generated outputs.")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    try:
        if output.exists() and (not output.is_dir() or any(output.iterdir())):
            raise ValueError(f"Output directory must be empty: {output}")
        check_manifest()
        check_data_links()
        output.mkdir(parents=True, exist_ok=True)
        reproduce(output)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Verification failed: {error}\n")
    print("CID release verification passed.", flush=True)


if __name__ == "__main__":
    main()
