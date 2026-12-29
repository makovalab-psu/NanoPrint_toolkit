#!/usr/bin/env python3
"""
mapping_stats_table.py - One CSV row per sample, from per-sample JSON files.

Usage:
    mapping_stats_table.py -s <samples.json> -o <mapping_stats_table.csv>

samples.json is a list with one entry per row:
    {"columns": {"sample": "x", ...}, "stats": [["", "bam_stats.json"],
                                                 ["_uncalled4", "modification.json"]]}
'columns' is written as it is; each stats file adds its entries, with the suffix on the
column name. Missing values are written as NA.
"""

import csv
import json
import argparse


def parse_args():
    p = argparse.ArgumentParser(
        description="One CSV row per sample, from per-sample JSON files",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("-s", "--samples", required=True, help="Row description (JSON)")
    p.add_argument("-o", "--output", required=True, help="Output CSV")
    return p.parse_args()


def show(value):
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.6g}"
    return value


def main():
    args = parse_args()
    with open(args.samples) as fh:
        samples = json.load(fh)

    rows = []
    for sample in samples:
        row = dict(sample["columns"])
        for suffix, path in sample["stats"]:
            with open(path) as fh:
                row.update({name + suffix: v for name, v in json.load(fh).items()})
        rows.append({name: show(v) for name, v in row.items()})

    columns = list(dict.fromkeys(name for row in rows for name in row))
    with open(args.output, "w", newline="") as out:
        writer = csv.DictWriter(out, columns, restval="NA", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Samples: {len(rows)}, columns: {len(columns)}")


if __name__ == "__main__":
    main()
