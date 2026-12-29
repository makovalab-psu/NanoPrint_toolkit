#!/usr/bin/env python3
"""
reactivity.py - Reactivity: treated minus control, per position, for any error type.

Reads two per-base files (basecall error, DTW error, current or modification rate; all
share columns 1-4: chromosome, position, nucleotide, coverage) and subtracts the value
column. Whole-genome files are merged in one streaming pass, so memory is constant.
Both inputs must be in the contig order of the genome index, which they are: they are
written in BAM order, and CONFIG.sh checks that against the FASTA.

Output (tab-delimited, gzipped, no header):
    1. Chromosome
    2. Position (1-based)
    3. Nucleotide
    4. Reactivity (treated - control), or a marker for a position only one file has:
         999999   missing in the control
        -999999   missing in the treated sample

A position in both files with less than --min-cov reads in either is left out. Coverage
is per strand.

Usage:
    reactivity.py -t <treated.txt.gz> -c <control.txt.gz> -g <genome.fa.fai> \
        -o <output.txt.gz> [-f 5] [--min-cov 10]
"""

import os
import sys
import gzip
import argparse

MISSING_IN_CONTROL = 999999
MISSING_IN_TREATED = -999999


def parse_args():
    p = argparse.ArgumentParser(
        description="Treated minus control, per position",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("-t", "--treated", required=True)
    p.add_argument("-c", "--control", required=True)
    p.add_argument("-g", "--fai", required=True, help="Genome index (.fai): contig order")
    p.add_argument("-o", "--output", required=True)
    p.add_argument("-f", "--field", type=int, default=5,
                   help="Column to subtract, 1-based (default: 5; DTW reactivity uses "
                        "10, the mean squared deviation)")
    p.add_argument("--min-cov", type=int, default=10,
                   help="Minimum reads in BOTH samples (default: 10)")
    return p.parse_args()


def rows(path, rank):
    """Yield ((contig rank, position), fields), checking the file is in that order."""
    last = None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] not in rank:
                sys.exit(f"Error: contig {f[0]} in {path} is not in the genome index.")
            key = (rank[f[0]], int(f[1]))
            if last is not None and key <= last:
                sys.exit(f"Error: {path} is not sorted by contig and position at "
                         f"{f[0]}:{f[1]}; the merge would silently skip rows.")
            last = key
            yield key, f


def main():
    args = parse_args()
    value = args.field - 1
    with open(args.fai) as fh:
        rank = {line.split("\t", 1)[0]: i for i, line in enumerate(fh)}
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    end = ((len(rank), 0), None)            # sorts after every real position
    treated = rows(args.treated, rank)
    control = rows(args.control, rank)
    t, c = next(treated, end), next(control, end)
    n = {"both": 0, "low": 0, "no control": 0, "no treated": 0}
    with gzip.open(args.output, "wt", compresslevel=6) as out:
        while t is not end or c is not end:
            if t[0] < c[0]:
                f = t[1]
                out.write(f"{f[0]}\t{f[1]}\t{f[2]}\t{MISSING_IN_CONTROL}\n")
                n["no control"] += 1
                t = next(treated, end)
            elif c[0] < t[0]:
                f = c[1]
                out.write(f"{f[0]}\t{f[1]}\t{f[2]}\t{MISSING_IN_TREATED}\n")
                n["no treated"] += 1
                c = next(control, end)
            else:
                ft, fc = t[1], c[1]
                if int(ft[3]) >= args.min_cov and int(fc[3]) >= args.min_cov:
                    diff = round(float(ft[value]) - float(fc[value]), 6) + 0.0  # no "-0"
                    out.write(f"{ft[0]}\t{ft[1]}\t{ft[2]}\t{diff:.6f}\n")
                    n["both"] += 1
                else:
                    n["low"] += 1
                t, c = next(treated, end), next(control, end)

    print(f"Positions with a reactivity:         {n['both']}")
    print(f"Left out, under {args.min_cov} reads:         {n['low']}")
    print(f"Missing in control / treated:        {n['no control']} / {n['no treated']}")
    if n["both"] == 0:
        print(f"Warning: no position has {args.min_cov} reads in both samples on this strand.")


if __name__ == "__main__":
    main()
