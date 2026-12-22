#!/usr/bin/env python3
"""
modification_stats.py - Distribution of the modification rate of one sample.

Takes the sample's two modification files (forward and reverse) and summarises the
modified fraction over positions, each strand of a position counting once, where at
least --min-cov reads were scored. Every position weighs the same whatever its depth.

mod_mean_A, _C, _G and _T are the means by base on the strand that was read. The files give
the forward reference base, so a reverse-strand T is listed there as A.

Quantiles are read from a histogram and are exact to 0.0001; memory is constant.

Usage:
    modification_stats.py --forward <for.txt.gz> --reverse <rev.txt.gz> \
        -o <stats.json> [--min-cov 10]
"""

import os
import gzip
import json
import argparse

import numpy as np

from bam_stats import QUANTILES, histogram_quantile

BINS = 10000        # per unit of modified fraction


def parse_args():
    p = argparse.ArgumentParser(
        description="Distribution of the modification rate of one sample",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("--forward", required=True)
    p.add_argument("--reverse", required=True)
    p.add_argument("-o", "--output", required=True, help="Output JSON")
    p.add_argument("--min-cov", type=int, default=10,
                   help="Scored reads a position needs, per strand (default: 10)")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    histogram = np.zeros(BINS + 1, dtype=np.int64)
    total = dict.fromkeys("ACGTN", 0.0)     # by base on the strand read; N: any other
    count = dict.fromkeys("ACGTN", 0)
    for path, read_base in ((args.forward, dict(zip("ACGT", "ACGT"))),
                            (args.reverse, dict(zip("ACGT", "TGCA")))):
        with gzip.open(path, "rt") as fh:
            for line in fh:
                _, _, nt, cov, rate = line.split("\t", 5)[:5]
                if int(cov) < args.min_cov:
                    continue
                rate = float(rate)
                histogram[round(rate * BINS)] += 1
                base = read_base.get(nt, "N")
                total[base] += rate
                count[base] += 1

    n = sum(count.values())
    stats = {
        "mod_positions": n,
        "mod_mean": sum(total.values()) / n if n else None,
        **{f"mod_q{round(q * 100):02d}":
           histogram_quantile(histogram, q) / BINS if n else None for q in QUANTILES},
        **{f"mod_mean_{base}": total[base] / count[base] if count[base] else None
           for base in "ACGT"},
    }
    with open(args.output, "w") as out:
        json.dump(stats, out, indent=1)
    if n == 0:
        print(f"Warning: no position has {args.min_cov} scored reads. The sample may be "
              f"too shallow for its k-mer model (^mod-min-kmer-obs) or for ^min-cov.")
    print(f"Positions: {n}")
    print(f"Done: {args.output}")


if __name__ == "__main__":
    main()
