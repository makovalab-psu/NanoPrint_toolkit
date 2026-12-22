#!/usr/bin/env python3
"""
report_sample.py - Values of one error or reactivity file pair at a fixed random set of
positions, for the report's distributions and correlations.

The same positions are drawn for every file of a genome, so any two outputs can be
compared position by position. A genome smaller than -n is taken whole.

Output (.npz): value and base, one entry per sampled (position, strand), forward strand
first. value is NaN where the file has none (or fewer than --min-cov reads). base is
0-3 for A, C, G, T on the strand the reads are from, 4 if unknown.

Usage:
    report_sample.py --forward <for.txt.gz> --reverse <rev.txt.gz> -g <genome.fa.fai> \
        -f 5 --min-cov 10 -o <out.npz>          (error files)
    report_sample.py ... -f 4 -o <out.npz>      (reactivity files, which have no coverage)
"""

import argparse
import gzip
import os

import numpy as np

from features import read_fai

MISSING = (999999.0, -999999.0)         # reactivity.py: position absent from one sample


def parse_args():
    p = argparse.ArgumentParser(
        description="Values at a fixed random set of positions",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("--forward", required=True)
    p.add_argument("--reverse", required=True)
    p.add_argument("-g", "--fai", required=True)
    p.add_argument("-f", "--field", type=int, required=True, help="Value column, 1-based")
    p.add_argument("--min-cov", type=int, help="Least coverage (column 4) to use a value")
    p.add_argument("-n", "--positions", type=int, default=100000,
                   help="Positions sampled per strand (default: 100000)")
    p.add_argument("-o", "--output", required=True)
    return p.parse_args()


def sampled_positions(contigs, n):
    """{contig: sorted 1-based positions}, and {contig: index of its first one}."""
    total = sum(contigs.values())
    if total <= n:
        chosen = np.arange(total)
    else:
        chosen = np.unique(np.random.default_rng(1).integers(0, total, n))
    positions, first, start = {}, {}, 0
    for contig, length in contigs.items():
        low, high = np.searchsorted(chosen, [start, start + length])
        positions[contig] = (chosen[low:high] - start + 1).tolist()
        first[contig] = int(low)
        start += length
    return positions, first, chosen.size


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    positions, first, n = sampled_positions(read_fai(args.fai), args.positions)
    value = np.full((2, n), np.nan)
    base = np.full((2, n), 4, dtype=np.int8)
    for strand, (path, bases) in enumerate(((args.forward, "ACGT"), (args.reverse, "TGCA"))):
        contig, wanted, at = None, [], 0
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] != contig:
                    contig, wanted, at = f[0], positions[f[0]], 0
                if at == len(wanted):
                    continue
                pos = int(f[1])
                while at < len(wanted) and wanted[at] < pos:
                    at += 1
                if at == len(wanted) or wanted[at] != pos:
                    continue
                if args.min_cov is None or int(f[3]) >= args.min_cov:
                    x = float(f[args.field - 1])
                    if x not in MISSING:
                        value[strand, first[contig] + at] = x
                        base[strand, first[contig] + at] = bases.find(f[2]) % 5
    np.savez_compressed(args.output, value=value.ravel().astype(np.float32),
                        base=base.ravel())
    print(f"Sampled: {2 * n}, with a value: {int(np.isfinite(value).sum())}")


if __name__ == "__main__":
    main()
