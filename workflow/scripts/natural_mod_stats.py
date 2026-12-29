#!/usr/bin/env python3
"""
natural_mod_stats.py - Summary of a modkit bedMethyl file, per modification.

Counts sites with at least --min-cov confident calls. 'histogram' has the number of
sites by fraction modified, in 20 equal bins from 0 to 1.

Usage:
    natural_mod_stats.py -i <pileup.bed.gz> -o <stats.json> [--min-cov 10]
"""

import argparse
import gzip
import json
import os


def main():
    p = argparse.ArgumentParser(description="Summary of a modkit bedMethyl file",
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__)
    p.add_argument("-i", "--bed", required=True)
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--min-cov", type=int, default=10)
    args = p.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    stats, last = {}, {}
    with gzip.open(args.bed, "rt") as fh:
        for line in fh:
            f = line.split()
            code, site = f[3].split(",")[0], (f[0], f[1], f[5])
            if int(f[9]) < args.min_cov or last.get(code) == site:
                continue                    # the same site again, for another motif
            last[code] = site
            fraction = float(f[10]) / 100
            s = stats.setdefault(code, {"sites": 0, "sum": 0.0, "half": 0,
                                        "histogram": [0] * 20})
            s["sites"] += 1
            s["sum"] += fraction
            s["half"] += fraction >= 0.5
            s["histogram"][min(19, int(fraction * 20))] += 1
    for s in stats.values():
        s["mean"] = s.pop("sum") / s["sites"]
    with open(args.output, "w") as out:
        json.dump(stats, out)
    print({code: s["sites"] for code, s in stats.items()})


if __name__ == "__main__":
    main()
