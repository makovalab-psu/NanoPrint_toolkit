#!/usr/bin/env python3
"""
features.py - Feature sets: where a feature's distance 0 is, and its window.

Shared by annotate_features.py and single_molecule.py, so both measure distance the
same way:

    distance 0   the feature's first base in its own direction: BED start + 1 for a '+'
                 feature, BED end for a '-' feature (1-based). For a 1-nt feature that
                 is the feature itself, on either strand
    negative     upstream of it
    positive     downstream of it

and the strand of a read is given relative to the feature:

    +            the read is from the feature's own strand (for a gene, the coding strand)
    -            the read is from the opposite strand (for a gene, the template strand)

A feature with no strand column, or '.', is treated as '+'.

As a command it writes the windows as a BED, for 'samtools view -L':
    features.py -b <features.bed> -g <genome.fa.fai> -u 500 -d 500 -o <windows.bed>
"""

import argparse
import gzip
import os
import sys
from collections import namedtuple

# start is the BED start, kept to identify the feature; anchor is 1-based distance 0.
Feature = namedtuple("Feature", "chr start name strand anchor")


def read_fai(path):
    """{contig: length}, in genome order."""
    with open(path) as fh:
        return {f[0]: int(f[1]) for f in (line.split("\t") for line in fh)}


def read_features(path, contigs):
    """Features on this genome's contigs, in genome order."""
    order = {name: i for i, name in enumerate(contigs)}
    features, elsewhere = [], 0
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for number, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t")
            try:
                start, end = int(f[1]), int(f[2])
            except (IndexError, ValueError):
                sys.exit(f"Error: {path} line {number} is not tab-separated BED: {line}")
            if f[0] not in order:
                elsewhere += 1
                continue
            if not 0 <= start < end <= contigs[f[0]]:
                sys.exit(f"Error: {path} line {number}: {start}-{end} is not a valid "
                         f"interval on {f[0]} ({contigs[f[0]]} nt).")
            strand = "-" if len(f) > 5 and f[5] == "-" else "+"
            features.append(Feature(f[0], start, f[3] if len(f) > 3 else ".", strand,
                                    end if strand == "-" else start + 1))
    features.sort(key=lambda x: (order[x.chr], x.anchor))
    print(f"Features: {len(features)}"
          + (f" ({elsewhere} more on contigs that are not in this genome)" if elsewhere else ""))
    return features


def span(feature, upstream, downstream, length):
    """First and last position of the feature's window (1-based), within the contig."""
    if feature.strand == "-":
        upstream, downstream = downstream, upstream
    return max(1, feature.anchor - upstream), min(length, feature.anchor + downstream)


def relative_strand(feature, genome_strand):
    """'+' if reads of this genome strand ('for' or 'rev') are from the feature's own
    strand, else '-'."""
    return "+" if (genome_strand == "rev") == (feature.strand == "-") else "-"


def main():
    p = argparse.ArgumentParser(description="Write feature windows as a BED",
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__)
    p.add_argument("-b", "--bed", required=True)
    p.add_argument("-g", "--fai", required=True)
    p.add_argument("-u", "--upstream", type=int, required=True)
    p.add_argument("-d", "--downstream", type=int, required=True)
    p.add_argument("-o", "--output", required=True)
    args = p.parse_args()
    contigs = read_fai(args.fai)
    features = read_features(args.bed, contigs)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as out:
        for x in features:
            first, last = span(x, args.upstream, args.downstream, contigs[x.chr])
            out.write(f"{x.chr}\t{first - 1}\t{last}\t{x.name}\t0\t{x.strand}\n")


if __name__ == "__main__":
    main()
