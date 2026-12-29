#!/usr/bin/env python3
"""
annotate_features.py - Coverage, error and reactivity around genomic features, for one
treated/control pair and one error type.

Windows are centred every --step nt from --upstream before a feature to --downstream
after it (see features.py for where distance 0 is) and reach step // 2 to either side.
With an even step neighbouring windows therefore share their edge position, as they
always have here: 10-nt steps average 11 positions.

Outputs (tab-delimited, gzipped, with a header)

  --single-feature   one row per feature, window, sample and strand:
      Distance        nt from the feature; negative is upstream
      Coverage        mean coverage of the window's positions
      Error           mean error (what 'error' is depends on the error type)
      Reactivity      mean reactivity; empty on Control rows
      Sample          Treatment or Control
      Strand          relative to the feature: + for reads from its own strand (coding),
                      - for the opposite strand (template)
      Feature, Feature_chr, Feature_start (BED start), Feature_strand
      Genome_strand   for or rev: the genome strand those reads are from
  --average          the mean of those rows over features, for each distance, sample and
                     strand: the first six columns, then N_features averaged

A window with no covered position has no row.

Memory follows the total length of the feature windows, not the genome.

Usage:
    annotate_features.py -b <features.bed> -g <genome.fa.fai> \
        --treated <for.txt.gz> <rev.txt.gz> --control <for.txt.gz> <rev.txt.gz> \
        --reactivity <for.txt.gz> <rev.txt.gz> -f 5 \
        --upstream 500 --downstream 500 --step 10 \
        --single-feature <out.txt.gz> --average <out.txt.gz>
"""

import argparse
import gzip
import os

import numpy as np

from features import read_fai, read_features, relative_strand, span

STRANDS = ("for", "rev")
MISSING = (999999.0, -999999.0)     # reactivity.py: position absent from one sample


def parse_args():
    p = argparse.ArgumentParser(
        description="Coverage, error and reactivity around genomic features",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("-b", "--bed", required=True, help="Features (BED6)")
    p.add_argument("-g", "--fai", required=True, help="Genome index (.fai)")
    for name in ("treated", "control", "reactivity"):
        p.add_argument(f"--{name}", required=True, nargs=2, metavar=("FOR", "REV"))
    p.add_argument("-f", "--field", type=int, default=5,
                   help="Error column, 1-based (default: 5)")
    p.add_argument("--upstream", type=int, default=500)
    p.add_argument("--downstream", type=int, default=500)
    p.add_argument("--step", type=int, default=10)
    p.add_argument("--single-feature", required=True)
    p.add_argument("--average", required=True)
    return p.parse_args()


class WindowPositions:
    """Numbers the positions inside any feature window 0, 1, 2, ..., so that values can
    be held in short arrays. Overlapping windows are merged first."""

    def __init__(self, intervals):
        self.blocks = {}            # contig -> [(first, last, number of first)]
        self.size = 0
        for contig, spans in intervals.items():
            merged = []
            for first, last in sorted(spans):
                if merged and first <= merged[-1][1] + 1:
                    merged[-1][1] = max(merged[-1][1], last)
                else:
                    merged.append([first, last])
            self.blocks[contig] = []
            for first, last in merged:
                self.blocks[contig].append((first, last, self.size))
                self.size += last - first + 1
        self.starts = {c: np.array([b[0] for b in blocks])
                       for c, blocks in self.blocks.items()}

    def number(self, contig, position):
        """Number of a position known to be inside a window."""
        first, _, number = self.blocks[contig][
            np.searchsorted(self.starts[contig], position, side="right") - 1]
        return number + position - first

    def load(self, path, fields):
        """Columns of a per-base file (0-based) at the numbered positions; NaN elsewhere."""
        values = np.full((len(fields), self.size), np.nan)
        contig, blocks, at = None, [], 0
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] != contig:
                    contig, blocks, at = f[0], self.blocks.get(f[0], []), 0
                if at == len(blocks):
                    continue
                position = int(f[1])
                while at < len(blocks) and position > blocks[at][1]:
                    at += 1             # files are sorted by position
                if at < len(blocks) and position >= blocks[at][0]:
                    column = blocks[at][2] + position - blocks[at][0]
                    for i, field in enumerate(fields):
                        values[i, column] = float(f[field])
        return values


class Means:
    """Mean of an array over many slices, ignoring NaN, from running sums."""

    def __init__(self, values):
        present = ~np.isnan(values)
        self.sums = np.concatenate(([0.0], np.cumsum(np.where(present, values, 0.0))))
        self.counts = np.concatenate(([0], np.cumsum(present)))

    def over(self, first, last):
        """Means of values[first..last], inclusive; NaN where there are none."""
        n = self.counts[last + 1] - self.counts[first]
        total = self.sums[last + 1] - self.sums[first]
        return np.divide(total, n, out=np.full(n.shape, np.nan), where=n > 0)


def main():
    args = parse_args()
    for path in (args.single_feature, args.average):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)

    contigs = read_fai(args.fai)
    features = read_features(args.bed, contigs)
    half = args.step // 2
    intervals = {}
    for x in features:
        intervals.setdefault(x.chr, []).append(
            span(x, args.upstream + half, args.downstream + half, contigs[x.chr]))
    positions = WindowPositions(intervals)

    # (sample, genome strand) -> means of coverage, error and reactivity
    tracks = {}
    for i, strand in enumerate(STRANDS):
        reactivity = positions.load(args.reactivity[i], [3])[0]
        reactivity[np.isin(reactivity, MISSING)] = np.nan
        for sample, files in (("Treatment", args.treated), ("Control", args.control)):
            coverage, error = positions.load(files[i], [3, args.field - 1])
            tracks[sample, strand] = (
                Means(coverage), Means(error),
                Means(reactivity) if sample == "Treatment" else None)

    distance = np.arange(-args.upstream, args.downstream + 1, args.step)
    # Per (sample, strand relative to the feature): sums over features, and how many
    # features gave each.
    groups = [(sample, strand) for strand in "+-" for sample in ("Treatment", "Control")]
    totals = {key: np.zeros((3, distance.size)) for key in groups}
    counts = {key: np.zeros((3, distance.size), dtype=np.int64) for key in groups}

    with gzip.open(args.single_feature, "wt", compresslevel=6) as out:
        out.write("Distance\tCoverage\tError\tReactivity\tSample\tStrand"
                  "\tFeature\tFeature_chr\tFeature_start\tFeature_strand\tGenome_strand\n")
        for x in features:
            centre = x.anchor + (-distance if x.strand == "-" else distance)
            first = np.maximum(centre - half, 1)
            last = np.minimum(centre + half, contigs[x.chr])
            inside = np.flatnonzero(first <= last)          # windows on the contig
            # A feature's windows are in one block, so numbers run on from the first.
            offset = positions.number(x.chr, int(first[inside].min())) - first[inside].min()
            site = f"{x.name}\t{x.chr}\t{x.start}\t{x.strand}"
            for (sample, genome_strand), means in tracks.items():
                strand = relative_strand(x, genome_strand)
                row = np.full((3, distance.size), np.nan)
                for k, mean in enumerate(means):
                    if mean is not None:
                        row[k, inside] = mean.over(first[inside] + offset,
                                                   last[inside] + offset)
                present = ~np.isnan(row)
                totals[sample, strand] += np.where(present, row, 0)
                counts[sample, strand] += present
                for j in np.flatnonzero(present[0]):
                    react = f"{row[2, j]:.6f}" if present[2, j] else ""
                    out.write(f"{distance[j]}\t{row[0, j]:.2f}\t{row[1, j]:.6f}\t{react}"
                              f"\t{sample}\t{strand}\t{site}\t{genome_strand}\n")

    with gzip.open(args.average, "wt") as out:
        out.write("Distance\tCoverage\tError\tReactivity\tSample\tStrand\tN_features\n")
        for j in range(distance.size):
            for key in groups:
                n = counts[key][:, j]
                if n[0] == 0:
                    continue
                coverage, error, react = np.divide(
                    totals[key][:, j], n, out=np.full(3, np.nan), where=n > 0)
                out.write(f"{distance[j]}\t{coverage:.2f}\t{error:.6f}\t"
                          + (f"{react:.6f}" if n[2] else "")
                          + f"\t{key[0]}\t{key[1]}\t{n[0]}\n")
    print("Done.")


if __name__ == "__main__":
    main()
