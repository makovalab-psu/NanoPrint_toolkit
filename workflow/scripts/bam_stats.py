#!/usr/bin/env python3
"""
bam_stats.py - Read, alignment and coverage statistics of one BAM, in one pass.

Output is a JSON object, one entry per column of mapping_stats_table.csv (written by
mapping_stats_table.py). Everything describes the reads IN the BAM: preprocess removed
unmapped reads, so nothing here is a yield of the sequencing run.

Definitions
    read lengths, bases, base quality   whole reads, soft-clipped ends included
    alignment_error_rate   NM / (aligned + inserted bases): mismatches, insertions and
                           deletions, as 'samtools stats' reports it. Unrelated to
                           basecall_error, which is the basecaller's own quality score
    depth                  reads with a base aligned to the position; deletions do not
                           count. Both strands, over every position of every contig
    depth_cv               SD / mean of depth over positions
    depth_p10_over_p50     1 is perfectly even, 0 means at least 10% of the genome is bare
    breadth_1x             fraction of positions with depth of at least 1
    breadth_min_cov        fraction of (position, strand) with --min-cov reads: what
                           reactivity can use. Breadth over both strands overstates it

Memory is two 4-byte counters per base of the longest contig, plus the read lengths.

--distributions writes a second JSON with what the report plots: read lengths, base
qualities, the fraction of the genome at or above each depth, and depth along the contigs.

Usage:
    bam_stats.py -i <reads.bam> -o <stats.json> [--min-cov 10] [-t threads] \
        [--distributions <distributions.json>]
"""

import os
import sys
import json
import argparse
from array import array

import numpy as np
import pysam

QUANTILES = (0.1, 0.25, 0.5, 0.75, 0.9)
GENOME_BINS = 1000          # points of the depth-along-the-genome plot
# CIGAR operations: M I D N S H P = X
CONSUMES_REF = np.array([1, 0, 1, 1, 0, 0, 0, 1, 1], dtype=np.int64)
ALIGNED = np.array([1, 0, 0, 0, 0, 0, 0, 1, 1], dtype=bool)


def parse_args():
    p = argparse.ArgumentParser(
        description="Read, alignment and coverage statistics of one BAM",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("-i", "--bam", required=True, help="Coordinate-sorted BAM")
    p.add_argument("-o", "--output", required=True, help="Output JSON")
    p.add_argument("--min-cov", type=int, default=10,
                   help="Per-strand depth for breadth_min_cov (default: 10)")
    p.add_argument("--distributions", help="Also write the report's distributions here")
    p.add_argument("-t", "--threads", type=int, default=1, help="Decompression threads")
    return p.parse_args()


def histogram_quantile(counts, q):
    """Quantile q of integers given as counts of 0, 1, 2, ... - as numpy.quantile."""
    cumulative = np.cumsum(counts)
    h = q * (cumulative[-1] - 1)
    low, high = np.searchsorted(cumulative, [np.floor(h), np.ceil(h)], side="right")
    return float(low + (h - np.floor(h)) * (high - low))


def add_counts(total, new):
    """Sum of two histograms of different lengths."""
    if new.size > total.size:
        total, new = new.copy(), total
    total[:new.size] += new
    return total


class Depth:
    """Depth histograms, one contig at a time. Reads add +1 / -1 at block edges, and a
    running sum turns that into depth when the contig is finished."""

    def __init__(self, lengths, min_cov):
        self.lengths = lengths
        self.min_cov = min_cov
        self.both = np.zeros(1, dtype=np.int64)     # histogram, strands together
        self.usable = 0                             # (position, strand) at min_cov
        self.contig = None
        self.edges = None
        self.bin_size = max(1, -(-sum(lengths) // GENOME_BINS))
        self.along = {}                             # contig -> mean depth per bin

    def start(self, contig):
        self.finish()
        self.contig = contig
        self.edges = np.zeros((2, self.lengths[contig] + 1), dtype=np.int32)

    def add(self, read):
        cigar = np.array(read.cigartuples, dtype=np.int64)
        op, length = cigar[:, 0], cigar[:, 1]
        end = read.reference_start + np.cumsum(length * CONSUMES_REF[op])
        aligned = ALIGNED[op]
        end, length = end[aligned], length[aligned]
        edges = self.edges[int(read.is_reverse)]
        # Neighbouring blocks (= then X, or an insertion between two M) can share an
        # edge, but starts are unique among starts and ends among ends.
        edges[end - length] += 1
        edges[end] -= 1

    def finish(self):
        if self.contig is None:
            return
        np.cumsum(self.edges, axis=1, out=self.edges)
        depth = self.edges[:, :-1]
        self.usable += int((depth >= self.min_cov).sum())
        total = depth[0] + depth[1]
        self.both = add_counts(self.both, np.bincount(total))
        starts = np.arange(0, total.size, self.bin_size)
        self.along[self.contig] = (np.add.reduceat(total, starts, dtype=np.float64)
                                   / np.diff(np.append(starts, total.size)))
        self.lengths[self.contig] = 0               # done: not an unseen contig
        self.contig = self.edges = None

    def close(self):
        self.finish()
        self.both[0] += sum(self.lengths)           # contigs without a single read


def distributions(lengths, quality, depth, contigs):
    """What the report plots, small enough to embed. contigs: [(name, length)]."""
    # Read lengths on a log scale, 20 bins per tenfold; reads and the bases they hold.
    edges = 10 ** np.arange(1, 7.01, 0.05)
    reads, _ = np.histogram(lengths, edges)
    bases, _ = np.histogram(lengths, edges, weights=lengths)
    used = np.flatnonzero(reads)
    keep = slice(used[0], used[-1] + 1) if used.size else slice(0, 0)
    # Depth curve up to a little past the 99th percentile, at most 200 points.
    at_least = depth.both[::-1].cumsum()[::-1] / depth.both.sum()
    top = min(at_least.size - 1, int(1.2 * histogram_quantile(depth.both, 0.99)) + 1)
    points = np.unique(np.linspace(0, top, 200).astype(int))
    return {
        "read_length": {"centre": np.sqrt(edges[:-1] * edges[1:])[keep].round(1).tolist(),
                        "reads": reads[keep].tolist(), "bases": bases[keep].tolist()},
        "base_quality": quality[:np.max(np.flatnonzero(quality), initial=0) + 1].tolist(),
        "depth_at_least": {"depth": points.tolist(),
                           "fraction": at_least[points].round(5).tolist()},
        "depth_along": {"bin_size": depth.bin_size, "contigs": [
            {"name": name, "length": size,
             "depth": depth.along[i].round(2).tolist() if i in depth.along else
                      [0.0] * -(-size // depth.bin_size)}
            for i, (name, size) in enumerate(contigs)]},
    }


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    lengths = array("q")
    quality = np.zeros(256, dtype=np.int64)
    reverse = mapq = edit = aligned_bases = without_nm = 0
    with pysam.AlignmentFile(args.bam, threads=args.threads) as bam:
        genome_size = sum(bam.lengths)
        contigs = list(zip(bam.references, bam.lengths))
        depth = Depth(list(bam.lengths), args.min_cov)
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.reference_id != depth.contig:
                if depth.lengths[read.reference_id] == 0:
                    sys.exit(f"Error: {args.bam} is not coordinate-sorted.")
                depth.start(read.reference_id)
            depth.add(read)
            lengths.append(read.query_length)
            if read.query_qualities is not None:
                quality += np.bincount(np.asarray(read.query_qualities), minlength=256)
            reverse += read.is_reverse
            mapq += read.mapping_quality
            if read.has_tag("NM"):
                edit += read.get_tag("NM")
                counts = read.get_cigar_stats()[0]
                aligned_bases += counts[0] + counts[1] + counts[7] + counts[8]
            else:
                without_nm += 1
        depth.close()

    n = len(lengths)
    if n == 0:
        print(f"Warning: {args.bam} has no aligned reads.")
    if without_nm:
        print(f"Warning: {without_nm} of {n} reads have no NM tag and are left out of "
              f"alignment_error_rate.")

    lengths = np.sort(np.frombuffer(lengths, dtype=np.int64)) if n else np.zeros(0)
    total = int(lengths.sum())
    positions = np.arange(depth.both.size, dtype=np.float64)
    mean_depth = float((positions * depth.both).sum() / genome_size)
    sd_depth = float(np.sqrt(((positions - mean_depth) ** 2 * depth.both).sum() / genome_size))
    p10, p50 = (histogram_quantile(depth.both, q) for q in (0.1, 0.5))

    stats = {
        "reads": n,
        "reads_forward": n - reverse,
        "reads_reverse": reverse,
        "total_bases": total,
        "median_base_quality": histogram_quantile(quality, 0.5) if quality.any() else None,
        "read_length_min": int(lengths[0]) if n else None,
        "read_length_median": float(np.median(lengths)) if n else None,
        "read_length_mean": total / n if n else None,
        "read_length_max": int(lengths[-1]) if n else None,
        # Shortest read length such that reads at least that long hold half the bases.
        "read_length_n50": int(lengths[::-1][np.searchsorted(
            np.cumsum(lengths[::-1]), total / 2)]) if n else None,
        "mean_mapq": mapq / n if n else None,
        "alignment_error_rate": edit / aligned_bases if aligned_bases else None,
        "depth_mean": mean_depth,
        **{f"depth_q{round(q * 100):02d}": histogram_quantile(depth.both, q)
           for q in QUANTILES},
        "depth_cv": sd_depth / mean_depth if mean_depth else None,
        "depth_p10_over_p50": p10 / p50 if p50 else None,
        "fraction_below_20pct_mean_depth":
            float(depth.both[positions < 0.2 * mean_depth].sum() / genome_size)
            if mean_depth else None,
        "breadth_1x": float(1 - depth.both[0] / genome_size),
        "breadth_min_cov": depth.usable / (2 * genome_size),
    }
    with open(args.output, "w") as out:
        json.dump(stats, out, indent=1)
    if args.distributions:
        with open(args.distributions, "w") as out:
            json.dump(distributions(lengths, quality, depth, contigs), out)
    print(f"Reads: {n}, mean depth: {mean_depth:.1f}")
    print(f"Done: {args.output}")


if __name__ == "__main__":
    main()
