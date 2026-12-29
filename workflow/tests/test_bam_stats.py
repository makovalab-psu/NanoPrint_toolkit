#!/usr/bin/env python3
"""
test_bam_stats.py - bam_stats.py against samtools and numpy, on simulated reads with
indels, soft clips, '=' / 'X' operations and a contig without reads.

Needs samtools, pysam and numpy; no data.

Usage:
    python3 workflow/tests/test_bam_stats.py
"""

import array
import json
import os
import random
import subprocess
import sys
import tempfile

import numpy as np
import pysam

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "scripts", "bam_stats.py")
CONTIGS = {"z": 5000, "a": 2000, "empty": 700}
MIN_COV = 15


def random_cigar(rng):
    """Soft clip, then aligned blocks separated by insertions, deletions or nothing."""
    ops, ref = [(4, rng.randrange(1, 40))], 0
    while ref < 200:
        block = rng.randrange(1, 40)
        ops.append((rng.choice([0, 0, 7, 8]), block))
        ref += block
        op = rng.choice([1, 2, None])
        if op is not None:
            size = rng.randrange(1, 6)
            ops.append((op, size))
            ref += size if op == 2 else 0
    ops.append((0, 5))
    merged = []
    for op, size in ops:
        if merged and merged[-1][0] == op:
            size += merged.pop()[1]
        merged.append((op, size))
    return merged


def make_bam(path):
    rng = random.Random(4)
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"},
         "SQ": [{"SN": name, "LN": size} for name, size in CONTIGS.items()]})
    reads = []
    for i in range(800):
        read = pysam.AlignedSegment(header)
        read.query_name = f"r{i}"
        read.reference_id = rng.choice([0, 0, 1])
        read.reference_start = rng.randrange(list(CONTIGS.values())[read.reference_id] - 300)
        cigar = random_cigar(rng)
        size = sum(n for op, n in cigar if op != 2)
        read.query_sequence = "".join(rng.choices("ACGT", k=size))
        read.query_qualities = array.array("B", [rng.randrange(2, 45) for _ in range(size)])
        read.cigartuples = cigar
        read.flag = rng.choice([0, 16])
        read.mapping_quality = rng.randrange(61)
        read.set_tag("NM", rng.randrange(5, 40))
        reads.append(read)
    reads.sort(key=lambda r: (r.reference_id, r.reference_start))
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for read in reads:
            out.write(read)
    pysam.index(path)
    return reads


def samtools_depth(bam, *flags):
    text = subprocess.run(f"samtools view -u {' '.join(flags)} {bam} | samtools depth -aa -",
                          shell=True, check=True, capture_output=True, text=True).stdout
    return np.array([int(line.split("\t")[2]) for line in text.splitlines()])


def samtools_stats(bam):
    text = subprocess.run(["samtools", "stats", bam], check=True, capture_output=True,
                          text=True).stdout
    fields = (line.split("\t") for line in text.splitlines() if line.startswith("SN"))
    return {f[1]: float(f[2]) for f in fields}


def main():
    tmp = tempfile.mkdtemp(prefix="bam_stats_")
    bam, out = os.path.join(tmp, "x.bam"), os.path.join(tmp, "x.json")
    reads = make_bam(bam)
    subprocess.run([sys.executable, SCRIPT, "-i", bam, "-o", out, "--min-cov", str(MIN_COV)],
                   check=True)
    with open(out) as fh:
        got = json.load(fh)

    depth = samtools_depth(bam)
    strands = np.concatenate([samtools_depth(bam, "-F16"), samtools_depth(bam, "-f16")])
    summary = samtools_stats(bam)
    lengths = np.array([r.query_length for r in reads])
    qualities = np.concatenate([np.array(r.query_qualities) for r in reads])
    longest_first = np.sort(lengths)[::-1]
    n50 = longest_first[np.argmax(np.cumsum(longest_first) >= lengths.sum() / 2)]
    reverse = sum(r.is_reverse for r in reads)
    expect = {
        "reads": summary["raw total sequences:"],
        "reads_forward": len(reads) - reverse,
        "reads_reverse": reverse,
        "total_bases": summary["total length:"],
        "median_base_quality": np.median(qualities),
        "read_length_min": lengths.min(),
        "read_length_median": np.median(lengths),
        "read_length_mean": lengths.mean(),
        "read_length_max": lengths.max(),
        "read_length_n50": n50,
        "mean_mapq": np.mean([r.mapping_quality for r in reads]),
        "alignment_error_rate": summary["error rate:"],
        "depth_mean": depth.mean(),
        **{f"depth_q{round(q * 100):02d}": np.quantile(depth, q)
           for q in (0.1, 0.25, 0.5, 0.75, 0.9)},
        "depth_cv": depth.std() / depth.mean(),
        "depth_p10_over_p50": np.quantile(depth, 0.1) / np.quantile(depth, 0.5),
        "fraction_below_20pct_mean_depth": (depth < 0.2 * depth.mean()).mean(),
        "breadth_1x": (depth > 0).mean(),
        "breadth_min_cov": (strands >= MIN_COV).mean(),
    }
    assert depth.size == sum(CONTIGS.values())
    assert set(expect) == set(got), set(expect) ^ set(got)
    for name, value in expect.items():
        assert abs(got[name] - value) <= 1e-6 * max(1, abs(value)), (name, got[name], value)
    print(f"All {len(expect)} columns match.")


if __name__ == "__main__":
    main()
