#!/usr/bin/env python3
"""
test_report.py - The numbers behind the report: report_sample.py picks the right values
and bases, and natural_mod_stats.py counts sites once. Needs numpy; no data.

Usage:
    python3 workflow/tests/test_report.py
"""

import gzip
import json
import os
import random
import subprocess
import sys
import tempfile

import numpy as np

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts")
sys.path.insert(0, SCRIPTS)
from report_sample import sampled_positions         # noqa: E402

CONTIGS = {"z": 700, "empty": 50, "a": 400}


def run(script, *args):
    subprocess.run([sys.executable, os.path.join(SCRIPTS, script), *args], check=True,
                   stdout=subprocess.DEVNULL)


def test_sample(tmp, n):
    rng = random.Random(4)
    fai = os.path.join(tmp, "g.fai")
    with open(fai, "w") as fh:
        fh.writelines(f"{c}\t{size}\n" for c, size in CONTIGS.items())
    error, reactivity, files = {}, {}, {}
    for strand in ("for", "rev"):
        files[strand] = [os.path.join(tmp, f"{kind}_{strand}.gz") for kind in "er"]
        with gzip.open(files[strand][0], "wt") as e, gzip.open(files[strand][1], "wt") as r:
            for contig in ("z", "a"):
                for pos in range(1, CONTIGS[contig] + 1):
                    if rng.random() < 0.1:
                        continue
                    base, cov, x = rng.choice("ACGT"), rng.randrange(20), round(rng.random(), 4)
                    e.write(f"{contig}\t{pos}\t{base}\t{cov}\t0\t{x}\n")
                    y = rng.choice([x, x, 999999, -999999])
                    r.write(f"{contig}\t{pos}\t{base}\t{y}\n")
                    read_base = base if strand == "for" else dict(zip("ACGT", "TGCA"))[base]
                    if cov >= 10:
                        error[strand, contig, pos] = (x, read_base)
                    if abs(y) < 999999:
                        reactivity[strand, contig, pos] = (y, read_base)
    positions, _, count = sampled_positions(CONTIGS, n)
    order = [(strand, c, p) for strand in ("for", "rev") for c in CONTIGS for p in positions[c]]
    assert len(order) == 2 * count and count <= n
    for index, expect, options in ((0, error, ["-f", "6", "--min-cov", "10"]),
                                   (1, reactivity, ["-f", "4"])):
        out = os.path.join(tmp, "out.npz")
        run("report_sample.py", "--forward", files["for"][index], "--reverse", files["rev"][index],
            "-g", fai, "-n", str(n), "-o", out, *options)
        with np.load(out) as data:
            value, base = data["value"], data["base"]
        assert value.size == len(order)
        for key, x, b in zip(order, value, base):
            if key in expect:
                assert abs(x - expect[key][0]) < 1e-6 and "ACGT"[b] == expect[key][1], key
            else:
                assert np.isnan(x), key


def test_natural(tmp):
    bed, out = os.path.join(tmp, "m.bed.gz"), os.path.join(tmp, "m.json")
    rows = [("c", 5, "a,GATC,1", "+", 20, 80), ("c", 5, "a,GATCN,1", "+", 20, 80),    # one site
            ("c", 5, "m,GATC,3", "+", 20, 10), ("c", 6, "a,GATC,1", "-", 20, 20),
            ("c", 9, "a,GATC,1", "+", 3, 100)]                                         # too shallow
    with gzip.open(bed, "wt") as fh:
        for chrom, start, name, strand, cov, percent in rows:
            fh.write(f"{chrom}\t{start}\t{start + 1}\t{name}\t0\t{strand}\t0\t0\t0\t{cov}\t{percent}\n")
    run("natural_mod_stats.py", "-i", bed, "-o", out, "--min-cov", "10")
    with open(out) as fh:
        stats = json.load(fh)
    assert stats["a"]["sites"] == 2 and stats["a"]["half"] == 1
    assert abs(stats["a"]["mean"] - 0.5) < 1e-9 and stats["m"]["sites"] == 1
    assert sum(stats["a"]["histogram"]) == 2


if __name__ == "__main__":
    folder = tempfile.mkdtemp(prefix="report_")
    test_sample(folder, 5000)       # genome smaller than the sample: every position
    test_sample(folder, 300)        # a random subset
    test_natural(folder)
    print("All report tests passed.")
