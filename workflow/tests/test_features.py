#!/usr/bin/env python3
"""
test_features.py - Distances and windows around features: features.py and
annotate_features.py against a plain position-by-position calculation, with features on
both strands, overlapping windows, contig edges and missing positions.

Needs numpy only; no data.

Usage:
    python3 workflow/tests/test_features.py
"""

import gzip
import os
import random
import subprocess
import sys
import tempfile

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts")
sys.path.insert(0, SCRIPTS)
from features import read_features, relative_strand, span           # noqa: E402

CONTIGS = {"z": 400, "a": 250}                    # genome order is not alphabetical
UP, DOWN, STEP = 40, 20, 10
FEATURES = [("z", 100, 101, "plus1", "+"), ("z", 100, 101, "minus1", "-"),
            ("z", 105, 140, "plus_long", "+"), ("z", 105, 140, "minus_long", "-"),
            ("z", 0, 1, "first_base", "+"), ("z", 399, 400, "last_base", "-"),
            ("a", 125, 126, "other_contig", "+"), ("nowhere", 5, 6, "skipped", "+")]


def anchor(start, end, strand):
    return end if strand == "-" else start + 1


def mean(values):
    return sum(values) / len(values) if values else None


def read(path):
    with gzip.open(path, "rt") as fh:
        header, *rows = [line.rstrip("\n").split("\t") for line in fh]
    return [dict(zip(header, row)) for row in rows]


def main():
    tmp = tempfile.mkdtemp(prefix="features_")
    rng = random.Random(2)
    path = lambda name: os.path.join(tmp, name)
    with open(path("g.fai"), "w") as fh:
        fh.writelines(f"{name}\t{size}\t0\t0\t0\n" for name, size in CONTIGS.items())
    with open(path("f.bed"), "w") as fh:
        fh.writelines(f"{c}\t{s}\t{e}\t{n}\t0\t{strand}\n" for c, s, e, n, strand in FEATURES)

    features = read_features(path("f.bed"), CONTIGS)
    assert len(features) == 7
    by_name = {x.name: x for x in features}
    # A 1-nt feature is its own distance 0 on either strand (js4041).
    assert by_name["plus1"].anchor == by_name["minus1"].anchor == 101
    assert (by_name["plus_long"].anchor, by_name["minus_long"].anchor) == (106, 140)
    assert span(by_name["plus1"], 5, 2, 400) == (96, 103)
    assert span(by_name["minus1"], 5, 2, 400) == (99, 106)
    assert span(by_name["first_base"], 5, 2, 400) == (1, 3)

    assert [relative_strand(by_name[name], strand) for name in ("plus1", "minus1")
            for strand in ("for", "rev")] == ["+", "-", "-", "+"]

    # Random tracks with a tenth of the positions missing.
    tracks = {}
    for sample in ("treated", "control", "reactivity"):
        for strand in ("for", "rev"):
            track = tracks[sample, strand] = {}
            with gzip.open(path(f"{sample}_{strand}.gz"), "wt") as fh:
                for contig, size in CONTIGS.items():
                    for pos in range(1, size + 1):
                        if rng.random() < 0.1:
                            continue
                        cov, value = rng.randrange(1, 99), round(rng.random(), 6)
                        if sample == "reactivity":
                            if rng.random() < 0.05:
                                fh.write(f"{contig}\t{pos}\tA\t{rng.choice([999999, -999999])}\n")
                                continue
                            fh.write(f"{contig}\t{pos}\tA\t{value}\n")
                        else:
                            fh.write(f"{contig}\t{pos}\tA\t{cov}\t9\t{value}\n")
                        track[contig, pos] = (cov, value)
    command = [sys.executable, os.path.join(SCRIPTS, "annotate_features.py"),
               "-b", path("f.bed"), "-g", path("g.fai"), "-f", "6",
               "--upstream", str(UP), "--downstream", str(DOWN), "--step", str(STEP),
               "--single-feature", path("single.gz"), "--average", path("average.gz")]
    for sample in ("treated", "control", "reactivity"):
        command += [f"--{sample}", path(f"{sample}_for.gz"), path(f"{sample}_rev.gz")]
    subprocess.run(command, check=True)

    expect, groups = {}, {}
    for contig, start, end, name, strand in FEATURES[:-1]:
        for distance in range(-UP, DOWN + 1, STEP):
            centre = anchor(start, end, strand) + (-distance if strand == "-" else distance)
            window = [(contig, p) for p in range(centre - STEP // 2, centre + STEP // 2 + 1)]
            for data in ("for", "rev"):
                for label, sample in (("Treatment", "treated"), ("Control", "control")):
                    seen = [tracks[sample, data][w] for w in window if w in tracks[sample, data]]
                    if not seen:
                        continue
                    react = [tracks["reactivity", data][w][1] for w in window
                             if w in tracks["reactivity", data]] if sample == "treated" else []
                    row = (mean([c for c, _ in seen]), mean([v for _, v in seen]), mean(react))
                    relative = "+" if (strand, data) in (("+", "for"), ("-", "rev")) else "-"
                    expect[name, distance, label, relative, data] = row
                    groups.setdefault((distance, label, relative), []).append(row)

    def check(row, values, key):
        for column, value, tolerance in zip(("Coverage", "Error", "Reactivity"), values,
                                            (0.0051, 1e-6, 1e-6)):
            if value is None:
                assert row[column] == "", (key, column, row[column])
            else:
                assert abs(float(row[column]) - value) <= tolerance, (key, column, value)

    single = {(r["Feature"], int(r["Distance"]), r["Sample"], r["Strand"],
               r["Genome_strand"]): r for r in read(path("single.gz"))}
    assert set(single) == set(expect)
    for key, row in single.items():
        check(row, expect[key], key)
    average = {(int(r["Distance"]), r["Sample"], r["Strand"]): r for r in read(path("average.gz"))}
    assert set(average) == set(groups)
    for key, row in average.items():
        assert int(row["N_features"]) == len(groups[key])
        check(row, [mean([g[i] for g in groups[key] if g[i] is not None]) for i in range(3)], key)
    print(f"All {len(single)} feature rows and {len(average)} average rows match.")


if __name__ == "__main__":
    main()
