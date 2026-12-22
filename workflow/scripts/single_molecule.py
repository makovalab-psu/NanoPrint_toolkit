#!/usr/bin/env python3
"""
single_molecule.py - Per-read values around chosen features, for clustering molecules.

One row per read, feature and position. Distance is measured as in features.py, so the
same feature position lines up across features on either strand. A read that covers only
part of a window is kept; a read that covers two windows appears in both.

Output (tab-delimited, gzipped, with a header):
    read_id
    feature, feature_start (BED start), feature_strand
    distance        nt from the feature; negative is upstream
    chr, pos        1-based position
    strand          relative to the feature: + if the read is from its own strand
                    (coding), - if from the opposite strand (template)
    genome_strand   for or rev: the genome strand the read is from
    nt              reference base on the forward strand
  then, by --error-type:
    current_error   current, current_sd, dwell (signal samples)
    dtw_error       deviation from the pore model (uncalled4 only)
    modification    called (1 = modified), z, p. The same test, model and cutoff as the
                    per-position modification file, which is the mean of 'called'
    basecall_error  error (10^(-Q/10) of the read's base), read_base (forward strand).
                    A deleted base has error NA and read_base '-'

read_id links the files of one sample to each other. A control's modification file has
only the half of its reads that did not build the model.

-i may be a BAM reduced to reads that overlap the windows; the rows are the same.

Usage:
    single_molecule.py --error-type current_error --backend uncalled4 \
        -i <uncalled4.bam> -g <genome.fa> -b <features.bed> -u 100 -d 100 -o <out.txt.gz>
    single_molecule.py --error-type modification --backend uncalled4 -m <model.tsv> \
        --fpr 0.02 --null-hist <hist.tsv>... --half B ...
"""

import argparse
import bisect
import os
import sys

import numpy as np

from features import read_fai, read_features, relative_strand, span
from mod_calling_common import (add_backend_args, add_calling_args, call_read,
                                calling_cutoff, check_calling_args, check_model,
                                load_model, open_out, open_source)

COLUMNS = {
    "current_error": ("current", "current_sd", "dwell"),
    "dtw_error": ("deviation",),
    "modification": ("called", "z", "p"),
    "basecall_error": ("error", "read_base"),
}


def parse_args():
    p = argparse.ArgumentParser(
        description="Per-read values around chosen features",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("--error-type", required=True, choices=list(COLUMNS))
    add_backend_args(p)
    add_calling_args(p)
    p.add_argument("-m", "--model", help="K-mer model (modification only)")
    p.add_argument("-b", "--bed", required=True, help="Features (BED6)")
    p.add_argument("-u", "--upstream", type=int, default=100)
    p.add_argument("-d", "--downstream", type=int, default=100)
    p.add_argument("-o", "--output", required=True, help="Output file (.txt.gz)")
    args = p.parse_args()
    check_calling_args(p, args)
    return args


def number(x, digits=4):
    return "NA" if np.isnan(x) else f"{x:.{digits}f}"


# Each reader yields (read_id, contig, sorted 0-based positions, function giving the
# value columns of the j-th position).

def signal_reads(args, strand):
    """current_error and dtw_error."""
    source = open_source(args, strand=strand, need_clean=False, want_extra=True)
    for read in source:
        order = np.argsort(read.pos, kind="stable")
        if args.error_type == "dtw_error":
            deviation = read.extra["model_diff"][order]
            values = lambda j: number(deviation[j])
        else:
            level = read.level[order]
            sd, dwell = read.extra["level_sd"][order], read.extra["dwell"][order]
            values = lambda j: f"{level[j]:.4f}\t{number(sd[j])}\t{number(dwell[j], 0)}"
        yield read.read_id, read.ref, read.pos[order], values
    source.report()
    source.close()


def called_reads(args, strand, model, cutoff):
    """modification."""
    source = open_source(args, strand=strand, need_clean=False)
    check_model(model, source, args)
    for read in source:
        call = call_read(read, model, args.min_kmer_obs, args.fisher_lag, cutoff, need_p=True)
        order = np.argsort(call.pos, kind="stable")
        called, z, p = call.called[order], call.z[order], call.p[order]
        yield (read.read_id, read.ref, call.pos[order],
               lambda j: f"{int(called[j])}\t{z[j]:.4f}\t{p[j]:.4g}")
    source.report()
    source.close()


def basecalled_reads(args, strand):
    """basecall_error."""
    import pysam
    with pysam.AlignmentFile(args.bam) as bam:
        for read in bam.fetch(until_eof=True):
            if (read.is_unmapped or read.is_secondary or read.is_supplementary
                    or read.is_reverse != (strand == "rev")):
                continue
            pairs = [(q, r) for q, r in read.get_aligned_pairs() if r is not None]
            sequence, quality = read.query_sequence, read.query_qualities

            def values(j):
                q = pairs[j][0]
                return "NA\t-" if q is None else f"{10 ** (-quality[q] / 10):.6f}\t{sequence[q]}"
            yield read.query_name, read.reference_name, np.array([r for _, r in pairs]), values


def main():
    args = parse_args()
    if not os.path.exists(args.bam):
        sys.exit(f"Error: input BAM not found: {args.bam}")
    if args.error_type == "dtw_error" and args.backend != "uncalled4":
        sys.exit("Error: dtw_error needs the uncalled4 backend; remora has no pore-model "
                 "deviation.")
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    model = cutoff = None
    if args.error_type == "modification":
        if not args.model:
            sys.exit("Error: --error-type modification needs a k-mer model (-m).")
        model = load_model(args.model, scale=args.scale)
        cutoff, how = calling_cutoff(args)
        print(f"Modified: {how}")

    import pysam
    fasta = pysam.FastaFile(args.genome)
    contigs = read_fai(args.genome + ".fai")
    # Per contig, windows sorted by first position, and the longest one: together they
    # bound which windows a read can reach.
    windows, bases = {}, {}
    for x in read_features(args.bed, contigs):
        first, last = span(x, args.upstream, args.downstream, contigs[x.chr])
        windows.setdefault(x.chr, []).append((first - 1, last - 1, x))
    for contig in windows:
        windows[contig].sort(key=lambda w: w[:2])
    starts = {contig: [w[0] for w in here] for contig, here in windows.items()}
    longest = args.upstream + args.downstream + 1

    n_rows, molecules = 0, set()
    with open_out(args.output) as out:
        out.write("read_id\tfeature\tfeature_start\tfeature_strand\tdistance\tchr\tpos"
                  "\tstrand\tgenome_strand\tnt\t" + "\t".join(COLUMNS[args.error_type]) + "\n")
        for strand in ("for", "rev"):
            if args.error_type == "modification":
                reads = called_reads(args, strand, model, cutoff)
            elif args.error_type == "basecall_error":
                reads = basecalled_reads(args, strand)
            else:
                reads = signal_reads(args, strand)
            for read_id, contig, pos, values in reads:
                here = windows.get(contig)
                if not here or pos.size == 0:
                    continue
                if contig not in bases:
                    bases = {contig: fasta.fetch(contig).upper()}
                at = bisect.bisect_left(starts[contig], int(pos[0]) - longest)
                while at < len(here) and here[at][0] <= pos[-1]:
                    first, last, x = here[at]
                    at += 1
                    begin, end = np.searchsorted(pos, [first, last + 1])
                    if begin == end:
                        continue
                    molecules.add(read_id)
                    site = f"{read_id}\t{x.name}\t{x.start}\t{x.strand}"
                    sign = relative_strand(x, strand)
                    direction = -1 if x.strand == "-" else 1
                    for j in range(begin, end):
                        p = int(pos[j])
                        out.write(f"{site}\t{direction * (p + 1 - x.anchor)}\t{contig}"
                                  f"\t{p + 1}\t{sign}\t{strand}\t{bases[contig][p]}\t{values(j)}\n")
                    n_rows += end - begin
    print(f"Molecules: {len(molecules)}")
    print(f"Rows:      {n_rows}")
    if n_rows == 0:
        print("Warning: no read has a value inside any feature window.")


if __name__ == "__main__":
    main()
