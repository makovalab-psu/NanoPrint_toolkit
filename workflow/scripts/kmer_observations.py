#!/usr/bin/env python3
"""
kmer_observations.py - Collect the signal levels behind a k-mer model, on disk.

Step 1 of building a k-mer signal model; kmer_signal_model.py is step 2. Streams the
BAM once and writes every level that aligned with no mismatch or indel, both strands
together, to one intermediate file grouped by k-mer. Memory does not grow with depth
or genome size (see KmerObservationWriter in mod_calling_common.py).

--max-obs-per-kmer keeps a uniform random sample per k-mer, not the first N reads: a
coordinate-sorted BAM would otherwise fill each k-mer from one locus.

Several BAMs (-i a.bam b.bam ...) are pooled, for a control pooled across replicates or
experiments; the remora backend then takes one --pod5 per BAM. The sample is uniform
over observations, so a deeper BAM contributes proportionally more.

Usage:
    kmer_observations.py --backend uncalled4 -i <uncalled4.bam> -g <genome.fa> \
        -o <observations.obs> [--half A]
    kmer_observations.py --backend remora -i <moves.bam> --pod5 <pod5_dir> \
        --levels <9mer_levels.txt> -g <genome.fa> -o <observations.obs> [--half A]
"""

import os
import sys
import argparse

from mod_calling_common import add_backend_args, open_source, KmerObservationWriter


def parse_args():
    p = argparse.ArgumentParser(
        description="Collect the signal levels behind a k-mer model, on disk",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    add_backend_args(p, multi=True)
    p.add_argument("-o", "--output", required=True, help="Output observations (.obs, binary)")
    p.add_argument("--max-obs-per-kmer", type=int, default=1000,
                   help="Uniform random sample kept per k-mer (default: 1000; 0 keeps "
                        "everything)")
    p.add_argument("--seed", type=int, default=1, help="Seed for that sample (default: 1)")
    p.add_argument("--clean-flank", type=int,
                   help="Use an observation only if the read matches the reference "
                        "within this many bases either side of it (default: k-1, i.e. "
                        "every k-mer that can contain the position). Smaller keeps more "
                        "observations; -1 turns the error mask off and uses all of them.")
    return p.parse_args()


def main():
    args = parse_args()

    print("=== K-mer Observations ===")
    print(f"Backend:   {args.backend}")
    print(f"Input BAM: {' '.join(args.bam)}")
    print(f"Genome:    {args.genome}")
    print(f"Reads:     {args.half}")
    print(f"Output:    {args.output}")
    print()

    for bam in args.bam:
        if not os.path.exists(bam):
            sys.exit(f"Error: input BAM not found: {bam}")
    pod5s = args.pod5 or [None] * len(args.bam)
    if len(pod5s) != len(args.bam):
        sys.exit(f"Error: {len(args.bam)} BAMs but {len(pod5s)} --pod5 paths; the "
                 f"remora backend needs one per BAM, in the same order.")
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    writer = None
    n_obs = n_candidates = 0
    for bam, pod5 in zip(args.bam, pod5s):
        sys.stderr.write(f"--- {bam}\n")
        source = open_source(args, strand=None, need_clean=True, bam=bam, pod5=pod5)
        if writer is None:
            writer = KmerObservationWriter(args.output, source.kmer_len,
                                           args.max_obs_per_kmer, args.seed)
        for read in source:
            n_obs += read.pos.size
            use = read.clean & (read.kmer >= 0)
            writer.add(read.kmer[use], read.level[use])
        # Report before closing: the read counts are the first thing needed if
        # anything about the source goes wrong, including in close() itself.
        source.report()
        n_candidates += source.counts["candidate reads"]
        source.close()

    writer.close({
        "backend": args.backend,
        "kmer_len": source.kmer_len,
        "kmer_context": f"{source.context[0]},{source.context[1]}",
        "bam": ",".join(args.bam),
        "half": args.half,
        "max_obs_per_kmer": args.max_obs_per_kmer,
        "clean_flank": "default" if args.clean_flank is None else args.clean_flank,
        "levels": args.levels or "none",
    })

    print(f"Observations with a level:           {n_obs}")
    print(f"Observations in error-free k-mers:   {writer.seen}")
    print(f"K-mers observed:                     {writer.n_kmers} (k = {source.kmer_len})")
    print(f"Intermediate file:                   {os.path.getsize(args.output) / 1e9:.2f} GB")
    if writer.seen == 0 and n_candidates == 0:
        # The sample does not contain this reference. A warning and an empty model,
        # not a failed workflow.
        print("Warning: no reads on this reference; the model will be empty. Samples "
              "scored against it will come out empty.")
    elif writer.seen == 0:
        # Reads were decoded yet none had an error-free k-mer. That is not an empty
        # sample, it is something wrong, and an empty model would hide it.
        sys.exit(f"Error: {n_candidates} reads were read but none had an error-free "
                 f"k-mer observation; the model would be empty.")
    print("Done.")


if __name__ == "__main__":
    main()
