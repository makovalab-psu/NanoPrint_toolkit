#!/usr/bin/env python3
"""
perbase_current.py - Per-base ionic current of one sample strand.

The mean signal level at each reference position, with no reference to a pore model.
Both backends of the modification calling can supply it, through the same decoders:

    uncalled4   dtw.current: mean normalized current DTW assigned to the position
    remora      trimmed-mean normalized signal of the base (needs --pod5, --levels)

The two are in different units and registered to different bases of the k-mer, so never
compare values between them.

Statistics and memory use are those of perbase_signal_deviation.py, whose window code
this imports: one genome window at a time, in one pass over a coordinate-sorted BAM.

Output (tab-delimited, gzipped, no header; same layout as perbase_signal_deviation.py):
    1. Chromosome
    2. Position (1-based)
    3. Nucleotide
    4. Coverage (reads with a level at this position)
    5. Mean current
    6. Q25, 7. Q75, 8. Q025, 9. Q975 - quantiles over reads
   10. Mean squared current. The variance over reads is column 10 - column 5 squared.

Usage:
    perbase_current.py --backend uncalled4 -i <uncalled4.bam> -g <genome.fa> \
        -s <for|rev> -o <output.txt.gz> [--window 10000]
    perbase_current.py --backend remora -i <uncalled4.bam> --pod5 <pod5_dir> \
        --levels <9mer_levels.txt> -g <genome.fa> -s <for|rev> -o <output.txt.gz>
"""

import os
import sys
import argparse

from mod_calling_common import add_backend_args, open_source, open_out
from perbase_signal_deviation import WindowAccumulator, format_window


def parse_args():
    p = argparse.ArgumentParser(
        description="Per-base ionic current of one sample strand",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    add_backend_args(p)
    p.add_argument("-s", "--strand", required=True, choices=["for", "rev"],
                   help="Strand to process")
    p.add_argument("-o", "--output", required=True, help="Output file (.txt.gz)")
    p.add_argument("-w", "--window", type=int, default=10000,
                   help="Genome window held in memory at once, in nt (default: 10000). "
                        "Changes peak memory, never the result.")
    return p.parse_args()


def main():
    args = parse_args()

    print("=== Per-base Current ===")
    print(f"Backend:   {args.backend}")
    print(f"Input BAM: {args.bam}")
    print(f"Strand:    {args.strand}")
    print(f"Output:    {args.output}")
    print()

    if not os.path.exists(args.bam):
        sys.exit(f"Error: input BAM not found: {args.bam}")
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    source = open_source(args, strand=args.strand, need_clean=False)
    written = 0
    with open_out(args.output) as out:

        def emit(ref, _window, pos, level):
            nonlocal written
            sequence, _ = source.refs.get(ref)
            lines = format_window(ref, pos, level, sequence, min_cov=1)
            out.writelines(lines)
            written += len(lines)

        windows = WindowAccumulator(args.window, emit)
        for read in source:
            windows.set_ref(read.ref)
            windows.add(read.pos, read.level, read.start)
        windows.close()

    source.report()
    source.close()
    if written == 0:
        print("Warning: no positions written. This is expected only when the sample "
              "has no reads on this strand.")
    print(f"Positions written: {written}")
    print("Done.")


if __name__ == "__main__":
    main()
