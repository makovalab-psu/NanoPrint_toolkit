#!/usr/bin/env python3
"""
kmer_signal_model.py - Per-k-mer signal model from collected observations.

Step 2 of building the model used for direct modification calling (see
mod_calling_common.py for the method and its sources); kmer_observations.py is step 1.
Takes one k-mer at a time: removes observations more than --mad median absolute
deviations from the k-mer median, and writes n / mean / SD.

Output (tab-delimited, '#key=value' metadata lines, then a header):
    kmer  n  n_outlier  mean  sd  median  mad
n is what mean and sd were computed from; n_outlier is what the MAD filter removed;
median and mad are of the observations before filtering. K-mers are in read
orientation. Only k-mers that were observed are listed - on a short reference that
is a few hundred of the 4^k, and each occurs at about one position, so the "k-mer"
model is in effect a per-position, per-strand model.

Usage:
    kmer_signal_model.py -i <observations.obs> -o <model.tsv> [--mad 15]
"""

import os
import argparse

from mod_calling_common import summarise_observations, write_model


def parse_args():
    p = argparse.ArgumentParser(
        description="Per-k-mer signal model from collected observations",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("-i", "--observations", required=True,
                   help="Observations from kmer_observations.py (.obs)")
    p.add_argument("-o", "--output", required=True, help="Output model (.tsv)")
    p.add_argument("--mad", type=float, default=15.0,
                   help="Drop observations more than this many median absolute "
                        "deviations from the k-mer median (default: 15, as Rembo)")
    return p.parse_args()


def main():
    args = parse_args()

    print("=== K-mer Signal Model ===")
    print(f"Observations: {args.observations}")
    print(f"Output:       {args.output}")
    print()

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    meta, table = summarise_observations(args.observations, args.mad)
    meta["mad"] = args.mad
    write_model(args.output, meta, table)

    print(f"K-mers modelled:                {table['kmer'].size} (k = {meta['kmer_len']})")
    if table["kmer"].size:
        print(f"Removed by the {args.mad:g}-MAD filter:   {int(table['n_outlier'].sum())}")
    else:
        print("Warning: no observations; the model is empty.")
    print("Done.")


if __name__ == "__main__":
    main()
