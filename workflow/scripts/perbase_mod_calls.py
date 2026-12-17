#!/usr/bin/env python3
"""
perbase_mod_calls.py - Per-read modification calls against a canonical k-mer model,
summarised per reference position.

Steps 2 and 3 of direct modification calling (see mod_calling_common.py). Every
observation of one strand is compared with the model built by kmer_signal_model.py:
z = (level - k-mer mean) / k-mer SD, two-sided Gaussian p-value. Unlike the model,
nothing is excluded for alignment errors here - a modified base is exactly what
makes the basecaller err.

The threshold for calling a base modified is set one of two ways:

  --pval P    (default, P = 0.02 as Rembo)  modified where the p-value is below P.
              Trusts the Gaussian null: on unmodified DNA about P of the
              observations are called, more wherever the level distribution has
              heavier tails than a Gaussian.
  --fpr F --null-hist H [H ...]
              modified where the statistic exceeds the cutoff that a fraction F of
              the HELD-OUT CONTROL exceeds. H are histograms written by --hist-out
              when the control's held-out reads were scored against the same model.
              Empirical: the control comes out at F overall by construction,
              whatever the shape of the null. The cutoff is global - one value for
              all positions and both strands.

Output format (tab-delimited, gzipped; columns 1-5 match perbase_error, so
Calculate_reactivity.sh and the phase 4 scripts can read it):
    1. Chromosome
    2. Position (1-based)
    3. Nucleotide
    4. Coverage (reads scored at this position)
    5. Modified fraction (reads called modified / coverage)
    6. Modified reads
    7. Mean z      - signed; which way the current moved
    8. Mean |z|    - threshold-free effect size

Positions whose k-mer is absent from the model, or has fewer than --min-kmer-obs
observations there, are not scored and do not count toward coverage.

--hist-out writes the distribution of the calling statistic over every scored
observation (|z|, or -log10 of the Fisher-combined p when --fisher-lag > 0), in
bins of 0.01. With --hist-out, -o may be omitted.

--per-read writes one row per read per scored position:
    read_id  chr  pos  strand  level  z  p  called
(p is the Fisher-combined value when --fisher-lag > 0; called is 1 where the read is
called modified at this run's threshold). Large - one row per aligned base per read -
so it is meant for model oligos, plasmids and single loci. With --per-read, -o may be
omitted.

--read-summary writes one row per read instead - small enough for a genome:
    read_id  chr  strand  start  end  qs  n_scored  n_called  n_T  n_T_called  mean_absz
(start/end: 1-based span of the scored positions; qs: the read's 'qs' tag, NA if
none; n_T: scored positions whose base on this strand is T - an A in the forward
reference on 'rev'). For asking whether modifications are concentrated in some
molecules rather than spread evenly (js4037: permanganate reaching some cells and
not others). Reads with no scored position are left out. With --read-summary, -o
may be omitted.

Usage:
    perbase_mod_calls.py --backend uncalled4 -i <uncalled4.bam> -g <genome.fa> \
        -m <model.tsv> -s <for|rev> -o <output.txt.gz> [--half B] [--pval 0.02]
    perbase_mod_calls.py ... --half B --hist-out <control_for.hist.tsv>
    perbase_mod_calls.py ... --fpr 0.02 --null-hist <control_for.hist.tsv> \
        <control_rev.hist.tsv> -o <output.txt.gz>
    perbase_mod_calls.py ... --fpr 0.02 --null-hist ... --read-summary <reads.tsv.gz>
    perbase_mod_calls.py ... --fpr 0.02 --null-hist ... --bam-out <calls_for.bam>

--bam-out (uncalled4 only) writes every read of this strand back out with its calls as
SAM MM/ML tags, for IGV or modkit: each scored base gets the ambiguity code for its own
base (A+A, C+C, G+G, T+T, '?' mode), ML 255 where called modified at this run's
threshold and 0 where scored and not called. Existing MM/ML (dorado's) are replaced and
the Uncalled4 signal tags dropped; see mod_bam_tags.py. Records keep the input's order,
so the output is coordinate-sorted; run once per strand and samtools merge the two.
With --bam-out, -o may be omitted.
"""

import os
import sys
import math
import argparse

import numpy as np

from mod_calling_common import (add_backend_args, open_source, load_model, z_scores,
                                two_sided_p, z_threshold, fisher_window,
                                PositionAccumulator, open_out, hist_add, write_hist,
                                cutoff_from_hists, HIST_BINS, SMALLEST_P)


def parse_args():
    p = argparse.ArgumentParser(
        description="Per-read modification calls against a canonical k-mer model",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    add_backend_args(p)
    p.add_argument("-m", "--model", required=True,
                   help="K-mer model from kmer_signal_model.py (same backend)")
    p.add_argument("-s", "--strand", required=True, choices=["for", "rev"],
                   help="Strand to process")
    p.add_argument("-o", "--output", help="Output file (.txt.gz)")
    p.add_argument("--pval", type=float,
                   help="A base is modified below this p-value (default: 0.02, as "
                        "Rembo, unless --fpr is given)")
    p.add_argument("--fpr", type=float,
                   help="Instead of --pval: call at the cutoff this fraction of the "
                        "held-out control exceeds. Needs --null-hist.")
    p.add_argument("--null-hist", nargs="+",
                   help="Histograms from --hist-out on the held-out control (same "
                        "model, same --fisher-lag); all are pooled")
    p.add_argument("--hist-out", help="Write the calling statistic's histogram here")
    p.add_argument("--scale", default="sd", choices=["sd", "mad"],
                   help="What z is measured against: the k-mer mean and SD (default, "
                        "as Rembo/Tombo), or its median and 1.4826 x MAD, which a "
                        "heavy-tailed level distribution does not inflate")
    p.add_argument("--min-kmer-obs", type=int, default=30,
                   help="Do not score k-mers the model saw fewer times than this "
                        "(default: 30)")
    p.add_argument("--fisher-lag", type=int, default=0,
                   help="Combine each p-value with its +/- N neighbours along the read "
                        "by Fisher's method before calling (default: 0 = off; Tombo's "
                        "default is 1)")
    p.add_argument("--per-read", help="Write the per-read table here (.tsv.gz)")
    p.add_argument("--read-summary",
                   help="Write one row per read (counts of scored and called "
                        "positions) here (.tsv.gz)")
    p.add_argument("--bam-out",
                   help="uncalled4: write this strand's reads with the calls as MM/ML "
                        "tags here (.bam); see mod_bam_tags.py")
    p.add_argument("-c", "--min-cov", type=int, default=1,
                   help="Minimum coverage to emit a position (default: 1)")
    args = p.parse_args()
    if args.pval is not None and args.fpr is not None:
        p.error("--pval and --fpr are alternatives; give one")
    if args.fpr is not None and not args.null_hist:
        p.error("--fpr needs --null-hist (histograms of the held-out control)")
    if args.null_hist and args.fpr is None:
        p.error("--null-hist is only used with --fpr")
    if not (args.output or args.hist_out or args.per_read or args.read_summary
            or args.bam_out):
        p.error("nothing to write: give -o, --hist-out, --per-read, --read-summary "
                "and/or --bam-out")
    if args.bam_out and args.backend != "uncalled4":
        p.error("--bam-out needs --backend uncalled4 (the read's own BAM record)")
    if args.fpr is None and args.pval is None:
        args.pval = 0.02
    return args


def main():
    args = parse_args()

    # The statistic a call is made on: |z|, or -log10 p once p-values have been
    # combined along the read. Both grow with evidence, so a call is stat > cutoff.
    statistic = "neglog10p" if args.fisher_lag else "absz"
    hist_meta = {"statistic": statistic, "scale": args.scale,
                 "fisher_lag": args.fisher_lag,
                 "model": args.model}
    if args.fpr is not None:
        cutoff, n_null = cutoff_from_hists(args.null_hist, args.fpr, hist_meta)
        how = (f"false-positive rate {args.fpr} of {n_null} held-out control "
               f"observations")
    elif args.fisher_lag:
        cutoff = -math.log10(args.pval)
        how = f"p < {args.pval}"
    else:
        cutoff = z_threshold(args.pval)
        how = f"p < {args.pval}"

    print("=== Per-base Modification Calls ===")
    print(f"Backend:   {args.backend}")
    print(f"Input BAM: {args.bam}")
    print(f"Model:     {args.model}")
    print(f"Strand:    {args.strand}")
    print(f"Reads:     {args.half}")
    print(f"Scale:     k-mer {'mean and SD' if args.scale == 'sd' else 'median and 1.4826 x MAD'}")
    print(f"Threshold: {how}  ->  {statistic} > {cutoff:.4f}"
          + (f", Fisher lag {args.fisher_lag}" if args.fisher_lag else ""))
    print(f"Output:    {args.output or '(no per-position table)'}")
    print()

    for path in (args.bam, args.model):
        if not os.path.exists(path):
            sys.exit(f"Error: input not found: {path}")
    for path in (args.output, args.hist_out, args.per_read, args.read_summary,
                 args.bam_out):
        if path:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)

    meta, m_kmer, m_n, m_mean, m_sd = load_model(args.model, scale=args.scale)
    source = open_source(args, strand=args.strand, need_clean=False)

    # Levels from the two backends differ in units and in which base of the k-mer
    # they belong to; a model from the other backend would score without complaint
    # and mean nothing.
    context = f"{source.context[0]},{source.context[1]}"
    for key, have in (("backend", args.backend), ("kmer_len", str(source.kmer_len)),
                      ("kmer_context", context), ("levels", args.levels or "none")):
        if meta.get(key) != have:
            sys.exit(f"Error: model {args.model} was built with {key}={meta.get(key)}, "
                     f"but this run has {key}={have}.")

    need_p = bool(args.fisher_lag or args.per_read)
    strand_char = "-" if args.strand == "rev" else "+"
    written = 0
    n_obs = n_scored = n_called = n_in_model = 0
    hist = np.zeros(HIST_BINS + 1, dtype=np.int64)

    out = open_out(args.output) if args.output else None

    def emit(ref, positions, cov, n_mod, sum_z, sum_abs):
        nonlocal written
        if out is None:
            return
        sequence, _ = source.refs.get(ref)
        for k in range(positions.size):
            c = int(cov[k])
            if c < args.min_cov:
                continue
            p0 = int(positions[k])
            nt = sequence[p0] if 0 <= p0 < len(sequence) else "N"
            if nt not in "ACGTN":
                nt = "N"
            out.write(f"{ref}\t{p0 + 1}\t{nt}\t{c}\t{n_mod[k] / c:.6f}"
                      f"\t{int(n_mod[k])}\t{sum_z[k] / c:.6f}"
                      f"\t{sum_abs[k] / c:.6f}\n")
            written += 1

    acc = PositionAccumulator(emit)
    per_read = open_out(args.per_read) if args.per_read else None
    if per_read:
        per_read.write("read_id\tchr\tpos\tstrand\tlevel\tz\tp\tcalled\n")
    read_summary = open_out(args.read_summary) if args.read_summary else None
    if read_summary:
        read_summary.write("read_id\tchr\tstrand\tstart\tend\tqs\tn_scored\tn_called"
                           "\tn_T\tn_T_called\tmean_absz\n")
    # Reference positions are forward-strand bases; a T read on 'rev' sits on an A.
    t_code = 0 if args.strand == "rev" else 3

    bam_out = None
    bam_counts = {"written": 0, "annotated": 0, "no calls": 0, "hard-clipped": 0,
                  "bases": 0}
    if args.bam_out:
        import pysam
        from mod_bam_tags import retag, output_header
        with pysam.AlignmentFile(args.bam, check_sq=False) as template:
            header = output_header(template.header, " ".join(sys.argv))
        bam_out = pysam.AlignmentFile(args.bam_out, "wb", header=header)

    for read in source:
        n_obs += read.pos.size
        # K-mers the model lists at all, whatever their count - tells "the model does
        # not cover this sequence" apart from "it covers it too thinly" below.
        n_in_model += int(np.isin(read.kmer, m_kmer).sum())
        z = z_scores(read.kmer, read.level, m_kmer, m_n, m_mean, m_sd,
                     args.min_kmer_obs)
        ok = ~np.isnan(z)
        pos, z, level = read.pos[ok], z[ok], read.level[ok]
        if need_p:
            p = two_sided_p(z)
        if args.fisher_lag:
            p = fisher_window(pos, p, args.fisher_lag)
            stat = -np.log10(np.maximum(p, SMALLEST_P))
        else:
            # |z| past its threshold is the same test as p below its threshold,
            # without evaluating erfc for every observation.
            stat = np.abs(z)
        called = stat > cutoff
        if args.hist_out:
            hist_add(hist, stat)
        n_scored += pos.size
        n_called += int(called.sum())
        acc.set_ref(read.ref)
        acc.add(pos, z, called, read.start)
        if per_read:
            for j in range(pos.size):
                per_read.write(f"{read.read_id}\t{read.ref}\t{int(pos[j]) + 1}"
                               f"\t{strand_char}\t{level[j]:.4f}\t{z[j]:.4f}"
                               f"\t{p[j]:.4g}\t{int(called[j])}\n")
        if bam_out is not None:
            if read.sam is None:
                sys.exit("Error: --bam-out needs the read's BAM record, which this "
                         "source does not provide.")
            n_bases = retag(read.sam, pos, called)
            bam_out.write(read.sam)
            bam_counts["written"] += 1
            if n_bases > 0:
                bam_counts["annotated"] += 1
                bam_counts["bases"] += n_bases
            elif n_bases < 0:
                bam_counts["hard-clipped"] += 1
            else:
                bam_counts["no calls"] += 1
        if read_summary and pos.size:
            _, codes = source.refs.get(read.ref)
            is_t = codes[np.clip(pos, 0, codes.size - 1)] == t_code
            qs = "NA" if math.isnan(read.qs) else f"{read.qs:.2f}"
            read_summary.write(
                f"{read.read_id}\t{read.ref}\t{strand_char}\t{int(pos.min()) + 1}"
                f"\t{int(pos.max()) + 1}\t{qs}\t{pos.size}\t{int(called.sum())}"
                f"\t{int(is_t.sum())}\t{int(called[is_t].sum())}"
                f"\t{float(np.abs(z).mean()):.4f}\n")
    acc.close()
    if per_read:
        per_read.close()
    if read_summary:
        read_summary.close()
    if bam_out is not None:
        bam_out.close()
    if out:
        out.close()
    if args.hist_out:
        write_hist(args.hist_out, hist, hist_meta)

    source.report()
    source.close()

    print(f"Observations with a level: {n_obs}")
    print(f"Scored against the model:  {n_scored}")
    if n_scored:
        print(f"Called modified:           {n_called} ({n_called / n_scored:.4%})")
    if out:
        print(f"Positions written:         {written}")
    if bam_out is not None:
        print(f"BAM reads written:         {bam_counts['written']} "
              f"({bam_counts['annotated']} with MM/ML, {bam_counts['no calls']} with "
              f"no scored base, {bam_counts['hard-clipped']} hard-clipped - no MM)")
        print(f"BAM bases annotated:       {bam_counts['bases']}")
    if m_kmer.size == 0:
        # The model was built from a sample with no reads on this reference; see
        # kmer_signal_model.py. Nothing can be scored, and that is the right answer.
        print("Warning: the model is empty (its control has no reads on this "
              "reference); no positions were scored.")
    elif n_obs > 0 and n_scored == 0 and n_in_model == 0:
        # None of this sample's k-mers appear in the model. That is a mismatch - the
        # wrong reference, strand set or backend - not thin data.
        sys.exit("Error: observations were read but none of their k-mers are in the "
                 "model at all. Check that the model was built on the same reference.")
    elif n_obs > 0 and n_scored == 0:
        # The k-mers are in the model, but none with --min-kmer-obs observations: the
        # control has only a handful of reads on this strand (js4031: 2 reads of a
        # B-DNA library on the PolyT reference, at --min-kmer-obs 100). Nothing can be
        # scored, and an empty result is the right answer, not a failed job.
        print(f"Warning: the model has this sample's k-mers but none with at least "
              f"{args.min_kmer_obs} observations; no positions were scored.")
    print("Done.")


if __name__ == "__main__":
    main()
