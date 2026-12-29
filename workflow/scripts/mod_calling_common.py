#!/usr/bin/env python3
"""
mod_calling_common.py - shared core for direct modification calling by sample
comparison (phases 2c/3c). Imported by kmer_observations.py, kmer_signal_model.py
and perbase_mod_calls.py.

The method is Rembo's (P2-seq preprint, Methods "Rembo pipeline"), with the test
itself taken from Tombo's model_sample_compare
(tombo_stats.py compute_sample_compare_read_stats):

  1. Canonical model, from the UNTREATED sample: pool the per-read signal level of
     every k-mer observation whose k-mer aligned with no mismatch or indel, drop
     observations more than --mad median absolute deviations from the k-mer median,
     keep n / mean / SD per k-mer.
  2. Test, on any sample: z = (level - mean_kmer) / SD_kmer, two-sided Gaussian
     p-value, one per read per reference position. Optionally combined along the
     read by Fisher's method over +/- lag positions (Tombo's --fishers-method-context).
  3. A base is "modified" at p < threshold; modified fraction = modified reads /
     scored reads at that position.

Two backends supply step 1 and 2 with the same thing - (position, level, k-mer) per
read - from different signal-to-reference mappings:

  uncalled4   dtw.current and seq.kmer decoded from the Uncalled4 BAM, exactly as
              perbase_signal_deviation.py decodes dtw.model_diff. No pod5.
  remora      Remora API on pod5 + BAM: move table (optionally refined against a
              k-mer level table), per-base trimmed mean. This is the route Rembo
              itself takes.

Levels from the two are in different units and registered to different bases of
the k-mer, so a model is only ever applied to data from the backend that built it;
load_model() callers check this.

K-mers are in READ orientation (5'->3' as the strand went through the pore) and
encoded base-4, A=0 C=1 G=2 T=3, 5' base most significant - the same encoding
uncalled4 uses (pore_model.hpp str_to_kmer), verified at start-up.
"""

import sys
import zlib
import gzip
import json
import math
import struct
from statistics import NormalDist

import numpy as np

BACKENDS = ("uncalled4", "remora")

_BASE_LUT = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    _BASE_LUT[ord(_b)] = _i
    _BASE_LUT[ord(_b.lower())] = _i

SMALLEST_P = 1e-300


# ---------------------------------------------------------------------------
# Sequence helpers
# ---------------------------------------------------------------------------

def seq_to_codes(seq):
    """ACGT string -> uint8 codes 0-3; anything else is 4."""
    return _BASE_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]


def revcomp_codes(codes):
    out = codes[::-1].copy()
    ok = out < 4
    out[ok] = 3 - out[ok]
    return out


def kmer_codes(codes, k):
    """Base-4 code of every k-mer in a code array (len n-k+1); -1 if it has a non-ACGT."""
    if codes.size < k:
        return np.empty(0, dtype=np.int64)
    win = np.lib.stride_tricks.sliding_window_view(codes, k)
    weights = 4 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    out = win.astype(np.int64) @ weights
    out[(win > 3).any(axis=1)] = -1
    return out


def code_to_kmer(code, k):
    return "".join("ACGT"[(int(code) >> (2 * (k - i - 1))) & 3] for i in range(k))


def kmer_to_code(kmer):
    code = 0
    for b in kmer:
        code = (code << 2) | "ACGT".index(b)
    return code


class RefCache:
    """One contig resident at a time: its sequence and its base codes."""

    def __init__(self, fasta_path):
        import pysam
        self.fasta = pysam.FastaFile(fasta_path)
        self.name = None
        self.seq = ""
        self.codes = np.empty(0, dtype=np.uint8)

    def get(self, name):
        if name != self.name:
            try:
                self.seq = self.fasta.fetch(name).upper()
            except (ValueError, KeyError):
                sys.exit(f"Error: contig {name} is in the BAM but not in the reference "
                         f"FASTA. The k-mer context cannot be determined without it.")
            self.codes = seq_to_codes(self.seq)
            self.name = name
        return self.seq, self.codes

    def close(self):
        self.fasta.close()


# ---------------------------------------------------------------------------
# Which reads, and which observations, are usable
# ---------------------------------------------------------------------------

def read_half(read_id):
    """Deterministic split of reads into halves 'A' and 'B' by read name.

    The control sample is scored against a model built from itself. Doing that
    with the same reads is circular - every read pulls the model toward its own
    level - so the model takes half A and the control is scored on half B. The
    split depends only on the read name, so both backends split identically.
    """
    return "A" if zlib.crc32(read_id.encode()) & 1 == 0 else "B"


def ref_error_mask(sam, ref_codes):
    """Bool array over [reference_start, reference_end): True where this read does
    not match the reference - mismatch, deleted base, or a base flanking an insertion.

    Read from CIGAR + query sequence + reference, so no MD tag is needed (the
    toolkit's minimap2 call does not write one). Returns None if the record carries
    no sequence.
    """
    seq = sam.query_sequence
    if not seq or sam.cigartuples is None:
        return None
    q = seq_to_codes(seq)
    start = sam.reference_start
    err = np.zeros(sam.reference_end - start, dtype=bool)
    r = 0
    qi = 0
    for op, ln in sam.cigartuples:
        if op in (0, 7, 8):                       # M, =, X
            err[r:r + ln] |= q[qi:qi + ln] != ref_codes[start + r:start + r + ln]
            r += ln
            qi += ln
        elif op in (2, 3):                        # D, N
            err[r:r + ln] = True
            r += ln
        elif op == 1:                             # I
            if r > 0:
                err[r - 1] = True
            if r < err.size:
                err[r] = True
            qi += ln
        elif op == 4:                             # S
            qi += ln
    return err


def clean_positions(err, start, pos, flank):
    """True for positions with no alignment error within +/- flank, entirely inside
    the aligned span. flank = k-1 covers every k-mer that could contain the position
    whatever base of the k-mer the level is registered to, so this does not depend
    on either backend's registration.
    """
    if err is None:
        return np.zeros(pos.size, dtype=bool)
    cs = np.concatenate(([0], np.cumsum(err)))
    lo = pos - start - flank
    hi = pos - start + flank + 1
    inside = (lo >= 0) & (hi <= err.size)
    out = np.zeros(pos.size, dtype=bool)
    out[inside] = (cs[hi[inside]] - cs[lo[inside]]) == 0
    return out


class ReadLevels:
    """One read's observations. pos is 0-based reference coordinates; kmer is -1
    where the context holds a non-ACGT base; clean is all False unless requested.
    extra, when the source was opened with want_extra, maps a name to one more
    per-position array (level SD, dwell, ...) for the per-read signal table.
    qs is the read's mean basecall quality (the 'qs' tag), NaN if it has none.
    sam is the pysam record (uncalled4 backend only), for writing the read back out."""
    __slots__ = ("ref", "start", "read_id", "pos", "level", "kmer", "clean", "extra",
                 "qs", "sam")

    def __init__(self, ref, start, read_id, pos, level, kmer, clean, extra=None,
                 qs=math.nan, sam=None):
        self.ref = ref
        self.start = start
        self.read_id = read_id
        self.pos = pos
        self.level = level
        self.kmer = kmer
        self.clean = clean
        self.extra = extra
        self.qs = qs
        self.sam = sam


def read_qs(sam):
    """Mean basecall quality from the 'qs' tag; NaN when the basecaller wrote none."""
    try:
        return float(sam.get_tag("qs")) if sam.has_tag("qs") else math.nan
    except (AttributeError, TypeError, ValueError):
        return math.nan


# ---------------------------------------------------------------------------
# Backends
# ---------------------------------------------------------------------------

class _Source:
    """Common filtering and bookkeeping for the two backends."""

    def __init__(self, bam, genome, strand, half, need_clean, clean_flank=None,
                 want_extra=False):
        self.want_extra = want_extra
        self.bam = bam
        self.genome = genome
        self.want_reverse = None if strand is None else (strand == "rev")
        self.half = half
        self.need_clean = need_clean
        # None: +/-(k-1), every k-mer that can contain the position. A smaller value
        # keeps observations nearer an alignment error; a negative one turns the
        # error mask off and uses every observation.
        self.clean_flank = clean_flank
        self.refs = RefCache(genome)
        self.counts = {"candidate reads": 0, "reads used": 0, "reads failed": 0,
                       "positions without a level": 0}

    def wanted(self, sam):
        if self.want_reverse is not None and bool(sam.is_reverse) != self.want_reverse:
            return False
        if self.half != "all" and read_half(sam.query_name) != self.half:
            return False
        return True

    def clean_for(self, sam, pos):
        if not self.need_clean:
            return np.zeros(pos.size, dtype=bool)
        flank = self.kmer_len - 1 if self.clean_flank is None else self.clean_flank
        if flank < 0:
            return np.ones(pos.size, dtype=bool)
        _, codes = self.refs.get(sam.reference_name)
        err = ref_error_mask(sam, codes)
        return clean_positions(err, sam.reference_start, pos, flank)

    def report(self):
        for key, n in self.counts.items():
            sys.stderr.write(f"{key}: {n}\n")
        # A scoring or model run that silently used nothing looks like a sample with
        # no signal. Reads went in, so something must come out.
        if self.counts["candidate reads"] > 0 and self.counts["reads used"] == 0:
            sys.exit(f"Error: {self.counts['candidate reads']} reads were selected from "
                     f"{self.bam} but none yielded signal levels. See the counts above.")


class Uncalled4Levels(_Source):
    """dtw.current / seq.kmer / seq.pos from an Uncalled4 BAM, via uncalled4's own
    decoder - for the reasons spelled out in perbase_signal_deviation.py: the k-mer
    shift and the reverse-strand coordinate flip are its code, not ours.

    The level is dtw.current: mean normalized current of the samples DTW assigned to
    the reference position (aln.hpp), in the pore model's normalized units.
    """
    name = "uncalled4"

    def __init__(self, bam, genome, strand=None, half="all", need_clean=False,
                 clean_flank=None, want_extra=False, **_):
        super().__init__(bam, genome, strand, half, need_clean, clean_flank, want_extra)
        try:
            from uncalled4 import Config, Tracks
        except ImportError as exc:
            sys.exit(f"Error: could not import uncalled4.\n"
                     f"  {type(exc).__name__}: {exc}\n  python:  {sys.executable}")
        conf = Config()
        conf.tracks.io.bam_in = [bam]
        conf.tracks.ref = genome
        conf.tracks.layers = ["dtw"]
        conf.read_index.load_signal = False
        self.tracks = Tracks(conf=conf)
        self.bam_in = self.tracks.bam_in
        if self.bam_in is None:
            sys.exit(f"Error: uncalled4 did not open {bam} as a BAM input.")
        model = self.tracks.model
        if model is None:
            sys.exit("Error: uncalled4 loaded no pore model for this BAM; the k-mer "
                     "length is unknown.")
        self.kmer_len = int(model.K)
        shift = int(model.PRMS.shift)
        self.context = (shift, self.kmer_len - shift - 1)
        # The model file names k-mers by decoding uncalled4's integers with OUR
        # base-4 layout. Scoring is unaffected if the layouts differ - the same
        # decode/encode round trip is applied on both sides - but the k-mer strings
        # in the model file would then be wrong, so say so. (A list, not a str:
        # str_to_kmer iterates a bare string character by character.)
        probe = ("ACGT" * 8)[:self.kmer_len - 1] + "T"
        try:
            got = int(np.asarray(model.str_to_kmer([probe])).ravel()[0])
        except Exception as exc:
            got = f"{type(exc).__name__}: {exc}"
        if got != kmer_to_code(probe):
            sys.stderr.write(
                f"Warning: uncalled4 encodes {probe} as {got}, expected "
                f"{kmer_to_code(probe)}. K-mer names in the model file may not be the "
                f"true sequences; calls are unaffected.\n")

    @staticmethod
    def _np(x, dtype):
        return np.asarray(x.to_numpy() if hasattr(x, "to_numpy") else x, dtype=dtype)

    def __iter__(self):
        for sam in self.bam_in.iter_sam():
            if not self.wanted(sam):
                continue
            self.counts["candidate reads"] += 1
            aln = self.bam_in.sam_to_aln(sam, load_moves=False)
            if aln is None:
                self.counts["reads failed"] += 1
                continue
            pos = self._np(aln.seq.pos, np.int64)
            level = self._np(aln.dtw.current, np.float64)
            kmer = self._np(aln.seq.kmer, np.int64)
            if not (pos.size == level.size == kmer.size):
                sys.exit(f"Error: read {sam.query_name} has {pos.size} positions, "
                         f"{level.size} levels and {kmer.size} k-mers. Refusing to "
                         f"guess how they line up.")
            keep = ~np.isnan(level)
            self.counts["positions without a level"] += int((~keep).sum())
            extra = None
            if self.want_extra:
                # level_sd: SD of the samples DTW gave the position; dwell: how many
                # samples; model_diff: level minus the pore model's level for the k-mer.
                extra = {name: self._extra(aln.dtw, attr, level.size)[keep]
                         for name, attr in (("level_sd", "current_sd"),
                                            ("dwell", "length"),
                                            ("model_diff", "model_diff"))}
            pos, level, kmer = pos[keep], level[keep], kmer[keep]
            self.counts["reads used"] += 1
            yield ReadLevels(sam.reference_name, sam.reference_start, sam.query_name,
                             pos, level, kmer, self.clean_for(sam, pos), extra,
                             read_qs(sam), sam)

    def _extra(self, dtw, attr, size):
        """One more per-position DTW array, or NaN if this uncalled4 does not expose
        it in the expected shape - a missing extra column must not cost the table."""
        try:
            values = self._np(getattr(dtw, attr), np.float64)
        except Exception:
            values = None
        if values is None or values.size != size:
            self.counts[f"reads without {attr}"] = \
                self.counts.get(f"reads without {attr}", 0) + 1
            return np.full(size, np.nan)
        return values

    def close(self):
        self.tracks.close()
        self.refs.close()


class RemoraLevels(_Source):
    """Per-base trimmed-mean level from pod5 + BAM through the Remora API.

    io.Read.from_pod5_and_alignment -> (optional) set_refine_signal_mapping ->
    compute_per_base_metric("dwell_trimmean_trimsd"), reference-anchored. The level
    is Remora's normalized signal, trimmed by one sample at each end of the base.

    The BAM needs the dorado move table (mv, ts) and must be coordinate-sorted and
    indexed. The Uncalled4 BAM qualifies - it keeps those tags - and using it means
    both backends score exactly the same reads.

    A k-mer level table (--levels; ONT kmer_models, e.g.
    dna_r10.4.1_e8.2_400bps/9mer_levels_v1.txt) is REQUIRED. With it the signal
    mapping is rescaled and refined. Without it the boundaries are the basecaller's
    moves at stride resolution - 6 samples against ~12 per base - and on real data
    the per-k-mer SD was 0.4-1.0 instead of 0.05-0.13, which is not usable.

    The k-mer context is a CENTRED 9-mer (4 bases each side) unless
    --kmer-context says otherwise: the R10 pore has two reader heads, so the current
    at a base depends on sequence on both sides of it rather than on one dominant
    position, and the level table's own dominant position is not used for the context.
    """
    name = "remora"
    BATCH = 2000

    def __init__(self, bam, genome, strand=None, half="all", need_clean=False,
                 pod5=None, levels=None, context=None, clean_flank=None,
                 want_extra=False, **_):
        super().__init__(bam, genome, strand, half, need_clean, clean_flank, want_extra)
        if not pod5:
            sys.exit("Error: the remora backend needs --pod5 (raw signal).")
        try:
            import pod5 as pod5_lib
            from remora import io, refine_signal_map, util, RemoraError
        except ImportError as exc:
            sys.exit(f"Error: could not import remora/pod5.\n"
                     f"  {type(exc).__name__}: {exc}\n  python:  {sys.executable}\n"
                     f"Install with: pip install ont-remora pod5")
        self.io = io
        self.revcomp = util.revcomp
        self.RemoraError = RemoraError
        self.pod5_dr = pod5_lib.DatasetReader(pod5, recursive=True)
        if levels:
            self.refiner = refine_signal_map.SigMapRefiner(
                kmer_model_filename=levels, do_rough_rescale=True, scale_iters=0,
                do_fix_guage=True)
        else:
            # Not a warning: without refinement the per-k-mer SD on real data was
            # 0.4-1.0 against 0.05-0.13 with it (js4031), so every downstream file
            # is written and none of it means anything.
            sys.exit("Error: the remora backend needs a k-mer level table (--levels; "
                     "^remora-levels in CONFIG).\n"
                     "  Without signal mapping refinement its levels are too noisy to "
                     "use.\n"
                     "  ONT tables: https://github.com/nanoporetech/kmer_models "
                     "(R10.4.1 400 bps: dna_r10.4.1_e8.2_400bps/9mer_levels_v1.txt)")
        self.context = tuple(context) if context else (4, 4)
        self.kmer_len = sum(self.context) + 1
        self.counts["reads missing from pod5"] = 0

    def _levels(self, sam, p5):
        io_read = self.io.Read.from_pod5_and_alignment(p5, sam)
        seq, codes = self.refs.get(sam.reference_name)
        start, end = sam.reference_start, sam.reference_end
        if io_read.ref_seq is None:
            # No MD tag: take the reference span from the FASTA instead.
            span = seq[start:end]
            io_read.ref_seq = self.revcomp(span) if sam.is_reverse else span
            io_read.compute_ref_to_signal()
        if self.refiner is not None:
            io_read.set_refine_signal_mapping(self.refiner, ref_mapping=True)
        metrics = io_read.compute_per_base_metric("dwell_trimmean_trimsd")
        level = np.asarray(metrics["trimmean"], dtype=np.float64)
        n = end - start
        if level.size != n:
            raise self.RemoraError("per-base metric length != reference span")
        # level_sd: SD of the trimmed samples of the base; dwell: its sample count.
        extra = None
        if self.want_extra:
            extra = {"level_sd": np.asarray(metrics["trimsd"], dtype=np.float64),
                     "dwell": np.asarray(metrics["dwell"], dtype=np.float64)}

        # Metrics and k-mers are in read orientation; index i is the i-th base the
        # pore saw. Pad the reference span by the context, clipping at contig ends.
        before, after = self.context
        left, right = (after, before) if sam.is_reverse else (before, after)
        lo, hi = start - left, end + right
        ext = np.full(hi - lo, 4, dtype=np.uint8)
        a, b = max(lo, 0), min(hi, codes.size)
        ext[a - lo:b - lo] = codes[a:b]
        if sam.is_reverse:
            ext = revcomp_codes(ext)
            pos = np.arange(end - 1, start - 1, -1, dtype=np.int64)
        else:
            pos = np.arange(start, end, dtype=np.int64)
        return pos, level, kmer_codes(ext, self.kmer_len), extra

    def _batch(self, sams):
        ids = {}
        for sam in sams:
            ids[sam.get_tag("pi") if sam.has_tag("pi") else sam.query_name] = None
        # DatasetReader.reads() takes no missing_ok (only the single-file Reader
        # does); it already skips ids a file does not hold. Reads absent from every
        # file simply never come back, and are counted below.
        for p5 in self.pod5_dr.reads(selection=list(ids), preload=["samples"]):
            ids[str(p5.read_id)] = p5
        for sam in sams:
            p5 = ids[sam.get_tag("pi") if sam.has_tag("pi") else sam.query_name]
            if p5 is None:
                self.counts["reads missing from pod5"] += 1
                continue
            try:
                pos, level, kmer, extra = self._levels(sam, p5)
            except self.RemoraError:
                self.counts["reads failed"] += 1
                continue
            keep = np.isfinite(level)
            self.counts["positions without a level"] += int((~keep).sum())
            pos, level, kmer = pos[keep], level[keep], kmer[keep]
            if extra is not None:
                extra = {name: values[keep] for name, values in extra.items()}
            self.counts["reads used"] += 1
            yield ReadLevels(sam.reference_name, sam.reference_start, sam.query_name,
                             pos, level, kmer, self.clean_for(sam, pos), extra,
                             read_qs(sam))

    def __iter__(self):
        import pysam
        batch = []
        with pysam.AlignmentFile(self.bam) as bam_fh:
            for sam in bam_fh.fetch():
                if sam.is_unmapped or sam.is_secondary or sam.is_supplementary:
                    continue
                if not self.wanted(sam):
                    continue
                self.counts["candidate reads"] += 1
                batch.append(sam)
                if len(batch) >= self.BATCH:
                    yield from self._batch(batch)
                    batch = []
            yield from self._batch(batch)

    def close(self):
        # DatasetReader has no close(); its context-manager exit is what releases
        # the cached file readers.
        self.pod5_dr.__exit__(None, None, None)
        self.refs.close()


def add_backend_args(p, multi=False):
    """multi: accept several BAMs (and, for remora, as many pod5 paths) to pool."""
    nargs = "+" if multi else None
    p.add_argument("--backend", required=True, choices=BACKENDS,
                   help="Where signal levels come from: the Uncalled4 BAM's DTW tags, "
                        "or pod5 + move table through the Remora API.")
    p.add_argument("-i", "--bam", required=True, nargs=nargs,
                   help="Coordinate-sorted, indexed BAM. uncalled4: an Uncalled4 BAM. "
                        "remora: any aligned BAM that kept the dorado mv/ts tags "
                        "(the Uncalled4 BAM does).")
    p.add_argument("-g", "--genome", required=True, help="Reference genome FASTA")
    p.add_argument("--pod5", nargs=nargs,
                   help="remora: pod5 file or directory (searched recursively)"
                        + ("; one per BAM, in the same order" if multi else ""))
    p.add_argument("--levels", help="remora: k-mer level table for signal mapping "
                                    "refinement (ONT kmer_models). Required for remora.")
    p.add_argument("--kmer-context", type=int, nargs=2, metavar=("BEFORE", "AFTER"),
                   help="remora: bases before/after the level's base that define the "
                        "k-mer (default: 4 4, a centred 9-mer)")
    p.add_argument("--half", default="all", choices=["all", "A", "B"],
                   help="Use all reads, or one half of a fixed split by read name "
                        "(model on A, score the same sample on B)")


def open_source(args, strand, need_clean, bam=None, pod5=None, want_extra=False):
    """bam/pod5 override args.bam/args.pod5, for scripts that take several."""
    cls = Uncalled4Levels if args.backend == "uncalled4" else RemoraLevels
    return cls(bam or args.bam, args.genome, strand=strand, half=args.half,
               need_clean=need_clean, pod5=pod5 or args.pod5, levels=args.levels,
               context=args.kmer_context,
               clean_flank=getattr(args, "clean_flank", None),
               want_extra=want_extra)


# ---------------------------------------------------------------------------
# Null distribution of the calling statistic, for a false-positive-rate threshold
# ---------------------------------------------------------------------------

HIST_WIDTH = 0.01
HIST_BINS = 10000           # statistic 0 .. 100, plus one overflow bin


def hist_add(hist, stat):
    np.add.at(hist, np.minimum((stat / HIST_WIDTH).astype(np.int64), HIST_BINS), 1)


def write_hist(path, hist, meta):
    with open(path, "w") as out:
        for key, value in meta.items():
            out.write(f"#{key}={value}\n")
        out.write("bin_lower\tcount\n")
        for i in np.flatnonzero(hist):
            out.write(f"{i * HIST_WIDTH:.2f}\t{int(hist[i])}\n")


def cutoff_from_hists(paths, fpr, expect_meta):
    """Smallest statistic cutoff that at most a fraction `fpr` of the null
    observations exceed. The null is the held-out control scored against the model,
    pooled over every histogram given (both strands; every member of a pooled model).
    """
    hist = np.zeros(HIST_BINS + 1, dtype=np.int64)
    for path in paths:
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    key, _, value = line[1:].rstrip("\n").partition("=")
                    if key in expect_meta and str(expect_meta[key]) != value:
                        sys.exit(f"Error: null histogram {path} has {key}={value}, "
                                 f"this run has {key}={expect_meta[key]}.")
                elif not line.startswith("bin_lower"):
                    lower, count = line.split("\t")
                    hist[int(round(float(lower) / HIST_WIDTH))] += int(count)
    total = int(hist.sum())
    if total == 0:
        # An empty held-out control: a sample with no reads on this reference. There
        # is no null to estimate from, so nothing can be called.
        sys.stderr.write("Warning: the null histograms hold no observations; no "
                         "cutoff can be estimated, so nothing will be called.\n")
        return float("inf"), 0
    tail = np.cumsum(hist[::-1])[::-1]          # observations in bin i or above
    first = int(np.argmax(tail <= fpr * total)) if (tail <= fpr * total).any() \
        else HIST_BINS + 1
    return first * HIST_WIDTH, total


# ---------------------------------------------------------------------------
# K-mer model
# ---------------------------------------------------------------------------

def _group_bounds(sorted_keys):
    starts = np.concatenate(([0], np.flatnonzero(np.diff(sorted_keys)) + 1))
    counts = np.diff(np.concatenate((starts, [sorted_keys.size])))
    return starts, counts


# One stored observation: k-mer within its group, sample slot, level.
OBS_DTYPE = np.dtype([("kmer", "<u2"), ("slot", "<u4"), ("level", "<f4")])
OBS_GROUPS = 256            # k-mers are written in 256 groups (1,024 9-mers each)
OBS_MAGIC = b"NPKMOBS1"


class KmerObservationWriter:
    """Streams (k-mer, level) observations to one file on disk, grouped by k-mer.

    One file per k-mer would be the obvious layout, but there are 262,144 9-mers, which
    is past the open-file limit and hard on a cluster's file count quota. Instead each
    write appends its observations sorted by k-mer group, and an index at the end of
    the file says where every group's pieces are.

    max_obs keeps a uniform random sample per k-mer (reservoir sampling). The first
    max_obs observations take slots 0, 1, 2, ...; the i-th after that takes a random
    slot with probability max_obs / i and is dropped otherwise. The file is only
    appended to, so a slot can be written several times and the LAST one counts. Only
    a count per k-mer has to stay in memory.
    """

    BATCH = 200_000             # observations sampled at once
    WRITE_AT = 1_000_000        # observations buffered before a write

    def __init__(self, path, kmer_len, max_obs=1000, seed=1):
        self.max_obs = max_obs
        self.rng = np.random.default_rng(seed)
        self.group_size = -(-4 ** kmer_len // OBS_GROUPS)
        if self.group_size > 2 ** 16:
            raise ValueError(f"k-mer length {kmer_len} is too long for the file format.")
        self.count = np.zeros(4 ** kmer_len, dtype=np.int64)    # seen, per k-mer
        self.batch, self.n_batch = [], 0
        self.pending, self.n_pending = [], 0
        self.index = []             # per write: record offset of each group, plus the end
        self.written = 0
        self.out = open(path, "wb")

    @property
    def seen(self):
        return int(self.count.sum()) + self.n_batch

    @property
    def n_kmers(self):
        return int((self.count > 0).sum())

    def add(self, kmer, level):
        if kmer.size == 0:
            return
        self.batch.append((kmer, level))
        self.n_batch += kmer.size
        if self.n_batch >= self.BATCH:
            self._sample()

    def _sample(self):
        """Give each buffered observation its slot, or drop it."""
        if not self.batch:
            return
        kmer = np.concatenate([b[0] for b in self.batch])
        level = np.concatenate([b[1] for b in self.batch])
        self.batch, self.n_batch = [], 0
        order = np.argsort(kmer, kind="stable")         # stable: keeps arrival order
        kmer, level = kmer[order], level[order]
        starts, counts = _group_bounds(kmer)
        present = kmer[starts]
        # How many observations of the same k-mer came before each one.
        before = np.repeat(self.count[present] - starts, counts) + np.arange(kmer.size)
        self.count[present] += counts
        slot = before
        if self.max_obs:
            drawn = (self.rng.random(kmer.size) * (before + 1)).astype(np.int64)
            slot = np.where(before < self.max_obs, before, drawn)
            keep = slot < self.max_obs
            kmer, slot, level = kmer[keep], slot[keep], level[keep]
        self.pending.append((kmer, slot, level))
        self.n_pending += kmer.size
        if self.n_pending >= self.WRITE_AT:
            self._write()

    def _write(self):
        if not self.n_pending:
            return
        kmer, slot, level = (np.concatenate([p[i] for p in self.pending]) for i in range(3))
        self.pending, self.n_pending = [], 0
        group = kmer // self.group_size
        order = np.argsort(group, kind="stable")
        records = np.empty(kmer.size, dtype=OBS_DTYPE)
        records["kmer"] = (kmer % self.group_size)[order]
        records["slot"] = slot[order]
        records["level"] = level[order]
        records.tofile(self.out)
        self.index.append(self.written
                          + np.searchsorted(group[order], np.arange(OBS_GROUPS + 1)))
        self.written += kmer.size

    def close(self, meta):
        """Write what is left, then the index and metadata."""
        self._sample()
        self._write()
        index = np.array(self.index, dtype="<i8").reshape(-1, OBS_GROUPS + 1)
        header = json.dumps({"meta": meta, "writes": len(index),
                             "group_size": self.group_size}).encode()
        index.tofile(self.out)
        self.out.write(header + struct.pack("<Q", len(header)) + OBS_MAGIC)
        self.out.close()


def _read_observation_index(fh, path):
    fh.seek(0, 2)
    size = fh.tell()
    tail = len(OBS_MAGIC) + 8
    if size >= tail:
        fh.seek(size - tail)
        length, magic = struct.unpack("<Q", fh.read(8))[0], fh.read()
        if magic == OBS_MAGIC:
            fh.seek(size - tail - length)
            header = json.loads(fh.read(length))
            shape = (header["writes"], OBS_GROUPS + 1)
            fh.seek(size - tail - length - 8 * shape[0] * shape[1])
            index = np.fromfile(fh, dtype="<i8", count=shape[0] * shape[1]).reshape(shape)
            return header, index
    sys.exit(f"Error: {path} is not a complete k-mer observation file. The step that "
             f"writes it (kmer_observations.py) did not finish.")


def _summarise_kmer(level, mad_k):
    """n, n_outlier, mean, sd, median, mad of one k-mer's levels."""
    median = np.median(level)
    absdev = np.abs(level - median)
    mad = np.median(absdev)
    kept = level[absdev <= mad_k * mad]
    sd = kept.std(ddof=1) if kept.size > 1 else np.nan
    return kept.size, level.size - kept.size, kept.mean(), sd, median, mad


def summarise_observations(path, mad_k):
    """-> (metadata, model table sorted by k-mer), from a KmerObservationWriter file.
    Holds one group of k-mers at a time and summarises them one by one."""
    rows = []
    with open(path, "rb") as fh:
        header, index = _read_observation_index(fh, path)
        for group in range(OBS_GROUPS):
            pieces = []
            for start, end in index[:, group:group + 2]:
                if end > start:
                    fh.seek(int(start) * OBS_DTYPE.itemsize)
                    pieces.append(np.fromfile(fh, dtype=OBS_DTYPE, count=int(end - start)))
            if not pieces:
                continue
            records = np.concatenate(pieces)
            del pieces
            # Pieces are in the order they were written, so after a stable sort the
            # last record of each (k-mer, slot) run is the one that counts.
            key = (records["kmer"].astype(np.int64) << 32) | records["slot"]
            order = np.argsort(key, kind="stable")
            key = key[order]
            last = np.append(key[1:] != key[:-1], True)
            kmer = key[last] >> 32
            level = records["level"][order[last]].astype(np.float64)
            starts, counts = _group_bounds(kmer)
            for start, count in zip(starts, counts):
                rows.append((group * header["group_size"] + kmer[start],)
                            + _summarise_kmer(level[start:start + count], mad_k))
    columns = ("kmer", "n", "n_outlier", "mean", "sd", "median", "mad")
    values = zip(*rows) if rows else [[]] * len(columns)
    return header["meta"], {name: np.array(v) for name, v in zip(columns, values)}


MODEL_COLUMNS = ("kmer", "n", "n_outlier", "mean", "sd", "median", "mad")


def write_model(path, meta, table):
    k = int(meta["kmer_len"])
    with open(path, "w") as out:
        for key, value in meta.items():
            out.write(f"#{key}={value}\n")
        out.write("\t".join(MODEL_COLUMNS) + "\n")
        for i in range(table["kmer"].size):
            out.write(f"{code_to_kmer(table['kmer'][i], k)}\t{int(table['n'][i])}"
                      f"\t{int(table['n_outlier'][i])}\t{table['mean'][i]:.6f}"
                      f"\t{table['sd'][i]:.6f}\t{table['median'][i]:.6f}"
                      f"\t{table['mad'][i]:.6f}\n")


MAD_TO_SD = 1.4826          # MAD of a Gaussian, scaled to its standard deviation


def load_model(path, scale="sd"):
    """-> (meta dict, kmer codes sorted, n, centre, spread).

    scale="sd":  centre and spread are the k-mer mean and SD (what Rembo and Tombo
                 use).
    scale="mad": the k-mer median and 1.4826 x MAD - the same quantities for a
                 Gaussian, but set by the bulk of the distribution, so a heavy tail
                 does not widen the spread the test is measured against.
    """
    meta = {}
    kmer, n, mean, sd = [], [], [], []
    col = (3, 4) if scale == "sd" else (5, 6)
    factor = 1.0 if scale == "sd" else MAD_TO_SD
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                key, _, value = line[1:].rstrip("\n").partition("=")
                meta[key] = value
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "kmer":
                continue
            kmer.append(kmer_to_code(f[0]))
            n.append(int(f[1]))
            mean.append(float(f[col[0]]))
            sd.append(float(f[col[1]]) * factor)
    kmer = np.array(kmer, dtype=np.int64)
    order = np.argsort(kmer)
    return (meta, kmer[order], np.array(n, dtype=np.int64)[order],
            np.array(mean)[order], np.array(sd)[order])


# ---------------------------------------------------------------------------
# The test
# ---------------------------------------------------------------------------

def z_scores(kmer, level, m_kmer, m_n, m_mean, m_sd, min_obs):
    """Signed z against the model; NaN where the k-mer is not modelled well enough."""
    z = np.full(level.size, np.nan)
    if m_kmer.size == 0:
        return z
    idx = np.minimum(np.searchsorted(m_kmer, kmer), m_kmer.size - 1)
    ok = (m_kmer[idx] == kmer) & (m_n[idx] >= min_obs) & (m_sd[idx] > 0)
    z[ok] = (level[ok] - m_mean[idx[ok]]) / m_sd[idx[ok]]
    return z


try:
    from scipy.special import erfc as _erfc
except ImportError:
    _erfc_py = np.frompyfunc(math.erfc, 1, 1)

    def _erfc(x):
        return _erfc_py(x).astype(np.float64)


def two_sided_p(z):
    """P(|Z| >= |z|) under a standard normal - Tombo's norm.cdf(-|z|) * 2."""
    return _erfc(np.abs(z) / math.sqrt(2.0))


def z_threshold(pval):
    """|z| at which the two-sided p-value equals pval."""
    return NormalDist().inv_cdf(1.0 - pval / 2.0)


def fisher_window(pos, p, lag):
    """Fisher's method over reference positions pos-lag..pos+lag of ONE read.

    Tombo's calc_window_fishers_method, except that a window missing some positions
    (read end, deletion, unmodelled k-mer) combines the ones present with matching
    degrees of freedom instead of returning NaN - Tombo's own
    calc_vectorized_fm_pvals(filter_nan=True) behaviour. chi2 with 2m degrees of
    freedom has the closed-form survival function exp(-s) * sum_{i<m} s^i / i!
    for s = -sum(log p), so no scipy is needed.
    """
    if pos.size == 0:
        return p
    lo = int(pos.min())
    span = int(pos.max()) - lo + 1
    logp = np.zeros(span)
    present = np.zeros(span)
    logp[pos - lo] = np.log(np.maximum(p, SMALLEST_P))
    present[pos - lo] = 1.0
    kernel = np.ones(2 * lag + 1)
    s = -np.convolve(logp, kernel, mode="same")[pos - lo]
    m = np.convolve(present, kernel, mode="same")[pos - lo].round().astype(np.int64)
    term = np.ones(pos.size)
    total = np.zeros(pos.size)
    for i in range(2 * lag + 1):
        total += np.where(i < m, term, 0.0)
        term = term * s / (i + 1)
    return np.minimum(np.exp(-s) * total, 1.0)


# ---------------------------------------------------------------------------
# Per-position accumulation
# ---------------------------------------------------------------------------

def add_calling_args(p):
    """Options that decide which observations are called modified."""
    p.add_argument("--pval", type=float,
                   help="Call a base modified below this two-sided p-value (default: "
                        "0.02, as Rembo, unless --fpr is given)")
    p.add_argument("--fpr", type=float,
                   help="Call instead at the cutoff this fraction of the model's "
                        "held-out control observations exceeds. Needs --null-hist.")
    p.add_argument("--null-hist", nargs="+",
                   help="--hist-out files of the model's held-out control reads, scored "
                        "with the same model and options (required by --fpr)")
    p.add_argument("--scale", default="sd", choices=["sd", "mad"],
                   help="Centre and spread of the test: the k-mer mean and SD (default), "
                        "or the median and 1.4826 x MAD, which outliers left in the "
                        "model do not widen")
    p.add_argument("--min-kmer-obs", type=int, default=30,
                   help="Skip k-mers the model saw fewer times than this (default: 30)")
    p.add_argument("--fisher-lag", type=int, default=0,
                   help="Combine p-values over +/- this many positions along the read "
                        "with Fisher's method (default: 0 = off; Tombo's DNA default "
                        "is 1)")


def calling_statistic(fisher_lag):
    """The statistic a call is made on: |z|, or -log10 p once p-values have been
    combined along the read. Both grow with evidence, so a call is stat > cutoff."""
    return "neglog10p" if fisher_lag else "absz"


def check_calling_args(parser, args):
    if args.pval is not None and args.fpr is not None:
        parser.error("--pval and --fpr are alternatives; give one")
    if args.fpr is not None and not args.null_hist:
        parser.error("--fpr needs --null-hist (histograms of the held-out control)")
    if args.null_hist and args.fpr is None:
        parser.error("--null-hist is only used with --fpr")


def calling_meta(args):
    """What a null histogram must have been made with to set this run's cutoff."""
    return {"statistic": calling_statistic(args.fisher_lag), "scale": args.scale,
            "fisher_lag": args.fisher_lag, "model": args.model}


def check_model(model, source, args):
    """Refuse a model whose levels are not comparable with this source's. Levels of the
    two backends differ in units and in which base of the k-mer they belong to; the
    wrong model would score without complaint and mean nothing."""
    context = f"{source.context[0]},{source.context[1]}"
    for key, have in (("backend", args.backend), ("kmer_len", str(source.kmer_len)),
                      ("kmer_context", context), ("levels", args.levels or "none")):
        if model[0].get(key) != have:
            sys.exit(f"Error: model {args.model} was built with {key}={model[0].get(key)}, "
                     f"but this run has {key}={have}.")


def calling_cutoff(args):
    """-> (cutoff on the statistic, description), from add_calling_args options."""
    if args.fpr is not None:
        cutoff, n_null = cutoff_from_hists(args.null_hist, args.fpr, calling_meta(args))
        return cutoff, f"false-positive rate {args.fpr} of {n_null} held-out control observations"
    pval = 0.02 if args.pval is None else args.pval
    cutoff = -math.log10(pval) if args.fisher_lag else z_threshold(pval)
    return cutoff, f"p < {pval}"


class ReadCall:
    """One read scored against a model, at the positions the model could score.
    p is None unless it was needed; stat is what was compared with the cutoff."""
    __slots__ = ("pos", "level", "z", "p", "stat", "called")

    def __init__(self, pos, level, z, p, stat, called):
        self.pos, self.level, self.z = pos, level, z
        self.p, self.stat, self.called = p, stat, called


def call_read(read, model, min_kmer_obs, fisher_lag, cutoff, need_p=False):
    """Score one ReadLevels against load_model()'s result."""
    _, m_kmer, m_n, m_mean, m_sd = model
    z = z_scores(read.kmer, read.level, m_kmer, m_n, m_mean, m_sd, min_kmer_obs)
    ok = ~np.isnan(z)
    pos, z, level = read.pos[ok], z[ok], read.level[ok]
    p = two_sided_p(z) if need_p or fisher_lag else None
    if fisher_lag:
        p = fisher_window(pos, p, fisher_lag)
        stat = -np.log10(np.maximum(p, SMALLEST_P))
    else:
        # |z| past its threshold is the same test as p below its threshold, without
        # evaluating erfc for every observation.
        stat = np.abs(z)
    return ReadCall(pos, level, z, p, stat, stat > cutoff)


class PositionAccumulator:
    """Streams per-read calls into per-position totals for a coordinate-sorted BAM.

    Dense blocks of BLOCK positions are finalised once a read starts past them, the
    same watermark logic as perbase_signal_deviation.py's WindowAccumulator, and for
    the same reason an observation below the watermark is an error, not a drop.
    Memory is 32 bytes per position in the open blocks, independent of coverage.
    """
    BLOCK = 1 << 16

    def __init__(self, emit):
        self.emit = emit            # emit(ref, positions, cov, n_mod, sum_z, sum_abs_z)
        self.ref = None
        self.blocks = {}
        self.watermark = 0

    def _flush(self, below=None):
        for b in sorted(k for k in self.blocks if below is None or k < below):
            a = self.blocks.pop(b)
            idx = np.flatnonzero(a[0])
            self.emit(self.ref, idx + b * self.BLOCK, a[0][idx], a[1][idx],
                      a[2][idx], a[3][idx])
        if below is not None:
            self.watermark = max(self.watermark, below)

    def set_ref(self, ref):
        if ref != self.ref:
            self._flush()
            self.ref = ref
            self.watermark = 0

    def add(self, pos, z, called, read_start):
        if pos.size:
            blk = pos // self.BLOCK
            if int(blk.min()) < self.watermark:
                raise RuntimeError(
                    f"Observation at {self.ref}:{int(pos.min())} is below the "
                    f"finalised watermark. The BAM is not coordinate-sorted, or a "
                    f"read reports positions before its own alignment start.")
            for b in np.unique(blk):
                m = blk == b
                a = self.blocks.get(int(b))
                if a is None:
                    a = np.zeros((4, self.BLOCK))
                    self.blocks[int(b)] = a
                off = pos[m] - int(b) * self.BLOCK
                np.add.at(a[0], off, 1.0)
                np.add.at(a[1], off, called[m].astype(np.float64))
                np.add.at(a[2], off, z[m])
                np.add.at(a[3], off, np.abs(z[m]))
        self._flush(below=read_start // self.BLOCK)

    def close(self):
        self._flush()


def open_out(path):
    return gzip.open(path, "wt") if path.endswith(".gz") else open(path, "w")
