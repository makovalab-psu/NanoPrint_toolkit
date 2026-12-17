#!/usr/bin/env python3
"""
mod_bam_tags.py - write per-read modification calls back into a BAM as SAM MM/ML tags,
for perbase_mod_calls.py --bam-out.

A call here is a signal-level call: the read's current at a reference position
departed from the canonical (control) k-mer model past the run's threshold. It is not
base-specific, so every scored base is annotated with the SAM ambiguity code for its
own base - A+A, C+C, G+G, T+T ("any modification of A/C/G/T"; SAM tags spec, MM) -
in '?' mode: listed bases were scored, unlisted ones were not (no model k-mer, no
level, or a deletion in the read), so their status is unknown, not unmodified.

ML is binary: 255 where the read was called modified at the run's threshold, 0 where
it was scored and not called. It is the pipeline's call, not a probability.

MM counts bases of the read as sequenced (SEQ reverse-complemented back for reads on
the reverse strand), and '+' means the modification is on that sequenced strand -
which is the strand the signal came from.

Existing MM/ML/MN tags (dorado's own modification calls) are replaced. By default
every other tag outside KEEP_TAGS is dropped too, so the Uncalled4 signal tags and the
move table do not make the BAM several times larger than it needs to be.
"""

import array

import numpy as np

# Alignment and dorado read tags worth keeping; everything else (Uncalled4's signal
# tags, the 'mv' move table, dorado MM/ML) is dropped.
KEEP_TAGS = frozenset((
    "NM", "MD", "AS", "ms", "nn", "tp", "cm", "s1", "s2", "de", "rl", "SA",
    "RG", "BC", "qs", "du", "ns", "ts", "ch", "st", "rn", "fn", "sm", "sd", "sv",
    "mx", "dx", "pi", "sp", "pt", "MI",
))

_COMP = np.zeros(256, dtype=np.uint8)
for _a, _b in zip(b"ACGTNacgtn", b"TGCANtgcan"):
    _COMP[_a] = _b
_BASES = b"ACGT"

CIGAR_BOTH = (0, 7, 8)      # M, =, X: read and reference advance together
CIGAR_QUERY = (1, 4)        # I, S
CIGAR_REF = (2, 3)          # D, N
CIGAR_HARD = 5


def ref_to_query(sam):
    """0-based query index of every reference base the read covers, -1 where the read
    has no aligned base there (deletion, skip). Index 0 = sam.reference_start."""
    span = sam.reference_end - sam.reference_start
    q_of_r = np.full(span, -1, dtype=np.int64)
    q = r = 0
    for op, n in sam.cigartuples:
        if op in CIGAR_BOTH:
            q_of_r[r:r + n] = np.arange(q, q + n)
            q += n
            r += n
        elif op in CIGAR_QUERY:
            q += n
        elif op in CIGAR_REF:
            r += n
    return q_of_r


def has_hard_clip(sam):
    cig = sam.cigartuples
    return bool(cig) and (cig[0][0] == CIGAR_HARD or cig[-1][0] == CIGAR_HARD)


def mm_ml(sam, ref_pos, called):
    """MM string and ML values for one read.

    ref_pos: 0-based reference positions the read was scored at; called: bool per
    position. Returns (mm, ml, n_written), or None when MM cannot be written for this
    read (no sequence, or hard-clipped: MM counts bases of the full original read).
    """
    seq = sam.query_sequence
    if not seq or has_hard_clip(sam) or sam.reference_end is None:
        return None
    ref_pos = np.asarray(ref_pos, dtype=np.int64)
    called = np.asarray(called, dtype=bool)
    q_of_r = ref_to_query(sam)
    rel = ref_pos - sam.reference_start
    inside = (rel >= 0) & (rel < q_of_r.size)
    q = q_of_r[rel[inside]]
    called = called[inside]
    aligned = q >= 0
    q, called = q[aligned], called[aligned]

    read = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    n = read.size
    if sam.is_reverse:
        orig = _COMP[read][::-1]
        oi = n - 1 - q
    else:
        orig = read
        oi = q
    order = np.argsort(oi, kind="stable")
    oi, called = oi[order], called[order]
    base_at = orig[oi]

    mm_parts, ml_parts = [], []
    for base in _BASES:
        sel = base_at == base
        if not sel.any():
            continue
        every = np.flatnonzero(orig == base)
        ranks = np.searchsorted(every, oi[sel])
        skips = np.diff(np.concatenate(([-1], ranks))) - 1
        letter = chr(base)
        mm_parts.append(f"{letter}+{letter}?," + ",".join(map(str, skips.tolist())) + ";")
        ml_parts.append(np.where(called[sel], 255, 0))
    ml = np.concatenate(ml_parts).astype(np.uint8) if ml_parts else np.zeros(0, np.uint8)
    return "".join(mm_parts), ml, int(ml.size)


def retag(sam, ref_pos, called, keep_tags=KEEP_TAGS):
    """Replace sam's tags in place: keep_tags (with their types) + MM/ML/MN from the
    calls. Returns the number of bases annotated; 0 with no MM written (nothing scored)
    and -1 when MM could not be written (hard-clipped / no sequence)."""
    kept = [t for t in sam.get_tags(with_value_type=True) if t[0] in keep_tags]
    result = mm_ml(sam, ref_pos, called) if len(ref_pos) else None
    if result is not None and result[2] > 0:
        mm, ml, n_written = result
        kept += [("MM", mm, "Z"), ("ML", array.array("B", ml.tolist())),
                 ("MN", len(sam.query_sequence), "i")]
    else:
        n_written = -1 if (len(ref_pos) and result is None) else 0
    sam.set_tags(kept)
    return n_written


def output_header(template_header, command_line):
    """The input header plus a @PG line for this run."""
    header = template_header.to_dict()
    pgs = header.setdefault("PG", [])
    ids = {pg.get("ID") for pg in pgs}
    pg_id, k = "perbase_mod_calls", 1
    while pg_id in ids:
        k += 1
        pg_id = f"perbase_mod_calls.{k}"
    entry = {"ID": pg_id, "PN": "perbase_mod_calls.py", "CL": command_line}
    if pgs:
        entry["PP"] = pgs[-1]["ID"]
    pgs.append(entry)
    return header
