#!/bin/bash

# Description: One modification on one strand of a modkit bedMethyl file, as a bigWig.
# The value is the fraction of reads modified (0-1; bedMethyl itself gives a percentage).
# Usage: ./natural_mod_to_bigwig.sh -i <pileup.bed.gz> -m <mod_code> -s <+|-> -c <min_cov> -g <genome.fa.fai> -o <output.bigwig> -T <tmp_dir>
#
# bedMethyl columns used: 4 modification code (with --motif: code,motif,offset),
# 6 strand, 10 reads with a confident call, 11 percent modified.

set -euo pipefail

usage() {
    echo "Usage: $0 -i <pileup.bed.gz> -m <mod_code> -s <+|-> -c <min_cov> -g <genome.fa.fai> -o <output.bigwig> -T <tmp_dir>"
    exit 1
}

INPUT="" CODE="" STRAND="" MIN_COV="" FAI="" OUTPUT="" TMP_DIR=""
while getopts ":i:m:s:c:g:o:T:h" opt; do
    case ${opt} in
        i ) INPUT=$OPTARG ;;
        m ) CODE=$OPTARG ;;
        s ) STRAND=$OPTARG ;;
        c ) MIN_COV=$OPTARG ;;
        g ) FAI=$OPTARG ;;
        o ) OUTPUT=$OPTARG ;;
        T ) TMP_DIR=$OPTARG ;;
        h | \? | : ) usage ;;
    esac
done
[[ -n "$INPUT" && -n "$CODE" && -n "$MIN_COV" && -n "$FAI" && -n "$OUTPUT" && -n "$TMP_DIR" ]] || usage
[[ "$STRAND" == "+" || "$STRAND" == "-" ]] || usage
[[ -f "$INPUT" ]] || { echo "Error: file not found: $INPUT" >&2; exit 1; }

# A site in two overlapping motifs has a row for each, with the same counts; keep one.
gunzip -c "$INPUT" | awk -v OFS='\t' -v code="$CODE" -v strand="$STRAND" -v cov="$MIN_COV" '
    { split($4, name, ",") }
    name[1] == code && $6 == strand && $10 >= cov && ($1 != chr || $2 != start) {
        chr = $1; start = $2
        print $1, $2, $3, $11 / 100
    }' | "$(dirname "$0")/bedgraph_to_bigwig.sh" -g "$FAI" -o "$OUTPUT" -T "$TMP_DIR"
