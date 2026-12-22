#!/bin/bash

# Description: Convert a reactivity file to a bigWig for IGV. Every position with a
# reactivity is kept, positive and negative; the +/-999999 markers for positions missing
# in one sample are removed.
# Usage: ./reactivity_to_bigwig.sh -i <reactivity.txt.gz> -g <genome.fa.fai> -o <output.bigwig> -T <tmp_dir>

set -euo pipefail

usage() {
    echo "Usage: $0 -i <reactivity.txt.gz> -g <genome.fa.fai> -o <output.bigwig> -T <tmp_dir>"
    exit 1
}

INPUT="" FAI="" OUTPUT="" TMP_DIR=""
while getopts ":i:g:o:T:h" opt; do
    case ${opt} in
        i ) INPUT=$OPTARG ;;
        g ) FAI=$OPTARG ;;
        o ) OUTPUT=$OPTARG ;;
        T ) TMP_DIR=$OPTARG ;;
        h | \? | : ) usage ;;
    esac
done
[[ -n "$INPUT" && -n "$FAI" && -n "$OUTPUT" && -n "$TMP_DIR" ]] || usage
[[ -f "$INPUT" ]] || { echo "Error: file not found: $INPUT" >&2; exit 1; }

gunzip -c "$INPUT" | awk -F'\t' -v OFS='\t' \
    '$4 != 999999 && $4 != -999999 { print $1, $2 - 1, $2, $4 }' \
    | "$(dirname "$0")/bedgraph_to_bigwig.sh" -g "$FAI" -o "$OUTPUT" -T "$TMP_DIR"
