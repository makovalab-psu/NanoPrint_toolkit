#!/bin/bash

# Description: Write a bigWig from a bedGraph on standard input. The bedGraph must be
# grouped by contig and sorted by position; contigs may be in any order.
# Usage: ... | ./bedgraph_to_bigwig.sh -g <genome.fa.fai> -o <output.bigwig> -T <tmp_dir>
#
# bedGraphToBigWig cannot write an empty bigWig, so with no input lines the output is a
# 0-byte file and a warning. IGV will not open that file.

set -euo pipefail

usage() {
    echo "Usage: ... | $0 -g <genome.fa.fai> -o <output.bigwig> -T <tmp_dir>"
    exit 1
}

FAI="" OUTPUT="" TMP_DIR=""
while getopts ":g:o:T:h" opt; do
    case ${opt} in
        g ) FAI=$OPTARG ;;
        o ) OUTPUT=$OPTARG ;;
        T ) TMP_DIR=$OPTARG ;;
        h | \? | : ) usage ;;
    esac
done
[[ -n "$FAI" && -n "$OUTPUT" && -n "$TMP_DIR" ]] || usage
[[ -f "$FAI" ]] || { echo "Error: file not found: $FAI" >&2; exit 1; }

mkdir -p "$(dirname "$OUTPUT")" "$TMP_DIR"
trap 'rm -rf "$TMP_DIR"' EXIT

cat > "$TMP_DIR/values.bg"
if [[ ! -s "$TMP_DIR/values.bg" ]]; then
    echo "Warning: no positions to write. $OUTPUT is an empty file." >&2
    : > "$OUTPUT"
    exit 0
fi
cut -f1,2 "$FAI" > "$TMP_DIR/chrom.sizes"
bedGraphToBigWig "$TMP_DIR/values.bg" "$TMP_DIR/chrom.sizes" "$OUTPUT"
echo "Positions: $(wc -l < "$TMP_DIR/values.bg" | tr -d ' ')"
echo "Done: $OUTPUT"
