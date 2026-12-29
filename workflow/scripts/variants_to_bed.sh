#!/bin/bash

# Description: Variants of a one-sample VCF as a sorted BED and a bigBed (vcf_to_bed.py
# describes the columns).
# Usage: ./variants_to_bed.sh -i <variants.vcf.gz> -g <genome.fa.fai> -b <output.bed> -o <output.bigbed> -T <tmp_dir>
#
# With no variants the BED is empty and so is the bigBed file, which IGV will not open.

set -euo pipefail

usage() {
    echo "Usage: $0 -i <variants.vcf.gz> -g <genome.fa.fai> -b <output.bed> -o <output.bigbed> -T <tmp_dir>"
    exit 1
}

VCF="" FAI="" BED="" BIGBED="" TMP_DIR=""
while getopts ":i:g:b:o:T:h" opt; do
    case ${opt} in
        i ) VCF=$OPTARG ;;
        g ) FAI=$OPTARG ;;
        b ) BED=$OPTARG ;;
        o ) BIGBED=$OPTARG ;;
        T ) TMP_DIR=$OPTARG ;;
        h | \? | : ) usage ;;
    esac
done
[[ -n "$VCF" && -n "$FAI" && -n "$BED" && -n "$BIGBED" && -n "$TMP_DIR" ]] || usage

mkdir -p "$(dirname "$BED")" "$(dirname "$BIGBED")" "$TMP_DIR"
trap 'rm -rf "$TMP_DIR"' EXIT

python3 "$(dirname "$0")/vcf_to_bed.py" -i "$VCF" -o "$TMP_DIR/variants.bed" \
    --autosql "$TMP_DIR/variants.as"
# bedToBigBed wants contigs in byte order, not genome order.
LC_ALL=C sort -k1,1 -k2,2n "$TMP_DIR/variants.bed" > "$BED"
if [[ ! -s "$BED" ]]; then
    echo "Warning: no variants passed the filters. $BIGBED is an empty file." >&2
    : > "$BIGBED"
    exit 0
fi
cut -f1,2 "$FAI" > "$TMP_DIR/chrom.sizes"
bedToBigBed -type=bed6+6 -tab -as="$TMP_DIR/variants.as" "$BED" "$TMP_DIR/chrom.sizes" "$BIGBED"
echo "Done: $BIGBED"
