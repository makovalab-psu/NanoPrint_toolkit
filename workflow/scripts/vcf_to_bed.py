#!/usr/bin/env python3
"""
vcf_to_bed.py - Variants of a one-sample VCF as a BED, for a genome browser.

Only records that passed the caller's filters are written; the VCF keeps the rest.

Output (tab-delimited, no header):
    1. chrom   2. start (0-based)   3. end, covering the reference allele
    4. name    REF>ALT, long alleles shortened
    5. score   QUAL x 10, 0-1000   6. strand, always '.'
    7. ref     8. alt   9. qual   10. genotype   11. depth   12. alt_fraction
--autosql writes the description of those columns that bedToBigBed needs.

Usage:
    vcf_to_bed.py -i <variants.vcf.gz> -o <variants.bed> [--autosql <variants.as>]
"""

import argparse
import gzip

AUTOSQL = '''table variants
"Small variants"
    (
    string  chrom;        "Contig"
    uint    chromStart;   "Start (0-based)"
    uint    chromEnd;     "End of the reference allele"
    string  name;         "Reference > alternative"
    uint    score;        "QUAL x 10, at most 1000"
    char[1] strand;       "Always ."
    lstring ref;          "Reference allele"
    lstring alt;          "Alternative allele(s)"
    float   qual;         "Variant quality"
    string  genotype;     "Genotype"
    string  depth;        "Reads at the position"
    string  alt_fraction; "Fraction of reads with the alternative allele(s)"
    )
'''


def short(allele, limit=20):
    return allele if len(allele) <= limit else f"{allele[:limit]}...({len(allele)}nt)"


def main():
    p = argparse.ArgumentParser(description="Variants of a one-sample VCF as a BED",
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__)
    p.add_argument("-i", "--vcf", required=True, help="VCF, plain or gzipped")
    p.add_argument("-o", "--output", required=True, help="Output BED")
    p.add_argument("--autosql", help="Also write the column description here")
    args = p.parse_args()

    passed = filtered = 0
    with (gzip.open(args.vcf, "rt") if args.vcf.endswith("gz") else open(args.vcf)) as vcf, \
            open(args.output, "w") as out:
        for line in vcf:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt, qual, status = f[0], int(f[1]), f[3], f[4], f[5], f[6]
            if status not in ("PASS", ".") or alt == ".":
                filtered += 1
                continue
            sample = dict(zip(f[8].split(":"), f[9].split(":"))) if len(f) > 9 else {}
            quality = 0.0 if qual == "." else float(qual)
            out.write("\t".join(map(str, (
                chrom, pos - 1, pos - 1 + len(ref), f"{short(ref)}>{short(alt)}",
                min(1000, round(quality * 10)), ".", ref, alt, f"{quality:g}",
                sample.get("GT", "."), sample.get("DP", "."), sample.get("AF", ".")))) + "\n")
            passed += 1
    if args.autosql:
        with open(args.autosql, "w") as out:
            out.write(AUTOSQL)
    print(f"Variants written: {passed} (left out, did not pass the filters: {filtered})")


if __name__ == "__main__":
    main()
