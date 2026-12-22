# Phase 6: Natural modification
# Methylation called by dorado (MM/ML tags), counted per site with modkit. Controls only:
# the treatment can react with, or hide, the bases that methylation is called on.
#
# CONFIG.sh reads which modifications each control BAM carries. A BAM without MM/ML tags
# is skipped, with a warning there.

# Codes in MM tags -> names used in file names. Others keep their code.
MOD_CODE_NAMES = {"m": "5mC", "h": "5hmC", "a": "6mA", "21839": "4mC"}


def natural_mod_names(raw_sample):
    """{name for files: MM code}"""
    return {MOD_CODE_NAMES.get(code, code): code for code in NATURAL_MODS[raw_sample]}


def natural_modification_targets():
    targets = []
    for rs in NATURAL_MODS:
        folder = f"results/{RAW_GENOME[rs]}/natural_modification"
        targets.append(f"{folder}/{rs}.bed.gz")
        targets += [f"{folder}/{rs}_{mod}_{strand}.bigwig"
                    for mod in natural_mod_names(rs) for strand in STRANDS]
    return targets


rule natural_modification:
    """Modified and unmodified reads at every called site (modkit bedMethyl)."""
    input:
        bam=sample_bam_input,
        bai=sample_bai_input,
        genome="resources/genomes/{genome}.fa"
    output:
        bed="results/{genome}/natural_modification/{raw_sample}.bed.gz"
    params:
        motifs=lambda wildcards, input: " ".join(
            f"--motif {motif} {offset}" for motif, offset in MOTIFS)
    resources:
        mem_mb=6000
    log:
        "logs/natural_modification/{genome}/{raw_sample}.log"
    benchmark:
        "benchmarks/phase6/natural_modification/{genome}/{raw_sample}.tsv"
    wildcard_constraints:
        raw_sample=_one_of(NATURAL_MODS)
    threads: 8
    shell:
        """
        modkit pileup \
            {input.bam:q} \
            - \
            --ref {input.genome} \
            {params.motifs} \
            --threads {threads} \
            --log-filepath {log} \
            --suppress-progress \
            | gzip > {output.bed}
        """


rule natural_modification_bigwig:
    """One modification on one strand, as a fraction. Sites with ^min-cov reads."""
    input:
        bed="results/{genome}/natural_modification/{raw_sample}.bed.gz",
        genome="resources/genomes/{genome}.fa"
    output:
        bigwig="results/{genome}/natural_modification/{raw_sample}_{mod}_{strand}.bigwig"
    params:
        code=lambda wildcards: natural_mod_names(wildcards.raw_sample)[wildcards.mod],
        strand=lambda wildcards: "+" if wildcards.strand == "for" else "-",
        min_cov=MIN_COV,
        tmp="data/tmp/natural_modification/{genome}/{raw_sample}_{mod}_{strand}"
    log:
        "logs/natural_modification_bigwig/{genome}/{raw_sample}_{mod}_{strand}.log"
    benchmark:
        "benchmarks/phase6/natural_modification_bigwig/{genome}/{raw_sample}_{mod}_{strand}.tsv"
    wildcard_constraints:
        raw_sample=_one_of(NATURAL_MODS),
        mod=r"[A-Za-z0-9]+"
    shell:
        """
        workflow/scripts/natural_mod_to_bigwig.sh \
            -i {input.bed} \
            -m {params.code} \
            -s {params.strand} \
            -c {params.min_cov} \
            -g {input.genome}.fai \
            -o {output.bigwig} \
            -T {params.tmp} \
            2>&1 | tee {log}
        """
