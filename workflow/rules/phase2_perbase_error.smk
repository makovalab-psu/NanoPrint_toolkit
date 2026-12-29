# Phase 2: Basecall error
# Mean of 10^(-Q/10) over the reads at each position, per strand. This is the
# basecaller's own quality score, not a count of mismatches.


def basecall_error_targets():
    return [f"results/{RAW_GENOME[rs]}/error/basecall_error/{rs}_{strand}.txt.gz"
            for rs in RAW_SAMPLES for strand in STRANDS]


rule perbase_error:
    """Per-base error probability of one sample strand."""
    input:
        bam=sample_bam_input,
        genome="resources/genomes/{genome}.fa"
    output:
        error="results/{genome}/error/basecall_error/{raw_sample}_{strand}.txt.gz"
    params:
        # Holds a strand-filtered BAM; the script deletes it on exit.
        tmp="data/tmp/perbase_error/{genome}/{raw_sample}_{strand}"
    resources:
        mem_mb=1500
    log:
        "logs/perbase_error/{genome}/{raw_sample}_{strand}.log"
    benchmark:
        "benchmarks/phase2/perbase_error/{genome}/{raw_sample}_{strand}.tsv"
    shell:
        """
        workflow/scripts/perbase_error.sh \
            --{wildcards.strand} \
            -i {input.bam:q} \
            -g {input.genome} \
            -o {output.error} \
            -T {params.tmp} \
            2>&1 | tee {log}
        """
