# Phase 2b: DTW error
# Deviation of the observed current from the pore model (dtw.model_diff), decoded
# straight from the Uncalled4 BAM. Columns 1-5 match basecall_error (column 5 is the
# mean deviation), 6-9 are quantiles, and 10 is the mean squared deviation, which is
# the column DTW reactivity compares.


def dtw_error_targets():
    return [f"results/{RAW_GENOME[rs]}/error/dtw_error/{rs}_{strand}.txt.gz"
            for rs in RAW_SAMPLES for strand in STRANDS]


rule perbase_signal_deviation:
    """Per-base signal deviation of one sample strand."""
    input:
        bam=sample_bam_input,
        bai=sample_bai_input,
        genome="resources/genomes/{genome}.fa"
    output:
        dev="results/{genome}/error/dtw_error/{raw_sample}_{strand}.txt.gz"
    params:
        # Sets peak memory (4-5 GB at 10 kb and ~1000x per strand), not the result.
        window=SIGNAL_WINDOW
    resources:
        mem_mb=6000
    log:
        "logs/perbase_signal/{genome}/{raw_sample}_{strand}.log"
    benchmark:
        "benchmarks/phase2b/perbase_signal_deviation/{genome}/{raw_sample}_{strand}.tsv"
    shell:
        """
        python3 workflow/scripts/perbase_signal_deviation.py \
            -i {input.bam:q} \
            -g {input.genome} \
            -s {wildcards.strand} \
            -w {params.window} \
            -o {output.dev} \
            2>&1 | tee {log}
        """
