# Phase 2d: Current
# Mean signal level at each position, from each ^mod-calls backend. Same layout as
# dtw_error, with the current itself in place of its deviation from the pore model.


def current_error_targets():
    return [f"results/{RAW_GENOME[rs]}/error/current_error/{backend}/{rs}_{strand}.txt.gz"
            for backend in MOD_BACKENDS for rs in RAW_SAMPLES for strand in STRANDS]


rule perbase_current:
    """Per-base current of one sample strand."""
    input:
        unpack(lambda wildcards: mod_inputs_for(
            [wildcards.raw_sample], wildcards.backend, wildcards.genome))
    output:
        current="results/{genome}/error/current_error/{backend}/{raw_sample}_{strand}.txt.gz"
    params:
        backend_args=mod_backend_args,
        # Sets peak memory, not the result (see phase 2b).
        window=SIGNAL_WINDOW
    resources:
        mem_mb=6000
    log:
        "logs/perbase_current/{backend}/{genome}/{raw_sample}_{strand}.log"
    benchmark:
        "benchmarks/phase2d/perbase_current/{backend}/{genome}/{raw_sample}_{strand}.tsv"
    shell:
        """
        python3 workflow/scripts/perbase_current.py \
            --backend {wildcards.backend} \
            -i {input.bam:q} \
            -g {input.genome} \
            {params.backend_args} \
            -s {wildcards.strand} \
            -w {params.window} \
            -o {output.current} \
            2>&1 | tee {log}
        """
