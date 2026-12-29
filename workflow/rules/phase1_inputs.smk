# Phase 1: Input BAMs
# Inputs are Uncalled4-aligned BAMs from 'nanoprint preprocess', read where they
# lie. With ^filter-mapq above 0 each is filtered into data/ first. Filtering here
# rather than in preprocess costs nothing in signal alignment: a read's DTW does not
# depend on which other reads were aligned with it.


rule filter_bam:
    """Keep reads at or above ^filter-mapq; every tag is preserved."""
    input:
        bam=lambda wildcards: UNCALLED4_PATHS[wildcards.raw_sample],
        bai=lambda wildcards: UNCALLED4_PATHS[wildcards.raw_sample] + ".bai"
    output:
        bam=temp("data/filtered_bam/{genome}/{raw_sample}.bam"),
        bai=temp("data/filtered_bam/{genome}/{raw_sample}.bam.bai")
    params:
        mapq=FILTER_MAPQ
    resources:
        mem_mb=1000
    log:
        "logs/filter_bam/{genome}/{raw_sample}.log"
    benchmark:
        "benchmarks/phase1/filter_bam/{genome}/{raw_sample}.tsv"
    threads: 4
    shell:
        """
        workflow/scripts/Subset_uncalled4_mapq.sh \
            -i {input.bam:q} \
            -o {output.bam} \
            -q {params.mapq} \
            -t {threads} \
            2>&1 | tee {log}
        """
