# Phase 6b: Variants
# Small variants with clair3. Runs only when CONFIG has ^clair3-model, and only on
# controls: chemical damage causes basecalling errors that look like variants.


def variant_targets():
    if not CLAIR3_MODEL:
        return []
    return [f"results/{RAW_GENOME[rs]}/variants/{rs}.{ext}"
            for rs in CONTROL_SAMPLES for ext in ("vcf.gz", "vcf.gz.tbi", "bed", "bigbed")]


if CLAIR3_MODEL:

    rule call_variants:
        """clair3 on one control. Its working folder goes to data/."""
        input:
            bam=sample_bam_input,
            bai=sample_bai_input,
            genome="resources/genomes/{genome}.fa",
            model=CLAIR3_MODEL
        output:
            folder=temp(directory("data/clair3/{genome}/{raw_sample}")),
            vcf="results/{genome}/variants/{raw_sample}.vcf.gz",
            tbi="results/{genome}/variants/{raw_sample}.vcf.gz.tbi"
        params:
            bin=CLAIR3_BIN,
            # clair3 changes folder while it runs, so it gets absolute paths.
            bam=lambda wildcards, input: os.path.abspath(input.bam),
            genome=lambda wildcards, input: os.path.abspath(input.genome),
            model=os.path.abspath(CLAIR3_MODEL),
            folder=lambda wildcards, output: os.path.abspath(output.folder),
            # clair3 is usually in an environment of its own; its helpers must be found there.
            path=lambda wildcards: os.path.dirname(CLAIR3_BIN),
            # Haploid: keep calls the diploid model makes as 0/1 as well as 1/1. The
            # stricter haploid_precise drops 0/1 calls even at a high allele fraction.
            ploidy="--haploid_sensitive --no_phasing_for_fa" if PLOIDY == "haploid" else "",
            # '_with_mv' models take the basecaller's move table as an extra input channel.
            dwell="--enable_dwell_time" if "with_mv" in os.path.basename(CLAIR3_MODEL) else ""
        resources:
            mem_mb=16000
        log:
            "logs/call_variants/{genome}/{raw_sample}.log"
        benchmark:
            "benchmarks/phase6b/call_variants/{genome}/{raw_sample}.tsv"
        wildcard_constraints:
            raw_sample=_one_of(CONTROL_SAMPLES)
        threads: 8
        shell:
            """
            if [[ -n "{params.path}" ]]; then export PATH={params.path:q}:"$PATH"; fi
            {params.bin:q} \
                --bam_fn={params.bam:q} \
                --ref_fn={params.genome:q} \
                --model_path={params.model:q} \
                --threads={threads} \
                --platform=ont \
                --sample_name={wildcards.raw_sample} \
                --include_all_ctgs \
                {params.ploidy} \
                {params.dwell} \
                --output={params.folder:q} \
                2>&1 | tee {log}
            cp {output.folder}/merge_output.vcf.gz {output.vcf}
            cp {output.folder}/merge_output.vcf.gz.tbi {output.tbi}
            """

    rule variants_to_bed:
        """Variants that passed clair3's filters, as BED and bigBed."""
        input:
            vcf="results/{genome}/variants/{raw_sample}.vcf.gz",
            genome="resources/genomes/{genome}.fa"
        output:
            bed="results/{genome}/variants/{raw_sample}.bed",
            bigbed="results/{genome}/variants/{raw_sample}.bigbed"
        params:
            tmp="data/tmp/variants/{genome}/{raw_sample}"
        log:
            "logs/variants_to_bed/{genome}/{raw_sample}.log"
        benchmark:
            "benchmarks/phase6b/variants_to_bed/{genome}/{raw_sample}.tsv"
        wildcard_constraints:
            raw_sample=_one_of(CONTROL_SAMPLES)
        shell:
            """
            workflow/scripts/variants_to_bed.sh \
                -i {input.vcf} \
                -g {input.genome}.fai \
                -b {output.bed} \
                -o {output.bigbed} \
                -T {params.tmp} \
                2>&1 | tee {log}
            """
