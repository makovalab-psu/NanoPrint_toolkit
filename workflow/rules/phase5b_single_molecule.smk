# Phase 5b: Single molecules
# Per-read values around each ^sm feature set, for the error types on ^sm-error
# (default: current_error). See single_molecule.py. Reads that overlap the windows are
# copied out first, so the time and size follow the features and not the genome.


def single_molecule_targets():
    targets = []
    for error_type in expand_error_types(SM_ERRORS):
        # Modification files are named after a sample and its model, the rest after a BAM.
        names = ({name: rs for name, (rs, _) in MOD_SCORES.items()}
                 if error_type.startswith("modification/") else {rs: rs for rs in RAW_SAMPLES})
        targets += [f"results/{RAW_GENOME[rs]}/single_molecule/{feature}/{error_type}/{name}.txt.gz"
                    for feature in SM_FEATURES
                    for name, rs in names.items()
                    if RAW_GENOME[rs] in SM_GENOMES[feature]]
    return targets


rule single_molecule_reads:
    """Reads of one BAM that overlap a feature window."""
    input:
        bam=sample_bam_input,
        bai=sample_bai_input,
        bed="resources/features/{feature}.bed",
        genome="resources/genomes/{genome}.fa"
    output:
        windows=temp("data/single_molecule/{genome}/{feature}/{raw_sample}.windows.bed"),
        bam=temp("data/single_molecule/{genome}/{feature}/{raw_sample}.bam"),
        bai=temp("data/single_molecule/{genome}/{feature}/{raw_sample}.bam.bai")
    params:
        upstream=lambda wildcards: SM_WINDOWS[wildcards.feature][0],
        downstream=lambda wildcards: SM_WINDOWS[wildcards.feature][1]
    resources:
        mem_mb=1000
    log:
        "logs/single_molecule_reads/{genome}/{feature}/{raw_sample}.log"
    benchmark:
        "benchmarks/phase5b/single_molecule_reads/{genome}/{feature}/{raw_sample}.tsv"
    wildcard_constraints:
        feature=_one_of(SM_FEATURES)
    threads: 4
    shell:
        """
        python3 workflow/scripts/features.py \
            -b {input.bed} \
            -g {input.genome}.fai \
            -u {params.upstream} \
            -d {params.downstream} \
            -o {output.windows} \
            2>&1 | tee {log}
        samtools view -@ {threads} -b -M -L {output.windows} -o {output.bam} {input.bam:q}
        samtools index -@ {threads} {output.bam}
        """


def single_molecule_backend(wildcards):
    """Folder 'current_error/remora' -> remora. Types without one use uncalled4, whose
    only role for basecall_error is to satisfy the option."""
    return wildcards.error_type.partition("/")[2] or "uncalled4"


def single_molecule_sample(wildcards):
    if wildcards.error_type.startswith("modification/"):
        return MOD_SCORES[wildcards.sm_name][0]
    return wildcards.sm_name


def single_molecule_inputs(wildcards):
    rs = single_molecule_sample(wildcards)
    backend = single_molecule_backend(wildcards)
    bam = f"data/single_molecule/{wildcards.genome}/{wildcards.feature}/{rs}.bam"
    inputs = {"bam": bam, "bai": bam + ".bai",
              "bed": f"resources/features/{wildcards.feature}.bed",
              "genome": f"resources/genomes/{wildcards.genome}.fa"}
    if backend == "remora":
        inputs["pod5"] = POD5_PATHS[rs]
        inputs["levels"] = REMORA_LEVELS
    if wildcards.error_type.startswith("modification/"):
        model = MOD_SCORES[wildcards.sm_name][1]
        inputs["model"] = f"data/kmer_model/{backend}/{wildcards.genome}/{model}.tsv"
        inputs["null"] = null_hist_files(backend, wildcards.genome, model)
    return inputs


def single_molecule_args(wildcards, input):
    """Options for the backend and, for modification, the same call as phase 2c."""
    args = [f"--backend {single_molecule_backend(wildcards)}"]
    if "pod5" in input.keys():
        args.append(f"--pod5 {shlex.quote(str(input.pod5))} --levels {shlex.quote(str(input.levels))}")
    if "model" in input.keys():
        half = half_to_score(*MOD_SCORES[wildcards.sm_name])
        args.append(f"-m {input.model} {threshold_args(MOD_THRESHOLD, input.null)} --half {half} "
                    f"--min-kmer-obs {MOD_MIN_KMER_OBS} --fisher-lag {MOD_FISHER_LAG} --scale {MOD_SCALE}")
    return " ".join(args)


rule single_molecule:
    """Per-read values of one sample around one feature set."""
    input:
        unpack(single_molecule_inputs)
    output:
        table="results/{genome}/single_molecule/{feature}/{error_type}/{sm_name}.txt.gz"
    params:
        error_type=lambda wildcards: wildcards.error_type.partition("/")[0],
        upstream=lambda wildcards: SM_WINDOWS[wildcards.feature][0],
        downstream=lambda wildcards: SM_WINDOWS[wildcards.feature][1],
        args=single_molecule_args
    resources:
        mem_mb=4000
    log:
        "logs/single_molecule/{genome}/{feature}/{error_type}/{sm_name}.log"
    benchmark:
        "benchmarks/phase5b/single_molecule/{genome}/{feature}/{error_type}/{sm_name}.tsv"
    wildcard_constraints:
        feature=_one_of(SM_FEATURES),
        error_type=REACTIVITY_TYPE_CONSTRAINT,
        sm_name=_one_of(sorted(set(MOD_SCORES) | set(RAW_SAMPLES)))
    shell:
        """
        python3 workflow/scripts/single_molecule.py \
            --error-type {params.error_type} \
            {params.args} \
            -i {input.bam} \
            -g {input.genome} \
            -b {input.bed} \
            -u {params.upstream} \
            -d {params.downstream} \
            -o {output.table} \
            2>&1 | tee {log}
        """
