# Phase 5: Feature annotation
# Coverage, error and reactivity around each ^f feature set, for the error types on
# ^f-error (default: basecall_error and modification). See annotate_features.py.


def expand_error_types(names):
    """basecall_error -> itself; current_error -> current_error/{backend}, ..."""
    return [folder for name in names
            for folder in ([name] if name in ("basecall_error", "dtw_error")
                           else [f"{name}/{backend}" for backend in MOD_BACKENDS])]


def feature_window(feature):
    upstream, downstream, step = FEATURE_WINDOWS[feature]
    return f"up{upstream}_down{downstream}_step{step}"


def annotation_targets():
    wanted = expand_error_types(FEATURE_ERRORS)
    return [f"results/{genome}/annotation/{feature}/{error_type}/{feature_window(feature)}/"
            f"{name}_{kind}.txt.gz"
            for feature in FEATURES
            for error_type, name in REACTIVITY if error_type in wanted
            for genome in [reactivity_genome(error_type, name)]
            if genome in FEATURE_GENOMES[feature]
            for kind in ("average", "single_feature")]


def annotation_inputs(wildcards):
    treated, control = REACTIVITY[wildcards.error_type, wildcards.pair_name]
    results = f"results/{wildcards.genome}"
    error = f"{results}/error/{wildcards.error_type}"
    return {
        "bed": f"resources/features/{wildcards.feature}.bed",
        "genome": f"resources/genomes/{wildcards.genome}.fa",
        "treated": [f"{error}/{treated}_{strand}.txt.gz" for strand in STRANDS],
        "control": [f"{error}/{control}_{strand}.txt.gz" for strand in STRANDS],
        "reactivity": [f"{results}/reactivity/{wildcards.error_type}/"
                       f"{wildcards.pair_name}_{strand}.txt.gz" for strand in STRANDS]}


rule annotate_features:
    """Profiles around one feature set: per feature, and averaged over features."""
    input:
        unpack(annotation_inputs)
    output:
        average="results/{genome}/annotation/{feature}/{error_type}/{window}/{pair_name}_average.txt.gz",
        single="results/{genome}/annotation/{feature}/{error_type}/{window}/{pair_name}_single_feature.txt.gz"
    params:
        field=lambda wildcards: value_field(wildcards.error_type),
        window=lambda wildcards: ("--upstream {} --downstream {} --step {}"
                                  .format(*FEATURE_WINDOWS[wildcards.feature]))
    resources:
        mem_mb=3000
    log:
        "logs/annotate_features/{genome}/{feature}/{error_type}/{window}/{pair_name}.log"
    benchmark:
        "benchmarks/phase5/annotate_features/{genome}/{feature}/{error_type}/{window}/{pair_name}.tsv"
    wildcard_constraints:
        feature=_one_of(FEATURES),
        error_type=REACTIVITY_TYPE_CONSTRAINT,
        pair_name=REACTIVITY_NAME_CONSTRAINT,
        window=r"up\d+_down\d+_step\d+"
    shell:
        """
        python3 workflow/scripts/annotate_features.py \
            -b {input.bed} \
            -g {input.genome}.fai \
            --treated {input.treated} \
            --control {input.control} \
            --reactivity {input.reactivity} \
            -f {params.field} \
            {params.window} \
            --single-feature {output.single} \
            --average {output.average} \
            2>&1 | tee {log}
        """
