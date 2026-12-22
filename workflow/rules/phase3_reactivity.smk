# Phase 3: Reactivity
# Treated minus control at each position, for every error type, as text and as a bigWig.
# One pair of rules serves them all: {error_type} is the folder under error/, including
# the backend where there is one (current_error/uncalled4).
#
#   basecall_error   difference in mean error probability
#   dtw_error        difference in mean SQUARED deviation from the pore model
#   current_error    difference in mean current. For uncalled4 this equals the
#                    difference in mean deviation - the model level cancels - so it
#                    keeps the direction of a shift that dtw_error only sizes
#   modification     difference in the fraction of reads called modified, both samples
#                    scored on the same model


def value_field(error_type):
    """Column that holds an error type's value. DTW error is compared as the mean
    squared deviation, everything else as the mean."""
    return 10 if error_type == "dtw_error" else 5


def _reactivity_inputs():
    """{(error_type, output name): (treated error file name, control error file name)}"""
    table = {}
    for pair, (treated, control) in RELATIONSHIPS.items():
        for error_type in (["basecall_error", "dtw_error"]
                           + [f"current_error/{b}" for b in MOD_BACKENDS]):
            table[error_type, pair] = (treated, control)
        # MOD_SCORES names each scored file; look the pair's two up by (sample, model).
        by_score = {score: name for name, score in MOD_SCORES.items()}
        models = {pair: control}
        models.update({f"{pair}_vs_{pool}": pool for pool, members in MOD_POOLS.items()
                       if control in members})
        for name, model in models.items():
            for backend in MOD_BACKENDS:
                key = (f"modification/{backend}", name)
                if key in table:
                    raise ValueError(f"Two reactivity files would both be named '{name}'. "
                                     f"Rename a pair or a pool.")
                table[key] = (by_score[treated, model], by_score[control, model])
    return table


REACTIVITY = _reactivity_inputs()


def reactivity_targets():
    return [f"results/{genome}/reactivity/{error_type}/{name}_{strand}.{ext}"
            for (error_type, name) in REACTIVITY
            for genome in [reactivity_genome(error_type, name)]
            for strand in STRANDS
            for ext in ("txt.gz", "bigwig")]


def reactivity_genome(error_type, name):
    """Genome of a reactivity file, from the BAM its control column came from."""
    control_name = REACTIVITY[error_type, name][1]
    if error_type.startswith("modification/"):
        control_name = MOD_SCORES[control_name][0]
    return RAW_GENOME[control_name]


def reactivity_inputs(wildcards):
    treated, control = REACTIVITY[wildcards.error_type, wildcards.pair_name]
    folder = f"results/{wildcards.genome}/error/{wildcards.error_type}"
    return {"treated": f"{folder}/{treated}_{wildcards.strand}.txt.gz",
            "control": f"{folder}/{control}_{wildcards.strand}.txt.gz",
            "genome": f"resources/genomes/{wildcards.genome}.fa"}


REACTIVITY_TYPE_CONSTRAINT = _one_of(sorted({error_type for error_type, _ in REACTIVITY}))
REACTIVITY_NAME_CONSTRAINT = _one_of(sorted({name for _, name in REACTIVITY}))


rule calculate_reactivity:
    """Treated minus control for one pair, strand and error type."""
    input:
        unpack(reactivity_inputs)
    output:
        reactivity="results/{genome}/reactivity/{error_type}/{pair_name}_{strand}.txt.gz"
    params:
        field=lambda wildcards: value_field(wildcards.error_type),
        min_cov=MIN_COV
    log:
        "logs/reactivity/{genome}/{error_type}/{pair_name}_{strand}.log"
    benchmark:
        "benchmarks/phase3/calculate_reactivity/{genome}/{error_type}/{pair_name}_{strand}.tsv"
    wildcard_constraints:
        error_type=REACTIVITY_TYPE_CONSTRAINT,
        pair_name=REACTIVITY_NAME_CONSTRAINT
    shell:
        """
        python3 workflow/scripts/reactivity.py \
            -t {input.treated} \
            -c {input.control} \
            -g {input.genome}.fai \
            -f {params.field} \
            --min-cov {params.min_cov} \
            -o {output.reactivity} \
            2>&1 | tee {log}
        """


rule reactivity_to_bigwig:
    """Reactivity as a bigWig for IGV."""
    input:
        reactivity="results/{genome}/reactivity/{error_type}/{pair_name}_{strand}.txt.gz",
        genome="resources/genomes/{genome}.fa"
    output:
        bigwig="results/{genome}/reactivity/{error_type}/{pair_name}_{strand}.bigwig"
    params:
        tmp="data/tmp/bigwig/{genome}/{error_type}/{pair_name}_{strand}"
    log:
        "logs/bigwig/{genome}/{error_type}/{pair_name}_{strand}.log"
    benchmark:
        "benchmarks/phase3/reactivity_to_bigwig/{genome}/{error_type}/{pair_name}_{strand}.tsv"
    wildcard_constraints:
        error_type=REACTIVITY_TYPE_CONSTRAINT,
        pair_name=REACTIVITY_NAME_CONSTRAINT
    shell:
        """
        workflow/scripts/reactivity_to_bigwig.sh \
            -i {input.reactivity} \
            -g {input.genome}.fai \
            -o {output.bigwig} \
            -T {params.tmp} \
            2>&1 | tee {log}
        """
