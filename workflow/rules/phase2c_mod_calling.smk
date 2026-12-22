# Phase 2c: Modification rate, by sample comparison
#
# Each read is tested base by base against a k-mer signal model built from the
# CONTROL, and the value is the fraction of reads called modified. Method: Rembo
# (P2-seq preprint), test from Tombo's model_sample_compare - see mod_calling_common.py.
#
# Backends supply the per-read signal level; everything after that is shared:
#   uncalled4   dtw.current from the Uncalled4 BAM (default)
#   remora      Remora API on the same reads; also needs ^pod5 and ^remora-levels
#
# The control is scored against a model built from itself, so its reads are split in
# two by read name: the model uses half A and the control is scored on half B. The
# treated sample is scored on all reads.
#
# ^mod-threshold decides what counts as modified:
#   fpr<F>   the cutoff a fraction F of the held-out control reads exceed (fpr0.02)
#   p<P>     Gaussian p-value below P. p0.02 realised 3.5-4.6% on js4031, not 2%.
#
# Defaults are the js4031 sweep's choice (set uncalled4_q0_fisher1_fpr02) except the Fisher
# window, 0 since js4041: a window of 1 spreads each call to its neighbours and blurs the
# report's base specificity.
# mod_sweep.smk includes this file and shares the helpers below.

import shlex


def model_members(model):
    """Samples whose half-A reads build this model: a ^mod-pool's members, or the
    one control the model is named after."""
    return MOD_POOLS.get(model, [model])


def has_mod_input(backend, raw_sample):
    """True if this backend can score this sample."""
    return backend == "uncalled4" or raw_sample in POD5_PATHS


def mod_model_sets(backend, sample):
    """'matched' (the pair's own control), plus every pool that control belongs to."""
    return ["matched"] + [
        name for name, members in MOD_POOLS.items()
        if get_control(sample) in members
        and all(has_mod_input(backend, m) for m in members)]


# ----------------------------------------------------------------------------
# Output names -> (sample scored, model used)
# ----------------------------------------------------------------------------
# A rate depends on the model, so the BAM's name alone is not always enough:
#   {bam}                 a control, scored on its own model; or a treated BAM that
#                         has one control
#   {bam}_vs_{control}    a treated BAM with several controls, or one that is itself
#                         the control of another pair
#   {bam}_vs_{pool}       scored on a ^mod-pool model

def _mod_scores():
    scores = {}

    def add(name, raw_sample, model):
        if scores.setdefault(name, (raw_sample, model)) != (raw_sample, model):
            raise ValueError(f"Two modification files would both be named '{name}'. "
                             f"Rename one of the BAMs.")

    all_controls = {control for _, control in RELATIONSHIPS.values()}
    for rs in RAW_SAMPLES:
        if rs in all_controls:
            add(rs, rs, rs)
        controls = sorted({c for t, c in RELATIONSHIPS.values() if t == rs})
        plain = len(controls) == 1 and rs not in all_controls
        for control in controls:
            add(rs if plain else f"{rs}_vs_{control}", rs, control)
    for treated, control in RELATIONSHIPS.values():
        for pool, members in MOD_POOLS.items():
            if control in members:
                add(f"{treated}_vs_{pool}", treated, pool)
                add(f"{control}_vs_{pool}", control, pool)
    return scores


MOD_SCORES = _mod_scores()

MOD_SAMPLE_CONSTRAINT = _one_of(RAW_SAMPLES)
MOD_MODEL_CONSTRAINT = _one_of(list(RAW_SAMPLES) + list(MOD_POOLS))
MOD_THR_CONSTRAINT = r"(p|fpr)[0-9.eE-]+"


def modification_targets():
    return [f"results/{RAW_GENOME[rs]}/error/modification/{backend}/{name}_{strand}.txt.gz"
            for backend in MOD_BACKENDS
            for name, (rs, _) in MOD_SCORES.items()
            for strand in STRANDS]


# ----------------------------------------------------------------------------
# Rule inputs and arguments
# ----------------------------------------------------------------------------

def mod_inputs_for(raw_samples, backend, genome):
    """BAMs, indexes, FASTA and (remora) raw signal for one or more samples."""
    bams = [sample_bam(rs) for rs in raw_samples]
    inputs = {"bam": bams, "bai": [b + ".bai" for b in bams],
              "genome": f"resources/genomes/{genome}.fa"}
    if backend == "remora":
        inputs["pod5"] = [POD5_PATHS[rs] for rs in raw_samples]
        inputs["levels"] = REMORA_LEVELS
    return inputs


def mod_backend_args(wildcards, input):
    """Backend-specific arguments shared by the model and the calling script."""
    if wildcards.backend != "remora":
        return ""
    pod5 = [input.pod5] if isinstance(input.pod5, str) else input.pod5
    return (f"--pod5 {' '.join(shlex.quote(p) for p in pod5)} "
            f"--levels {shlex.quote(str(input.levels))}")


def half_to_score(raw_sample, model):
    """A sample that helped build the model is scored on the reads it held out."""
    return "B" if raw_sample in model_members(model) else "all"


def flank_arg(flank):
    """Model error-mask flank: default (k-1), off, or a number of bases."""
    return "" if flank == "default" else "--clean-flank -1" if flank == "off" else f"--clean-flank {flank}"


def threshold_args(threshold, null_hists):
    if threshold.startswith("fpr"):
        return f"--fpr {threshold[3:]} --null-hist {null_hists}"
    return f"--pval {threshold[1:]}"


def null_hist_files(backend, genome, model):
    """Held-out histograms of every model member, both strands: the null an fpr
    threshold is read from. Nothing for a p-value threshold."""
    if not MOD_THRESHOLD.startswith("fpr"):
        return []
    return [f"data/perbase_mod_null/{backend}/{genome}/{member}_vs_{model}_{strand}.hist.tsv"
            for member in model_members(model) for strand in STRANDS]


def mod_null_hists(wildcards):
    return null_hist_files(wildcards.backend, wildcards.genome,
                           MOD_SCORES[wildcards.mod_name][1])


# ----------------------------------------------------------------------------
# Rules
# ----------------------------------------------------------------------------

rule kmer_observations:
    """Signal levels of every k-mer, from the half-A reads of one control or of every
    member of a ^mod-pool. Streams the BAM to disk, so memory stays small and constant."""
    input:
        unpack(lambda wildcards: mod_inputs_for(
            model_members(wildcards.model), wildcards.backend, wildcards.genome))
    output:
        obs=temp("data/kmer_observations/{backend}/{genome}/{model}.obs")
    params:
        backend_args=mod_backend_args,
        max_obs=MOD_MAX_OBS,
        flank=flank_arg(MOD_FLANK)
    resources:
        mem_mb=4000
    log:
        "logs/kmer_observations/{backend}/{genome}/{model}.log"
    benchmark:
        "benchmarks/phase2c/kmer_observations/{backend}/{genome}/{model}.tsv"
    wildcard_constraints:
        model=MOD_MODEL_CONSTRAINT
    shell:
        """
        python3 workflow/scripts/kmer_observations.py \
            --backend {wildcards.backend} \
            -i {input.bam:q} \
            -g {input.genome} \
            {params.backend_args} \
            --half A \
            --max-obs-per-kmer {params.max_obs} \
            {params.flank} \
            -o {output.obs} \
            2>&1 | tee {log}
        """


rule kmer_signal_model:
    """Per-k-mer signal model (n, mean, SD), computed one k-mer at a time."""
    input:
        obs="data/kmer_observations/{backend}/{genome}/{model}.obs"
    output:
        model=temp("data/kmer_model/{backend}/{genome}/{model}.tsv")
    params:
        mad=MOD_MAD
    resources:
        mem_mb=2000
    log:
        "logs/kmer_model/{backend}/{genome}/{model}.log"
    benchmark:
        "benchmarks/phase2c/kmer_signal_model/{backend}/{genome}/{model}.tsv"
    wildcard_constraints:
        model=MOD_MODEL_CONSTRAINT
    shell:
        """
        python3 workflow/scripts/kmer_signal_model.py \
            -i {input.obs} \
            --mad {params.mad} \
            -o {output.model} \
            2>&1 | tee {log}
        """


rule perbase_mod_null:
    """Null distribution of the calling statistic: a model member's held-out reads
    scored against the model. Only needed for fpr thresholds."""
    input:
        unpack(lambda wildcards: mod_inputs_for(
            [wildcards.raw_sample], wildcards.backend, wildcards.genome)),
        model="data/kmer_model/{backend}/{genome}/{model}.tsv"
    output:
        hist=temp("data/perbase_mod_null/{backend}/{genome}/{raw_sample}_vs_{model}_{strand}.hist.tsv")
    params:
        backend_args=mod_backend_args,
        min_obs=MOD_MIN_KMER_OBS,
        scale=MOD_SCALE,
        fisher_lag=MOD_FISHER_LAG
    resources:
        mem_mb=4000
    log:
        "logs/perbase_mod_null/{backend}/{genome}/{raw_sample}_vs_{model}_{strand}.log"
    benchmark:
        "benchmarks/phase2c/perbase_mod_null/{backend}/{genome}/{raw_sample}_vs_{model}_{strand}.tsv"
    wildcard_constraints:
        model=MOD_MODEL_CONSTRAINT
    shell:
        """
        python3 workflow/scripts/perbase_mod_calls.py \
            --backend {wildcards.backend} \
            -i {input.bam:q} \
            -g {input.genome} \
            {params.backend_args} \
            -m {input.model} \
            -s {wildcards.strand} \
            --half B \
            --min-kmer-obs {params.min_obs} \
            --scale {params.scale} \
            --fisher-lag {params.fisher_lag} \
            --hist-out {output.hist} \
            2>&1 | tee {log}
        """


rule perbase_mod_calls:
    """Fraction of reads called modified at each position of one sample strand."""
    input:
        unpack(lambda wildcards: mod_inputs_for(
            [MOD_SCORES[wildcards.mod_name][0]], wildcards.backend, wildcards.genome)),
        model=lambda wildcards: (f"data/kmer_model/{wildcards.backend}/{wildcards.genome}/"
                                 f"{MOD_SCORES[wildcards.mod_name][1]}.tsv"),
        null=mod_null_hists
    output:
        calls="results/{genome}/error/modification/{backend}/{mod_name}_{strand}.txt.gz"
    params:
        backend_args=mod_backend_args,
        threshold_args=lambda wildcards, input: threshold_args(MOD_THRESHOLD, input.null),
        half=lambda wildcards: half_to_score(*MOD_SCORES[wildcards.mod_name]),
        min_obs=MOD_MIN_KMER_OBS,
        scale=MOD_SCALE,
        fisher_lag=MOD_FISHER_LAG
    resources:
        mem_mb=4000
    log:
        "logs/perbase_mod/{backend}/{genome}/{mod_name}_{strand}.log"
    benchmark:
        "benchmarks/phase2c/perbase_mod_calls/{backend}/{genome}/{mod_name}_{strand}.tsv"
    wildcard_constraints:
        mod_name=_one_of(MOD_SCORES)
    shell:
        """
        python3 workflow/scripts/perbase_mod_calls.py \
            --backend {wildcards.backend} \
            -i {input.bam:q} \
            -g {input.genome} \
            {params.backend_args} \
            -m {input.model} \
            -s {wildcards.strand} \
            --half {params.half} \
            {params.threshold_args} \
            --min-kmer-obs {params.min_obs} \
            --scale {params.scale} \
            --fisher-lag {params.fisher_lag} \
            -o {output.calls} \
            2>&1 | tee {log}
        """
