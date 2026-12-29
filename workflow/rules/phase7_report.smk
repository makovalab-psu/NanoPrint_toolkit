# Phase 7: HTML report
# {date}_report.html, one self-contained page. Plots are drawn from small summaries of
# the results files (data/report/), never from the files themselves.


REPORT = f"{REPORT_DATE}_report.html"


def report_error_types():
    return ["basecall_error", "dtw_error"] + expand_error_types(["current_error", "modification"])


def report_plan():
    """Everything render_report.py needs to know: the run's settings, and for each genome
    its samples, pairs and summary files."""
    genomes = []
    for genome in GENOMES:
        samples = [rs for rs in RAW_SAMPLES if RAW_GENOME[rs] == genome]
        if not samples:
            continue
        base = f"data/report/{genome}"
        errors, reactivity = {}, {}
        for error_type in report_error_types():
            # Pairs on their own control; ^mod-pool variants stay in results/ only.
            pairs = [p for p in SAMPLES if PAIR_GENOME[p] == genome]
            errors[error_type] = {
                pair: [f"{base}/error/{error_type}/{name}.npz"
                       for name in REACTIVITY[error_type, pair]] for pair in pairs}
            reactivity[error_type] = {
                pair: f"{base}/reactivity/{error_type}/{pair}.npz" for pair in pairs}
        genomes.append({
            "name": genome,
            "fai": f"resources/genomes/{genome}.fa.fai",
            "table": f"results/{genome}/mapping_stats_table.csv",
            "samples": {rs: f"{base}/bam/{rs}.json" for rs in samples},
            "pairs": {p: list(RELATIONSHIPS[p]) for p in SAMPLES if PAIR_GENOME[p] == genome},
            "errors": errors,
            "reactivity": reactivity,
            "annotation": [
                {"feature": feature, "error_type": error_type, "window": feature_window(feature),
                 "files": {p: f"results/{genome}/annotation/{feature}/{error_type}/"
                              f"{feature_window(feature)}/{p}_average.txt.gz"
                           for p in SAMPLES if PAIR_GENOME[p] == genome}}
                for feature in FEATURES if genome in FEATURE_GENOMES[feature]
                for error_type in expand_error_types(FEATURE_ERRORS)],
            "natural": {rs: {"file": f"{base}/natural_modification/{rs}.json",
                             "codes": {code: name for name, code in natural_mod_names(rs).items()}}
                        for rs in NATURAL_MODS if RAW_GENOME[rs] == genome},
            "variants": {rs: f"results/{genome}/variants/{rs}.bed"
                         for rs in CONTROL_SAMPLES if RAW_GENOME[rs] == genome and CLAIR3_MODEL},
        })
    return {
        "genomes": genomes,
        "backends": MOD_BACKENDS,
        "threshold": MOD_THRESHOLD,
        "min_cov": MIN_COV,
        "settings": {
            "Minimum mapping quality": FILTER_MAPQ,
            "Minimum coverage, per strand": MIN_COV,
            "Modification calling": ", ".join(MOD_BACKENDS),
            "Calling threshold": MOD_THRESHOLD,
            "Fisher window": MOD_FISHER_LAG,
            "Observations kept per k-mer": MOD_MAX_OBS or "all",
            "Observations a k-mer needs": MOD_MIN_KMER_OBS,
            "Model outlier filter": f"{MOD_MAD} MAD",
            "Variant calling": (f"{os.path.basename(CLAIR3_MODEL)}, {PLOIDY}"
                                if CLAIR3_MODEL else "off"),
        },
    }


def report_inputs(wildcards):
    """Every file named in the plan."""
    files = []
    for g in report_plan()["genomes"]:
        files += [g["table"], *g["samples"].values(), *g["variants"].values()]
        files += [n["file"] for n in g["natural"].values()]
        for by_pair in g["errors"].values():
            files += [path for paths in by_pair.values() for path in paths]
        for by_pair in g["reactivity"].values():
            files += by_pair.values()
        for a in g["annotation"]:
            files += a["files"].values()
    return sorted(set(files))


rule report_sample:
    """One file pair (both strands) at the genome's fixed random positions."""
    input:
        for_values="results/{genome}/{folder}/{error_type}/{report_name}_for.txt.gz",
        rev_values="results/{genome}/{folder}/{error_type}/{report_name}_rev.txt.gz",
        genome="resources/genomes/{genome}.fa"
    output:
        sample=temp("data/report/{genome}/{folder}/{error_type}/{report_name}.npz")
    params:
        options=lambda wildcards: ("-f 4" if wildcards.folder == "reactivity" else
                                   f"-f {value_field(wildcards.error_type)} --min-cov {MIN_COV}")
    resources:
        mem_mb=1000
    log:
        "logs/report_sample/{genome}/{folder}/{error_type}/{report_name}.log"
    benchmark:
        "benchmarks/phase7/report_sample/{genome}/{folder}/{error_type}/{report_name}.tsv"
    wildcard_constraints:
        folder="error|reactivity",
        error_type=REACTIVITY_TYPE_CONSTRAINT,
        report_name=_one_of(sorted({*RAW_SAMPLES, *MOD_SCORES, *SAMPLES}))
    shell:
        """
        python3 workflow/scripts/report_sample.py \
            --forward {input.for_values} \
            --reverse {input.rev_values} \
            -g {input.genome}.fai \
            {params.options} \
            -o {output.sample} \
            2>&1 | tee {log}
        """


rule natural_mod_stats:
    """Per-modification summary of one control's bedMethyl."""
    input:
        bed="results/{genome}/natural_modification/{raw_sample}.bed.gz"
    output:
        stats=temp("data/report/{genome}/natural_modification/{raw_sample}.json")
    params:
        min_cov=MIN_COV
    log:
        "logs/natural_mod_stats/{genome}/{raw_sample}.log"
    benchmark:
        "benchmarks/phase7/natural_mod_stats/{genome}/{raw_sample}.tsv"
    shell:
        """
        python3 workflow/scripts/natural_mod_stats.py \
            -i {input.bed} \
            --min-cov {params.min_cov} \
            -o {output.stats} \
            2>&1 | tee {log}
        """


rule report_plan:
    """The plan as a file; on a command line it could exceed the system's limit."""
    output:
        plan=temp("data/report/plan.json")
    params:
        plan=lambda wildcards: report_plan()
    run:
        with open(output.plan, "w") as out:
            json.dump(params.plan, out)


rule html_report:
    """The report."""
    input:
        report_inputs,
        plan="data/report/plan.json"
    output:
        html=REPORT
    resources:
        mem_mb=3000
    log:
        "logs/html_report.log"
    benchmark:
        "benchmarks/phase7/html_report.tsv"
    shell:
        """
        python3 workflow/scripts/render_report.py \
            -p {input.plan} \
            -o {output.html} \
            2>&1 | tee {log}
        """
