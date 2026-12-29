# Phase 1b: Mapping stats table
# results/{genome}/mapping_stats_table.csv, one row per BAM: reads, alignment and
# coverage (bam_stats.py) and the modification rate (modification_stats.py). Columns are
# defined at the top of those two scripts.

import json


def mapping_stats_targets():
    return [f"results/{genome}/mapping_stats_table.csv"
            for genome in GENOMES if genome in RAW_GENOME.values()]


def mod_score_for_table(raw_sample):
    """Name of the modification files that describe a sample. A control is scored on its
    own model, a treated sample on its control's. With several, the first pair in CONFIG
    decides; the table names the control used."""
    by_score = {score: name for name, score in MOD_SCORES.items()}
    if (raw_sample, raw_sample) in by_score:
        return by_score[raw_sample, raw_sample]
    return by_score[raw_sample, next(control for treated, control in RELATIONSHIPS.values()
                                     if treated == raw_sample)]


def mapping_stats_rows(genome):
    """One entry per sample, in CONFIG order: fixed columns, and the files to read."""
    rows = []
    for rs in RAW_SAMPLES:
        if RAW_GENOME[rs] != genome:
            continue
        pairs = [p for p in SAMPLES if rs in RELATIONSHIPS[p]]
        roles = [role for i, role in enumerate(("treated", "control"))
                 if any(RELATIONSHIPS[p][i] == rs for p in pairs)]
        score = mod_score_for_table(rs)
        rows.append({
            "columns": {"sample": rs, "genome": genome, "role": ";".join(roles),
                        "pairs": ";".join(pairs), "mapq_cutoff": FILTER_MAPQ,
                        "min_cov": MIN_COV, "mod_threshold": MOD_THRESHOLD,
                        "mod_control": MOD_SCORES[score][1]},
            "stats": [["", f"data/mapping_stats/{genome}/{rs}.json"]]
                     + [[f"_{backend}", f"data/modification_stats/{backend}/{genome}/{score}.json"]
                        for backend in MOD_BACKENDS]})
    return rows


rule bam_stats:
    """Read, alignment and coverage statistics of one BAM."""
    input:
        bam=sample_bam_input,
        bai=sample_bai_input
    output:
        stats=temp("data/mapping_stats/{genome}/{raw_sample}.json"),
        distributions=temp("data/report/{genome}/bam/{raw_sample}.json")
    params:
        min_cov=MIN_COV
    resources:
        mem_mb=lambda wildcards: 1500 + LONGEST_CONTIG[wildcards.genome] * 30 // 1000000
    log:
        "logs/bam_stats/{genome}/{raw_sample}.log"
    benchmark:
        "benchmarks/phase1b/bam_stats/{genome}/{raw_sample}.tsv"
    threads: 2
    shell:
        """
        python3 workflow/scripts/bam_stats.py \
            -i {input.bam:q} \
            --min-cov {params.min_cov} \
            -t {threads} \
            --distributions {output.distributions} \
            -o {output.stats} \
            2>&1 | tee {log}
        """


rule modification_stats:
    """Distribution of one sample's modification rate."""
    input:
        for_calls="results/{genome}/error/modification/{backend}/{mod_name}_for.txt.gz",
        rev_calls="results/{genome}/error/modification/{backend}/{mod_name}_rev.txt.gz"
    output:
        stats=temp("data/modification_stats/{backend}/{genome}/{mod_name}.json")
    params:
        min_cov=MIN_COV
    log:
        "logs/modification_stats/{backend}/{genome}/{mod_name}.log"
    benchmark:
        "benchmarks/phase1b/modification_stats/{backend}/{genome}/{mod_name}.tsv"
    wildcard_constraints:
        mod_name=_one_of(MOD_SCORES)
    shell:
        """
        python3 workflow/scripts/modification_stats.py \
            --forward {input.for_calls} \
            --reverse {input.rev_calls} \
            --min-cov {params.min_cov} \
            -o {output.stats} \
            2>&1 | tee {log}
        """


rule mapping_stats_table:
    """The table: one row per BAM aligned to this genome."""
    input:
        lambda wildcards: [path for row in mapping_stats_rows(wildcards.genome)
                           for _, path in row["stats"]]
    output:
        table="results/{genome}/mapping_stats_table.csv"
    params:
        rows=lambda wildcards: json.dumps(mapping_stats_rows(wildcards.genome)),
        tmp="data/mapping_stats/{genome}/rows.json"
    log:
        "logs/mapping_stats_table/{genome}.log"
    shell:
        """
        printf '%s' {params.rows:q} > {params.tmp}
        python3 workflow/scripts/mapping_stats_table.py \
            -s {params.tmp} \
            -o {output.table} \
            2>&1 | tee {log}
        rm {params.tmp}
        """
