# Shared helpers: sample lookups, input BAMs, name constraints, data/ clean-up.
#
# Two kinds of name:
#   raw_sample   one BAM. Names the error files.
#   sample       a treated/control pair. Names the reactivity files.
#
# Everything under data/ is temporary: declare it with temp(). 'snakemake --notemp'
# (nanoprint run --keep-all) keeps it. Everything under results/ is kept, and rules
# read from results/ wherever they can, so that a later addition to CONFIG does not
# have to rebuild files that data/ no longer holds.

import os
import re


def _one_of(names):
    return "|".join(re.escape(n) for n in names) or "NONE"


wildcard_constraints:
    genome=_one_of(GENOMES),
    raw_sample=_one_of(RAW_SAMPLES),
    sample=_one_of(SAMPLES),
    strand="for|rev",
    backend="uncalled4|remora"


def get_treatment(sample):
    """Treated BAM's sample name for a pair."""
    return RELATIONSHIPS[sample][0]


def get_control(sample):
    """Control BAM's sample name for a pair."""
    return RELATIONSHIPS[sample][1]


# Longest contig of each genome, for memory estimates.
LONGEST_CONTIG = {}
for _genome in GENOMES:
    with open(f"resources/genomes/{_genome}.fa.fai") as _fai:
        LONGEST_CONTIG[_genome] = max(int(line.split("\t")[1]) for line in _fai)


# Every BAM used as a control in some pair, in CONFIG order.
CONTROL_SAMPLES = [rs for rs in RAW_SAMPLES
                   if rs in {control for _, control in RELATIONSHIPS.values()}]


def sample_bam(raw_sample):
    """The reads every rule works on: the supplied BAM where it lies, or its
    MAPQ-filtered copy when ^filter-mapq is above 0."""
    if FILTER_MAPQ > 0:
        return f"data/filtered_bam/{RAW_GENOME[raw_sample]}/{raw_sample}.bam"
    return UNCALLED4_PATHS[raw_sample]


def sample_bam_input(wildcards):
    return sample_bam(wildcards.raw_sample)


def sample_bai_input(wildcards):
    return sample_bam(wildcards.raw_sample) + ".bai"


# temp() deletes files, not the folders they were in.
onsuccess:
    shell("if [ -d data ]; then find data -depth -type d -empty -delete; fi")
