# NanoPrint toolkit

Chemical footprinting of DNA with nanopore sequencing. NanoPrint compares reads from a
treated sample with reads from an untreated control, position by position, and reports
where the treatment changed the reads. Four measures are compared:

| Measure | Meaning |
|---|---|
| `basecall_error` | error probability from the basecaller's quality scores |
| `dtw_error` | deviation of the measured current from the pore model |
| `current_error` | the measured current |
| `modification` | share of reads in which a base is called modified, against a signal model of the control |

Reactivity is treated minus control. Around this the pipeline adds read and coverage
statistics, profiles around features, per-read tables for chosen regions, natural
methylation and variants in the controls, and an HTML report.

## Workflow

| Step | Command | Where |
|---|---|---|
| 1 | `nanoprint preprocess` | GPU machine: pod5 files to an Uncalled4-aligned BAM |
| 2 | (by hand) | gather BAMs, merge barcodes, copy to the analysis server |
| 3 | `nanoprint config` | set up an output folder |
| 4 | `nanoprint dry-run` | list the jobs |
| 5 | `nanoprint run` | run, or write a SLURM script with `--slurm` |
| optional | `sweep config / dry-run / run` | compare modification-calling settings, then rerun step 3 with the chosen set |

Every command prints its options with `-h`.

## Setup

    mamba env create -f environment.yml
    conda activate nanoprint
    export PATH=/path/to/NanoPrint_toolkit/bin:$PATH

Use mamba: conda's older solver can take a very long time on this environment. uncalled4 is
compiled during the install, which works on Linux but not with Apple's compiler, so run the
pipeline on a Linux machine. pod5 is installed from PyPI on purpose (the comments in
`environment.yml` explain both). dorado (for preprocess) and clair3 (for variants) are installed
separately. `nanoprint config` warns about anything the run will need that it cannot find.

## Step 1: preprocess

    nanoprint preprocess -i pod5_dir/ -g genome.fa -o sample.bam -p 16 -m MODEL

Basecalls with dorado, aligns with minimap2, filters, and aligns the signal with Uncalled4.

- `-m` has no default; choose the modification models for the organism. Bacteria:
  `'sup@v5.2.0,4mC_5mC,6mA'`. Mammals: `sup,5mCG_5hmCG`. The help lists more, and the
  syntax rules. Try the string on one pod5 file first; a bad one fails at once.
- Keep `-q` at 0 and set the mapping-quality cutoff in step 3 instead.
- `--keep-all` keeps each step's output, and a rerun with the same `-o` resumes from it.
- Barcoded runs: add `-k KIT`, then split with `nanoprint demux -i all.bam -s sheet.tsv -o dir/`
  (sheet: barcode, sample; barcodes with the same sample are pooled).

## Step 3: config

    nanoprint config -t treated.bam -c control.bam -g genome.fa -o run1/
    nanoprint config -f pairs.tsv -g genome.fa plasmid.fa -o run1/

| Option | Purpose |
|---|---|
| `-f` | table with columns sample, treatment, control |
| `-g` | genome FASTA(s); each BAM is matched to the one it was aligned to |
| `--annotations` | table: bed, n_windows, window_size (profile width each side = n_windows x window_size) |
| `--single-molecule` | table: name, chr, start, end (1-based, inclusive) |
| `--mod-settings` | modification-calling settings file |
| `--mod-max-obs` | observations kept per k-mer (default 1000) |
| `--remora-backend`, `--remora-levels` | add Remora, given a pod5 folder and ONT's k-mer level table |
| `--clair3-variant-caller`, `--ploidy` | call variants in the controls; with no model folder, prints which model to get |

Tables may use tabs or commas, with or without a header. The folder gets a copy of the
workflow, genomes and BED files, plus CONFIG (every setting; see `CONFIG.example`),
`mod_settings.tsv` and `manifest.txt` (command, git commit, tool versions). Rerun config to
change settings; finished results are kept.

## Steps 4 and 5: dry-run and run

    nanoprint dry-run -o run1/
    nanoprint run -o run1/ --cores 16 --mem-max 64
    nanoprint run -o run1/ --slurm --cores 16 --time 72:00:00

- `--mem-max` (GB) limits the memory jobs use together.
- `--keep-all` keeps the intermediate files in `data/`, otherwise deleted at the end.
- `--slurm` writes `submit_nanoprint.sh` for Roar Collab. The account line is left blank:
  fill it in and switch the partition to `sla-prio` to use an allocation.
- Rerunning the same command resumes; finished jobs are skipped.

## Sweep

    sweep config -o run1/ [-t table.tsv]
    sweep dry-run -o run1/
    sweep run -o run1/

Runs modification calling with each set of a table, side by side, on a configured folder.
The default table is `workflow/sweeps/mod_sweep_default.tsv`. Results are in
`run1/sweep/tables/<table>/summary.tsv`, and `run1/sweep/settings/<set>.tsv` holds each set
as a settings file for `nanoprint config --mod-settings`.

## Settings

`workflow/mod_settings_default.tsv` lists the modification-calling settings with their
defaults and options: `mapq` 0, `threshold` fpr0.02, `fisher_lag` 0, `mad` 15, `max_obs`
1000, `min_kmer_obs` 30, `flank` default, `scale` sd, `min_cov` 10. Copy it, edit the values,
and pass the copy to `--mod-settings`; a copy may list only the settings it changes.

## Output folder

    {date}_report.html     open this first
    results/{genome}/      the results
    data/                  intermediate files; safe to delete
    resources/ logs/ benchmarks/ sweep/ workflow/
    CONFIG  mod_settings.tsv  manifest.txt  Snakefile

Inside `results/{genome}/` (`{strand}` is `for` or `rev`; `{backend}` is `uncalled4`, or
`remora` when configured):

| Path | Content |
|---|---|
| `mapping_stats_table.csv` | one row per BAM: reads, lengths, quality, alignment error, depth, breadth, modification rate overall and per base |
| `error/<measure>[/{backend}]/{bam}_{strand}.txt.gz` | per position: chr, pos, base, coverage, value, then extra columns (below) |
| `reactivity/<measure>[/{backend}]/{pair}_{strand}.txt.gz` | chr, pos, base, treated minus control; 999999 / -999999 = missing in control / treated |
| `reactivity/.../{pair}_{strand}.bigwig` | the same, for IGV, without the missing markers |
| `annotation/{set}/<measure>/up_down_step/{pair}_average.txt.gz` | mean profile around features; `_single_feature` has one row per feature |
| `single_molecule/{region}/<measure>/{bam}.txt.gz` | one row per read and position in the region |
| `natural_modification/{control}.bed.gz`, `.bigwig` | methylation called by dorado, counted with modkit; controls only |
| `variants/{control}.vcf.gz`, `.bed`, `.bigbed` | clair3 variants; controls only |

Extra columns of the error files: quantiles over reads (0.25, 0.75, 0.025, 0.975) for
basecall error, DTW error and current, which also have the mean square in column 10 (DTW
reactivity uses it). Modification files have reads called modified, mean z and mean |z|.
Positions are 1-based and the base is from the forward strand. Coverage below `min_cov` on
a strand gives no reactivity.

In annotation and single-molecule files, distance 0 is the feature's first base in its own
direction, and strand `+` means reads from the feature's own (coding) strand, `-` the
template strand.

## Report

One HTML file that works offline: automatic checks, mapping and coverage, whether
modification calling worked, base specificity (mean reactivity and bias at A, C, G, T),
reactivity distributions and agreement between pairs, feature profiles, error
distributions, natural modification, variants, and a guide to the files.

## For developers

`CLAUDE.md` explains how the code is organised. Tests, none needing real data:

    python3 workflow/tests/test_mod_calling.py
    python3 workflow/tests/test_bam_stats.py
    python3 workflow/tests/test_features.py
    python3 workflow/tests/test_report.py

`docs/devnotes.md` is the history before the js4041 rewrite (Dec 2026).
