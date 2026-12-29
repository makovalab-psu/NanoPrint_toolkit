# NanoPrint development notes, Jan 2026 to Nov 2026 (before the js4041 rewrite)

> **History, not a description of the current pipeline.** This was `claude.md` until js4041
> (Dec 2026). The pipeline it describes took pod5, FASTQ or BAM input (`^r`), split files by
> chromosome, made significance-filtered bigWigs, density windows and R plots, and wrote to
> `data/`, `tables/` and `plots/`. All of that was replaced; see the README and CLAUDE.md.
>
> What is still worth reading here: why scripts that survived work the way they do. Search for
> the script's name. The notes on `Map_reads.sh`'s tag allowlist, `nanoprint preprocess`,
> `perbase_signal_deviation.py` (decoding Uncalled4 tags), the modification-calling method, the
> Remora level table, `conda activate` in batch jobs, and `head` under `pipefail` all still apply.

## Overview

NanoPrint_toolkit is a Snakemake-based pipeline for analyzing **chemical footprinting data** from Oxford Nanopore long-read sequencing. It processes raw sequencing reads through alignment, per-base error quantification, and reactivity calculation (treatment minus control).

## Key Concepts

- **Per-base error**: Error rate at each genomic position, calculated from aligned reads
- **Reactivity**: Difference between treatment and control per-base error rates
- **Parallelization**: Data is split by chromosome for efficient parallel processing
- **Raw samples**: Individual treatment/control FASTQ/BAM files processed in phases 1-2
- **Relationship samples**: Combined sample names used in phases 3-5 outputs

## Configuration

### CONFIG File Format

The pipeline is configured via a CONFIG file with prefix notation:

| Prefix | Description | Example |
|--------|-------------|---------|
| `^g` | Genome file (in resources/genomes/) | `^g test_genome.fa` |
| `^f` | Feature file (in resources/features/) | `^f g4Discovery.bed` |
| `^a` | Window size for mean reactivity | `^a 1000` |
| `^w` | Window size for density calculation | `^w 1000000` |
| `^s` | Significance threshold (0-4; multiple lines allowed) | `^s 2` |
| `^r` | Relationship: Sample, Treatment, Control | `^r SampleName Treatment.bam Control.bam` |
| `^u` | Relationship whose inputs are already Uncalled4-aligned | `^u SampleName Treatment_uncalled4.bam Control_uncalled4.bam` |
| `^t` | Temporary directory (auto-deleted) | `^t data/aligned_reads` |
| `^filter-mapq` | Minimum MAPQ of the alignment filter (default 0; 10 or 20 for whole genomes) | `^filter-mapq 20` |
| `^mod-calls` | Direct modification calling backend (`uncalled4`, `remora`; one line each) | `^mod-calls uncalled4` |
| `^pod5` | Raw signal for a `^u` sample (remora backend) | `^pod5 Sample_uncalled4 /path/pod5` |
| `^remora-levels` | ONT k-mer level table; required with `^mod-calls remora` | `^remora-levels /path/9mer_levels_v1.txt` |
| `^mod-pool` | Pooled control model: name, then control raw_samples | `^mod-pool CTRL_pool ctrl1 ctrl2` |
| `^per-read` | Per-read, per-nucleotide table (`uncalled4`, `remora`, `mod-calls`); off by default | `^per-read mod-calls` |

Extensions are automatically stripped from all file values.

### Generating the Snakefile

```bash
./workflow/scripts/CONFIG.sh -i CONFIG -o Snakefile
```

This parses CONFIG and generates a Snakefile with:
- Hardcoded wildcard lists (GENOMES, FEATURES, etc.)
- RELATIONSHIPS dict mapping sample → (treatment, control)
- `rule all` with expand() for all target outputs

## Wildcards

| Wildcard | Phase | Description |
|----------|-------|-------------|
| `{genome}` | All | Reference genome name |
| `{raw_sample}` | 1-2 | Individual treatment/control sample |
| `{raw_sample_a}`, `{raw_sample_b}` | 2 | Samples for correlation |
| `{sample}` | 3-5 | Relationship sample name (output prefix) |
| `{treatment_sample}`, `{control_sample}` | 3, 5 | Raw sample names for inputs |
| `{strand}` | 2-5 | `for` or `rev` |
| `{chr}` | 3-5 | Chromosome (from checkpoints) |
| `{size}` | 4 | Window size |
| `{sig}` | 4 | Significance threshold level |
| `{feature}` | 5 | Feature name |
| `{alignment}` | 1 | `aligned_reads` or `filtered_alignments` |

## Sample Flow

```
CONFIG Relationship:
^r  Hsap_HG002_LCL  Hsap_HG002_LCL_Mn04.bam  Hsap_HG002_LCL_CTRL.bam
    └─ {sample}     └─ {treatment_sample}     └─ {control_sample}
                    └────────────────────────────────────────────┘
                              These are {raw_sample} values

Phases 1-2: Process EACH raw sample independently
┌─────────────────────────────────────────────────────────────────┐
│  Hsap_HG002_LCL_Mn04 → perbase_error/Hsap_HG002_LCL_Mn04_for.txt.gz
│  Hsap_HG002_LCL_CTRL → perbase_error/Hsap_HG002_LCL_CTRL_for.txt.gz
└─────────────────────────────────────────────────────────────────┘

Phases 3-5: Combine using {sample} from relationship
┌─────────────────────────────────────────────────────────────────┐
│  treatment: Hsap_HG002_LCL_Mn04 ─┐
│                                  ├→ reactivity/Hsap_HG002_LCL_for_chr1.txt.gz
│  control:   Hsap_HG002_LCL_CTRL ─┘
└─────────────────────────────────────────────────────────────────┘
```

## Input File Flexibility

Phase 0/1 rules use `find_raw_reads()` and `has_pod5()` to detect input format.
Paths come from `RAW_PATHS` (generated by CONFIG.sh from `^r` and `^u` lines — absolute or relative paths):
- If path ends in `.pod5` or is a directory containing `.pod5` files (recursive via `os.walk`) → pod5 mode
- Otherwise → standard FASTQ/BAM mode (path used directly)
- Pod5 mode triggers Phase 0 (Dorado basecalling + Uncalled4 alignment) automatically
- No need to specify input type in CONFIG; detected from the path at runtime

`^u` is the exception: it is declared, not detected. Those inputs are already
Uncalled4-aligned, CONFIG.sh records them in `UNCALLED4_PATHS`, and phases 0 and 1
are skipped entirely for them (see the `^u` dev note at the end of this file).

## Pipeline Phases

### Phase 0: Pod5 Raw Data Processing (new, Jun 2026)
- Only active when the path in `RAW_PATHS` for a sample is a pod5 file or directory
- `dorado_basecall`: pod5 → `data/basecalled/{sample}.bam` (with `--emit-moves` for move tables)
- `uncalled4_align`: filtered_alignments BAM + pod5 → `data/uncalled4/{genome}/{sample}.bam` (BAM, all strands)
  (BAM must have dorado mv/ts tags; Map_reads.sh preserves them via samtools fastq -T + minimap2 -y)
- `uncalled4_convert_tsv`: uncalled4 BAM → `data/uncalled4_tsv/{genome}/{sample}_{strand}.tsv`
  (strand pre-filtered with samtools, then `uncalled4 convert` extracts DTW columns; no re-alignment)
- The Uncalled4 BAM is the primary input for per-base error when pod5 is present

### Phase 1: Mapping & QC (Steps 1-5)
- Calculate read statistics (N50, Q50, total bases)
- Map reads to reference genome with minimap2
- When pod5 input: `find_raw_reads()` returns `data/basecalled/{sample}.bam` to trigger dorado
- Filter alignments (mapped primary alignments at MAPQ >= `^filter-mapq`, default 0; unmapped,
  secondary and supplementary always removed)
- Generate alignment statistics and histograms

### Phase 2: Per-base Error (Steps 6-8)
- Calculate per-base error rates (strand-specific)
- Input: `data/uncalled4/{genome}/{sample}.bam` when pod5 available; filtered BAM otherwise
- Split files by chromosome (for parallelization)
- Correlate per-base error between samples via random subsampling

### Phase 2b: Per-base Signal Deviation (new, Jun 2026; BAM-direct since Sep 2026)
- Active when `has_signal()` — pod5 (`^r`) or a supplied Uncalled4 BAM (`^u`)
- `perbase_signal_deviation`: reads `dtw.model_diff` straight out of the Uncalled4 BAM via
  uncalled4's own decoder, groups by (chr, pos), computes mean deviation, four quantiles and
  mean squared deviation per position, looks up nucleotide from reference FASTA
- Strand is selected in memory with `-s for|rev`; no strand-filtered BAM copy, no TSV
- `uncalled4_convert_tsv` is no longer on this path (see the dev note at the end of this file)
- Output: `data/perbase_signal/{genome}/{sample}_{strand}.txt.gz` — 10 columns: columns 1-5
  match perbase_error (chr, pos, nt, cov, mean), then Q25, Q75, Q025, Q975, and
  mean(dtw.model_diff^2) in column 10 (normalized^2)
- Split by chromosome: `data/perbase_signal_by_chr/` (via `split_signal_by_chr_{genome}` rules)

### Phase 3: Reactivity (Step 9)
- Calculate reactivity: treatment_error - control_error
- Operates per-chromosome for parallel processing

### Phase 3b: Signal Reactivity (new, Jun 2026)
- Calculate signal reactivity: treatment_deviation - control_deviation
- Reuses `Calculate_reactivity.sh`, called with `-f 10` to select the mean squared deviation
  column from the 10-column perbase_signal format (phase 3 uses the default `-f 5`)
- Output: `data/signal_reactivity/{genome}/{sample}_{strand}_{chr}.txt.gz`

### Phase 4: Output Formats (Steps 10-14)
- Convert reactivity to bedGraph format with significance thresholds
- Calculate reactive nucleotide density in genomic windows
- Calculate mean reactivity in genomic windows (from `^a` sizes)
- Convert bedGraph to bigWig format
- Merge chromosome-split files back together

### Phase 4b: Signal Output Formats (new, Jun 2026)
- Same structure as Phase 4 but for signal reactivity data
- Output paths: `data/signal_bg/`, `data/signal_bw_merged/`, `data/signal_bw_mean_merged/`
- Reuses `react_to_bg.sh`, `bg_to_bw.sh`, `Merge_bigwig.sh`, `react_mean_bg.sh`

### Phase 5: Feature Annotation (Steps 15-18)
- Split feature BED files by chromosome
- Calculate signal around genomic features (TSS, etc.)
- Merge and average annotations

### Phase 6: IGV Export (Optional)
- Generate strand-split BAMs for IGV visualization (enabled by `^igv-bam`)
- Create BAM indices and coverage bigWig files (enabled by `^igv-bigwig`)

### Phase 7: Summary Tables & Plots
- Compile per-sample read statistics into a single CSV table
- Compile per-sample alignment statistics into a single CSV table
- Generate 5-panel histogram PDFs (Read Length, MAPQ, Insertion, Deletion, Coverage)
- Compute pairwise Spearman/Pearson correlations and heatmap PDF
- Plot mean coverage, per-base error, and reactivity around genomic features

## Dependencies

Install via conda:
```bash
conda env create -f environment.yml
conda activate nanoprint
```

- samtools, minimap2, seqtk (alignment)
- bedtools, UCSC tools (bedGraphToBigWig, bigWigToBedGraph)
- gawk, bc, python3
- R with ggplot2, dplyr

## Directory Structure

```
CONFIG                   # User configuration file
Snakefile                # Auto-generated by CONFIG.sh
data/                    # Pipeline outputs
  aligned_reads/         # Raw mapped reads
  filtered_alignments/   # Quality-filtered BAMs
  perbase_error/         # Per-base error calculations
  perbase_error_by_chr/  # Split by chromosome
  reactivity/            # Treatment - control
  bg/                    # bedGraph files
  bw/                    # bigWig files
  bw_merged/             # Merged bigWig files
  windows/               # Density calculations
  annotations/           # Feature annotations
raw_data/                # Input FASTQ/BAM files
resources/
  genomes/               # Reference genomes (.fa)
  features/              # Feature BED files
tables/                  # Summary statistics and QC tables
  read_stats/            # Per-sample read statistics (input for Phase 7)
  alignment_stats/       # Per-sample alignment statistics (input for Phase 7)
  correlation/           # Per-sample-pair raw correlation data
  perbase_error_correlation/  # Summarized pairwise correlation tables
  read_stats_table.csv   # Aggregated read stats (Phase 7 output)
  alignment_stats_table.csv  # Aggregated alignment stats (Phase 7 output)
plots/                   # Publication-quality PDF figures (Phase 7)
  histograms/            # 5-panel histogram PDFs by alignment type
  perbase_error_correlation/  # Pairwise correlation heatmaps
  annotations_averaged/  # Feature annotation line plots
workflow/
  scripts/               # Shell scripts including CONFIG.sh
  rules/                 # Snakemake rule files (phases 1-7)
```

## Usage

1. Create CONFIG file with your samples and settings
2. Generate Snakefile: `./workflow/scripts/CONFIG.sh -i CONFIG -o Snakefile`
3. Run pipeline: `snakemake --cores <N>`

Or use individual scripts directly (see README for documentation).

---

## Development Notes

### Checkpoint Removal (Jan 2026)

The original workflow used Snakemake checkpoints (`split_perbase_by_chr`, `split_features_by_chr`) to dynamically determine chromosome wildcards at runtime. This caused issues:
- Could not generate DAG diagram before running
- `MissingInputException` errors when checkpoint outputs didn't match expected inputs
- Fragile dependency resolution

**Solution: Marker file + direct dependency pattern**

Instead of checkpoints, chromosome wildcards are now hardcoded at CONFIG.sh generation time:

1. **CONFIG.sh extracts chromosomes**:
   - `CHROMOSOMES` dict: from genome `.fai` files (`cut -f1`)
   - `FEATURE_CHROMOSOMES` dict: from BED column 1 (`cut -f1 | sort -u`), filtered to only chromosomes present in the genome

2. **Split rules output marker files**:
   ```python
   rule split_features_by_chr:
       output:
           done="resources/features/{feature}_by_chr/.done"
       shell:
           """
           python3 workflow/scripts/Split_by_chr.sh ...
           touch {output.done}
           """
   ```

3. **Downstream rules depend on `.done` marker, reference split files via `params`**:
   ```python
   rule annotate_features:
       input:
           feature_done="resources/features/{feature}_by_chr/.done",
           ...
       params:
           bed="resources/features/{feature}_by_chr/{feature}_{chr}.bed.gz"
       shell:
           "annotate_features.sh -b {params.bed} ..."
   ```

**Important**: Do NOT use "passthrough rules" that declare split files as `output` and just run `test -f`. Snakemake 8.x deletes output files before executing a rule, so the `test -f` will always fail. Instead, split files must be referenced via `params` (not tracked by Snakemake) with `.done` as the real dependency.

For phase 2 (perbase error), per-genome split rules in `genome_specific_rules.smk` declare all chromosome files as direct outputs, avoiding this issue entirely.

### Bash 3.2 Compatibility

macOS ships with bash 3.2 (due to GPL licensing). CONFIG.sh must avoid:
- **Associative arrays** (`declare -A`) - use parallel arrays instead
- **`mapfile`** - use `$(command)` with word splitting instead

Example workaround:
```bash
# Instead of associative arrays:
declare -a GENOME_CHR_NAMES=()
declare -a GENOME_CHR_VALUES=()
GENOME_CHR_NAMES+=("$genome")
GENOME_CHR_VALUES+=("$chrs")
```

### BED File Format

Feature BED files must be **BED6 format** with strand in **column 6** (not column 4):
```
chrom  start  end  name  score  strand
[0]    [1]    [2]  [3]   [4]    [5]
```

The `annotate_features.sh` script reads strand from `fields[5]`.

### File Path Conventions

Per-base error split files follow this structure:
```
data/perbase_error_by_chr/{genome}/{raw_sample}_{strand}/{raw_sample}_{strand}_{chr}.txt
```

BedGraph files (phase 4) are at:
```
data/bg/{genome}/{sample}_{strand}_{chr}.bg
```
(Note: NOT `data/bg_by_chr/` - this was a bug that was fixed)

### Chunk-Based Memory Management in annotate_features.sh (Feb 2026)

The `annotate_features.sh` script previously loaded entire per-base error files into memory, causing excessive memory usage for large chromosomes (~750MB+ for human chr1).

**Solution: Two-pass chunk-based processing with sliding window cache**

The script now requires a genome index file (`-g <genome.fai>`) and uses 100kb chunks:

**Pass 1: Split inputs into bin temp files (single read through each file)**
- Reads chromosome name from first line of treatment file (column 1)
- Looks up chromosome size from `.fai` file
- Splits each input file into 100kb bins based on position:
  - `bin_idx = position // 100000`
  - No data duplication between bins
- Creates temp files: `tmp/{treatment,control,reactivity}/bin_N.txt`, `tmp/features/bin_N.bed`

**Pass 2: Process features with sliding cache**
- Features are processed bin-by-bin in sorted order
- `ChunkCache` class keeps max 2 adjacent bins loaded at once
- For each feature:
  1. Calculate window span needed: `[ref_pos - window_span, ref_pos + window_span]`
  2. Determine which bins are needed (max 2 for boundary cases)
  3. Cache loads/unloads bins as needed
  4. Process windows using merged data from loaded bins

**Memory bound**: ~600KB max (2 bins × 3 files × 100kb) vs ~750MB+ previously

**Snakemake rule change**: `phase5_annotate_features.smk` now passes `fai="resources/genomes/{genome}.fa.fai"` to the script via `-g {input.fai}`

```python
# Sliding window example:
# Feature at position 98,000 needs data from 88,000 to 108,000
# - Bin 0 covers [0, 100000) → needed
# - Bin 1 covers [100000, 200000) → needed
# Cache loads both bins, processes feature, continues
```

### Single-Pass Averaging in average_feature_annotation.sh (Feb 2026)

The `average_feature_annotation.sh` script originally used a chunking approach that created individual files for each (distance, sample, strand) combination, then processed each file separately. This caused two problems:

**Bug**: Negative distance values (e.g., `-9990`) created filenames starting with `-`, causing awk redirection errors:
```
fatal: cannot redirect to '.../chunks/-9990_Treatment_rev.txt': Operation not permitted
```

**Performance**: With ~80,000 unique keys (±10,000 distances × 2 samples × 2 strands) and 100M+ input records:
- Created thousands of temp files
- Spawned thousands of awk subprocesses in a bash loop
- Massive I/O overhead

**Solution: Single-pass awk with associative arrays**

The script now uses a single awk invocation that:
1. Reads all input data in one pass
2. Accumulates sums using composite keys: `distance SUBSEP sample SUBSEP strand`
3. Outputs averages at the end
4. Pipes directly to sort and gzip

```bash
gunzip -c "$INPUT" | awk '
BEGIN { FS = "\t"; OFS = "\t" }
NR == 1 { next }
{
    key = $1 SUBSEP $5 SUBSEP $6
    sum_cov[key] += $2
    sum_err[key] += $3
    count[key]++
    if ($4 != "") { sum_react[key] += $4; react_count[key]++ }
}
END {
    print "Distance\tCoverage\tPerbase_error\tReactivity\tSample\tStrand"
    for (key in count) { ... output averages ... }
}
' | { read -r header; echo "$header"; sort -t$'\t' -k1,1n -k5,5 -k6,6; } | gzip -c > "$OUTPUT"
```

**Performance impact:**
- No temp files (eliminates I/O bottleneck)
- Single process (eliminates subprocess overhead)
- Memory: ~3-5MB for 80,000 keys (trivial)
- Runtime: seconds/minutes vs potentially hours

### Reactivity coverage threshold is PER STRAND (js4026, Aug 2026)

`Calculate_reactivity.sh` defaults to `COV_THRESHOLD=10` and drops any position where
treatment or control is below it:

```awk
if (cov_t >= cov && cov_c >= cov) { reactivity = err_t - err_c; print ... }
```

The coverage column it tests is **per strand** — `perbase_error.sh` strand-filters the BAM
before `mpileup` — so a sample at Nx total depth is roughly N/2x here. A 20x sample sits
right at the cut, and a 10x sample loses nearly everything. Long reads make coverage
strongly autocorrelated along the genome, so it fails in blocks rather than smoothly:
some chromosomes/strands keep a handful of positions and others keep none, in which case
line 145 writes a valid 0-row gzip.

Two consequences, the second easy to miss:
- Files that come out **empty** at low depth are the visible symptom.
- Files that come out **non-empty** at moderate depth are silently truncated to the
  positions that happened to clear the cut. That subset is coverage-biased, and it biases
  toward looking cleaner than the data is, because the discarded positions are the noisy
  low-coverage ones.

Now configurable: `config.get("reactivity_cov_threshold", 10)` in both `calculate_reactivity`
and `calculate_signal_reactivity` (same key for both — they are subtracted position-by-position
downstream, so filtering them differently would compare mismatched position sets). Default is
unchanged. Pass `--config reactivity_cov_threshold=0` for any run that needs to characterise
behaviour AT low coverage; filter afterwards in R, where the threshold can be varied instead
of baked in.

Note `perbase_error` and `perbase_signal` apply no coverage filter — only reactivity does.

### Special Marker Values in Reactivity Files

Phase 3 (`Calculate_reactivity.sh`) outputs special marker values for positions missing data:
- `999999` = position missing in control file
- `-999999` = position missing in treatment file

**How downstream steps handle these markers:**

| Phase | Rule | Script | Handling |
|-------|------|--------|----------|
| 4 | `reactivity_to_bedgraph` | `react_to_bg.sh` | **Explicit filter** (line 97): `awk '$4 != 999999 && $4 != -999999'` |
| 4 | `reactivity_density` | `react_dens.sh` | Implicit - input is already filtered bedGraph |
| 4 | `bedgraph_to_bigwig` | `bg_to_bw.sh` | Implicit - input is already filtered bedGraph |
| 4 | `merge_density` | `Merge_density.sh` | No filtering needed - concatenates filtered data |
| 4 | `merge_bigwig` | `Merge_bigwig.sh` | No filtering needed - concatenates filtered data |
| 5 | `annotate_features` | `annotate_features.sh` | **Explicit skip** in Python: `if react == 999999 or react == -999999: continue` |
| 5 | `merge_annotations` | `Merge_annotations.sh` | No filtering needed - concatenates |
| 5 | `average_annotations` | `average_feature_annotation.sh` | No filtering needed - averages filtered data |

**Key points:**
1. Two explicit filter points: `react_to_bg.sh` (line 97) and `annotate_features.sh` (embedded Python)
2. All downstream scripts receive pre-filtered data
3. Windows with no valid reactivity data output empty string for reactivity column

### Significance Level 0 — All Data (Feb 2026)

Adding `^s 0` to CONFIG produces unfiltered bigWig files containing all reactive positions (both positive and negative reactivity, excluding only the 999999/-999999 missing-data markers).

**Behaviour by rule:**

| Rule | Sig=0 behaviour |
|------|----------------|
| `reactivity_to_bedgraph` | Unchanged — always outputs all data; when null distribution is empty (no negative values), skips R threshold computation and writes a simplified header |
| `bedgraph_to_bigwig` | Passes `-p 0` to `bg_to_bw.sh`, which strips the header and writes all positions verbatim |
| `reactivity_density` | **Not run** — density counts significant positions by definition; `wildcard_constraints: sig="[1-4]"` prevents routing, and `DENSITY_SIG_LEVELS` in the Snakefile excludes "0" from density targets |

**Generated variables in Snakefile:**
- `SIG_LEVELS` — all levels from CONFIG including "0" (used for bigWig targets)
- `DENSITY_SIG_LEVELS = [s for s in SIG_LEVELS if s != "0"]` — used for density targets

**Output paths for sig=0:**
- BigWig: `data/bw_merged/{genome}/significance_threshold_0/{sample}_{strand}.bw`
- No `data/windows_merged/…/significance_threshold_0/…` files are created

### Snakemake Benchmarking (Feb 2026)

All 18 rules (excluding the lightweight `feature_chr_file` passthrough) have `benchmark:` directives to track resource usage.

**Benchmark output format (TSV):**
- `s` - Wall clock time (seconds)
- `h:m:s` - Human-readable time
- `max_rss` - Maximum resident set size (memory in MB)
- `max_vms` - Maximum virtual memory size (MB)
- `io_in` / `io_out` - I/O read/write (MB)
- `mean_load` - Mean CPU load
- `cpu_time` - Total CPU time (seconds)

**Benchmark directory structure:**
```
benchmarks/
├── phase1/
│   ├── genome_faidx/{genome}.tsv
│   ├── read_stats/{raw_sample}.tsv
│   ├── map_reads/{genome}/{raw_sample}.tsv
│   ├── filter_alignments/{genome}/{raw_sample}.tsv
│   ├── alignment_stats/{genome}/{raw_sample}.tsv
│   └── histograms/{alignment}/{genome}/{raw_sample}.tsv
├── phase2/
│   ├── perbase_error/{genome}/{raw_sample}_{strand}.tsv
│   └── split_perbase_by_chr/{genome}/{raw_sample}_{strand}.tsv
├── phase3/
│   └── calculate_reactivity/{genome}/{sample}_{strand}_{chr}.tsv
├── phase4/
│   ├── reactivity_to_bedgraph/{genome}/{sample}_{strand}_{chr}.tsv
│   ├── reactivity_density/{genome}/{sample}_{strand}_{chr}_{size}_{sig}.tsv
│   ├── merge_density/{genome}/{sample}_{strand}_{size}_{sig}.tsv
│   ├── bedgraph_to_bigwig/{genome}/{sample}_{strand}_{chr}_{sig}.tsv
│   └── merge_bigwig/{genome}/{sample}_{strand}_{sig}.tsv
├── phase5/
│   ├── split_features_by_chr/{feature}.tsv
│   ├── annotate_features/{genome}/{feature}/{sample}_{strand}_{chr}.tsv
│   ├── merge_annotations/{genome}/{feature}/{sample}_{strand}.tsv
│   └── average_annotations/{genome}/{feature}/{sample}_{strand}.tsv
└── phase7/
    ├── correlation/{genome}/{raw_sample_a}_vs_{raw_sample_b}_{strand}.tsv
    ├── summarize_correlation/{genome}.tsv
    ├── summary_histogram_plot/{alignment}/{genome}/{raw_sample}.tsv
    ├── plot_annotation/{genome}/{feature}/{sample}.tsv
    ├── alignment_stats_table.tsv
    └── read_stats_table.tsv
```

**Resource-intensive rules to monitor:**
- `map_reads` - minimap2 alignment (hours for large datasets)
- `perbase_error` - full BAM processing per strand
- `annotate_features` - feature annotation with chunk-based memory management

### Genome-Specific Rules Generation (Feb 2026)

The `split_perbase_by_chr` rule needs to declare all chromosome output files at DAG build time, but different genomes have different chromosome sets. Snakemake's output blocks are evaluated at parse time before wildcards are resolved, so `CHROMOSOMES[wildcards.genome]` cannot be used in output declarations (unlike input functions like `get_density_chr_files`).

**Problem**: A generic rule with `{genome}` wildcard cannot dynamically determine its outputs based on the genome.

**Solution: Per-genome rule generation**

CONFIG.sh now generates `genome_specific_rules.smk` in the base directory (not tracked by git) containing one `split_perbase_by_chr_{genome}` rule per genome:

```python
# Auto-generated in genome_specific_rules.smk
rule split_perbase_by_chr_chicken_v23:
    input:
        error="data/perbase_error/chicken.v23/{raw_sample}_{strand}.txt.gz"
    output:
        [wrap_output("perbase_error_by_chr", f) for f in
         expand("data/perbase_error_by_chr/chicken.v23/{{raw_sample}}_{{strand}}/{{raw_sample}}_{{strand}}_{chr}.txt.gz",
                chr=CHROMOSOMES["chicken.v23"])]
    # ... shell section with genome hardcoded
```

**Key points:**
1. Each genome gets its own rule with the genome name hardcoded (not a wildcard)
2. Rule names use underscores instead of dots: `split_perbase_by_chr_chicken_v23` (dots replaced with `_`)
3. The chromosome list is specific to each genome from CHROMOSOMES dict
4. `genome_specific_rules.smk` is included by the Snakefile and regenerated each time CONFIG.sh runs
5. The generic `split_perbase_by_chr` rule was removed from `phase2_perbase_error.smk`

**Why not other approaches:**
- **Input functions for outputs**: Not supported by Snakemake - outputs must be determinable at parse time
- **ALL_CHROMOSOMES union**: Fails if genomes have different chromosome sets (missing files cause errors)
- **Marker file + passthrough rule**: Adds complexity with extra rules that just verify files exist

### Split_by_chr.sh Rewritten in Python (Feb 2026)

The chromosome-splitting script was rewritten from bash/awk to pure Python after two classes of bugs:

**Bug 1: macOS BSD awk silently drops output files** during parallel Snakemake execution. Affects both pipe-based (`print | "gzip > file"`) and direct file redirection (`print > file`). Non-deterministic — different chromosomes fail on different runs.

**Bug 2: Snakemake 8.x deletes output files before executing a rule.** The original `feature_chr_file` passthrough rule declared split files as `output` and ran `test -f` to verify them. Snakemake deleted the file before running the test, so it always failed. This was the actual cause of the persistent `test -f` failures — not filesystem sync issues.

**Split_by_chr.sh solution:**

The script (`workflow/scripts/Split_by_chr.sh`) now has a `#!/usr/bin/env python3` shebang and uses only Python — no awk, no bash `gzip`, no shell loops. It writes gzipped output directly via `gzip.open()`.

```python
# Core logic — single pass, writes .gz files directly
opener = gzip.open if compressed else open
files = {}
with opener(input_path, "rt") as fh:
    for line in fh:
        chr_name = line.split("\t", 1)[0]
        if chr_name not in files:
            files[chr_name] = gzip.open(f"{out_prefix}{chr_name}.{ext}.gz", "wt")
        files[chr_name].write(line)
for f in files.values():
    f.flush()
    f.close()
```

**Snakemake rule solution:**

Removed the `feature_chr_file` passthrough rule entirely. `annotate_features` now depends on `.done` as input and references the `.bed.gz` file via `params` (not tracked by Snakemake, so it won't be deleted):

```python
rule annotate_features:
    input:
        feature_done="resources/features/{feature}_by_chr/.done",  # dependency
        ...
    params:
        bed="resources/features/{feature}_by_chr/{feature}_{chr}.bed.gz",  # not managed by Snakemake
```

**Key points:**
- All file I/O is Python — no awk or bash subprocesses involved
- `gzip.open("wt")` writes compressed output directly (no intermediate uncompressed files)
- Handles unsorted input (non-contiguous chromosome blocks) correctly
- Output directory is cleaned before splitting to prevent stale file interference
- Same CLI interface (`-i`, `-d`, `-h`) — Snakemake rules call with `python3 workflow/scripts/Split_by_chr.sh`
- **Never use passthrough rules** (declare file as output + `test -f`) in Snakemake 8.x — use `.done` marker + `params` instead

### Temporary File Management (Feb 2026)

The workflow generates many intermediate files that can consume significant disk space. A configurable temporary file system was implemented using Snakemake's `temp()` wrapper.

**CONFIG syntax:**

Add `^t` prefix lines to mark directories as temporary:
```
^t  data/aligned_reads
^t  data/bg
^t  data/bw
^t  data/windows
^t  data/annotations
^t  data/annotations_merged
```

**How it works:**

1. **CONFIG.sh parses `^t` lines** and generates:
   - `TEMP_DIRS` list in Snakefile
   - `TEMP_OUTPUTS` dict mapping output keys to boolean
   - `wrap_output(key, path)` helper function

2. **Rule files use `wrap_output()`** to conditionally wrap outputs:
   ```python
   output:
       bam=wrap_output("aligned_reads_bam", "data/aligned_reads/{genome}/{raw_sample}.bam")
   ```

3. **Snakemake's `temp()`** automatically deletes files after all downstream rules complete

**Configurable behavior:**
- Adding a `^t` line marks that directory's files as temporary
- Removing the `^t` line keeps those files (no deletion)
- No `^t` lines = all intermediate files kept (original behavior)

**Output keys mapped to directories:**

| Key | Directory | Rule(s) |
|-----|-----------|---------|
| `aligned_reads_bam` | `data/aligned_reads` | `map_reads` |
| `uncalled4_tsv` | `data/uncalled4_tsv` | `uncalled4_convert_tsv` |
| `perbase_error_by_chr` | `data/perbase_error_by_chr` | `split_perbase_by_chr` |
| `reactivity` | `data/reactivity` | `calculate_reactivity` |
| `bg` | `data/bg` | `reactivity_to_bedgraph` |
| `windows` | `data/windows` | `reactivity_density` |
| `bw` | `data/bw` | `bedgraph_to_bigwig` |
| `annotations` | `data/annotations` | `annotate_features` |
| `annotations_merged` | `data/annotations_merged` | `merge_annotations` |

**Protected files (never temporary):**
- `data/filtered_alignments/` - Quality-filtered BAMs (user-requested)
- `data/perbase_error/` - Final per-base error (non-split)
- `data/bw_merged/` - Final merged bigWig
- `data/windows_merged/` - Final merged density
- `data/annotations_averaged/` - Final averaged annotations
- `results/igv/` - IGV export files (user-facing outputs)
- `tables/` - All QC tables
- `logs/` and `benchmarks/` - Always preserved

### Phase 6: IGV Export (Feb 2026)

Phase 6 generates IGV-ready files from aligned BAMs. Controlled by two boolean flags in CONFIG:
- `^igv-bam`: Strand-split BAMs + indices
- `^igv-bigwig`: Coverage bigWig files for each strand-split BAM

**Variable-length CONFIG prefixes:**

The original CONFIG.sh parser extracted prefixes as exactly 2 characters (`${line:0:2}`). This was changed to `${line%%[[:space:]]*}` to support multi-character prefixes like `^igv-bam`. The values extraction was updated correspondingly from `${line:2}` to `${line#"$prefix"}`. This is fully backward-compatible with existing 2-character prefixes.

**Rules (in `workflow/rules/phase6_igv.smk`):**

| Rule | Description | Key command |
|------|-------------|-------------|
| `igv_split_bam` | Split BAM by strand | `samtools view -b -h {-F 0x10|-f 0x10}` |
| `igv_index_bam` | Create BAM index | `samtools index` |
| `igv_coverage_bigwig` | Coverage bigWig | `bedtools genomecov -ibam -bg` + `bedGraphToBigWig` |

**IGV source mapping:**

```python
IGV_SOURCE_DIRS = {
    "all_alignments": "data/aligned_reads",
    "filtered_alignments": "data/filtered_alignments",
}
```

The `{igv_source}` wildcard maps to different input directories. An input function `get_igv_source_bam()` resolves the source BAM path at runtime.

**Output structure:**
```
results/igv/
├── all_alignments/{genome}/{raw_sample}_{strand}.bam[.bai|.bw]
└── filtered_alignments/{genome}/{raw_sample}_{strand}.bam[.bai|.bw]
```

**Conditional targets in rule all:**

IGV targets use inline conditional lists:
```python
expand(...) if IGV_BAM else [],
expand(...) if IGV_BIGWIG else [],
```

These are generated by CONFIG.sh based on whether `^igv-bam` / `^igv-bigwig` flags are present.

**Empty BAM handling:**

`igv_coverage_bigwig` checks for reads with `samtools view | head -1 | grep -q .` before generating coverage. If the BAM is empty (no reads mapped to that genome for that strand), it creates an empty placeholder file instead of failing on `bedGraphToBigWig`.

### SLURM Batch Script Generator (Feb 2026)

`workflow/scripts/SLURM_CONFIG.sh` generates a ready-to-submit SLURM batch script for the Penn State Roar cluster. It automates resource estimation so users don't have to guess wall time.

**Usage:**
```bash
./workflow/scripts/SLURM_CONFIG.sh --env nanoprint --cores 16 --alloc open
sbatch 20260217_submit_nanoprint.sh
```

**Arguments:**

| Flag | Default | Description |
|------|---------|-------------|
| `--env` | (required) | Conda environment name or path |
| `-i` | `./Snakefile` | Input Snakefile |
| `-o` | `YYYYMMDD_submit_nanoprint.sh` | Output batch script |
| `--alloc` | `open` | Allocation ID |
| `--cores` | `8` | Cores (8 GB/core on standard partition) |
| `--slog` | `YYYYMMDD_slurm_logs` | SLURM log directory |

**How it works:**

1. Runs `snakemake --dry-run --quiet` and parses the job count summary table
2. Reads benchmark averages from `workflow/run_data/benchmark_summary.txt`
3. For each rule, takes the **max** of bench03 (human HG002) and bench04 (chicken.v23) averages as a conservative estimate; also tracks peak RSS per rule
4. Computes: `(total_serial_time / cores) * 1.2` safety margin, rounded up to next hour, capped at 14 days
5. Prints a **memory summary**: rule with peak RSS, minimum cores needed at 8 GB/core, and a WARNING if `--cores` is insufficient
6. Resolves `--env` to an absolute conda prefix (accepts a name or a path) and fails here if it cannot
7. Generates sbatch script with `module load anaconda`, `export PATH=<prefix>/bin:$PATH`, a preflight that
   asserts the interpreter and imports, and `snakemake --cores $SLURM_NTASKS`.
   **Not `conda activate`** — see the dev note at the end of this file for why it cannot work in a batch job

**Partition auto-selection:**
- `--alloc open` → `#SBATCH --partition=open` (free queue, no `--account`)
- `--alloc <id>` → `#SBATCH --partition=sla-prio` + `#SBATCH --account=<id>`

**Roar cluster details (from ROAR_pdfs/):**
- Partitions: `open` (free), `basic` (4 GB/core), `standard` (8 GB/core), `himem` (20 GB/core), `sla-prio` (paid allocations)
- Max wall time: 14 days (normal QOS)
- Conda: `module load anaconda` works interactively, but **`conda activate` does NOT work in a
  batch script** — it is a shell function that is undefined there and fails silently. Use
  `export PATH="<env_prefix>/bin:$PATH"`; see the dev note at the end of this file
- Single-node jobs: `--nodes=1 --ntasks=<cores>` (Snakemake is shared-memory parallel)

**Benchmark data:**

`workflow/run_data/benchmark_summary.txt` contains per-rule timing, peak memory, and CPU load from two runs:
- `benchmarks03/` = hg002v1.1_MATERNAL_chrY_chrM genome (human HG002, large dataset, 1663 benchmark files)
- `benchmarks04/` = chicken.v23 genome (Chicken Fibroblast, medium dataset, 1077 benchmark files)

Table columns (pipe-delimited markdown, 11 data columns per benchmark run):
```
| Rule | bench03 Total | n | bench03 Avg | bench03 PeakRSS | bench03 AvgLoad |
        bench04 Total | n | bench04 Avg | bench04 PeakRSS | bench04 AvgLoad |
```

awk column positions (1-indexed, leading empty field from first `|`):
- `$5` = bench03 Avg, `$6` = bench03 PeakRSS, `$7` = bench03 AvgLoad
- `$10` = bench04 Avg, `$11` = bench04 PeakRSS, `$12` = bench04 AvgLoad

- **PeakRSS**: max `max_rss` across all jobs for that rule, in MB (e.g. `"32189MB"`). Parsed by `rss_to_mb()` which strips the `MB` suffix. May be `"-"` for very fast rules where the OS sampling interval missed the process.
- **AvgLoad**: mean CPU load across all jobs (>100% = multithreaded). Informational only; not used for estimation.
- Notable memory peaks: `merge_bigwig` ~32 GB, `bedgraph_to_bigwig` ~18 GB, `map_reads` ~24 GB

The script parses times with `time_to_seconds()` and RSS with `rss_to_mb()`, both using `bc`.

**Key design decisions:**
- Uses manual argument parsing (not `getopts`) for long option support (`--env`, `--alloc`, `--cores`, `--slog`)
- Parallel arrays for bash 3.2 compatibility (same pattern as CONFIG.sh)
- SBATCH header built as a variable to avoid blank lines when `--account` is omitted
- Falls back to 48-hour default if benchmark file is missing

### map_reads: Threading and Memory (Feb 2026)

minimap2 requires ~12–16 GB RAM to index and map against a human-sized genome (~3.1 GB). On the Penn State Roar `standard` partition (8 GB/core), a single-core job is insufficient and will be killed by the Linux OOM killer mid-run, producing a truncated SAM that causes `samtools sort` to fail with `[E::sam_parse1] SEQ and QUAL are of different length`.

**Fixes applied:**

1. **`Map_reads.sh`**: minimap2 now pipes directly to `samtools sort` instead of writing an intermediate SAM file. This eliminates a ~100 GB temp file and the associated I/O buffer memory pressure. A `-t <threads>` flag was added (defaults to `1`); `samtools sort` receives the same value via `-@`.

2. **`phase1_mapping_qc.smk`**: `map_reads` rule declares `threads: 8`. This tells Snakemake to reserve 8 cores per job, giving 64 GB on Roar's standard partition — well above the minimap2 peak.

**OOM kill symptoms to recognise:**
```
line 72: 539084 Killed    minimap2 ...
[E::sam_parse1] SEQ and QUAL are of different length
samtools sort: truncated file. Aborting
```

**SLURM memory guidance for map_reads:**
- `standard` partition: request ≥ 2 cores (16 GB) for small genomes, ≥ 8 cores (64 GB) for human
- `himem` partition (20 GB/core): 1–2 cores sufficient for human genome

### Mean Reactivity in Genomic Windows (Feb 2026)

Three new phase 4 rules compute mean reactivity in genomic windows, controlled by the `^a` CONFIG prefix (e.g., `^a 1000` for 1000bp windows). This is distinct from the density rules (`^w`/`^s`) which count significant positions.

**Rules:**

| Rule | Input | Output | Script |
|------|-------|--------|--------|
| `mean_reactivity_bedgraph` | reactivity `.txt.gz` + `.fai` | `data/bg_mean/{genome}/window_size_{mean_size}/{sample}_{strand}_{chr}.bg` | `react_mean_bg.sh` |
| `merge_mean_bedgraph` | per-chr mean BGs + `.fai` | `data/bg_mean_merged/{genome}/window_size_{mean_size}/{sample}_{strand}.bg` | `Merge_density.sh` (reused) |
| `mean_bedgraph_to_bigwig` | merged mean BG + `.fai` | `data/bw_mean_merged/{genome}/window_size_{mean_size}/{sample}_{strand}.bw` | `mean_bg_to_bw.sh` |

**Scripts:**

- `react_mean_bg.sh`: Decompresses reactivity, filters 999999/-999999 markers, converts to bedGraph, uses `bedtools makewindows` + `bedtools map -o mean` to compute mean per window. No significance filtering.
- `mean_bg_to_bw.sh`: Simple bedGraph-to-bigWig conversion (sort + `bedGraphToBigWig`). No significance header parsing needed.
- `Merge_density.sh`: Reused as-is for chromosome-order concatenation.

**CONFIG.sh changes:**
- `^a` prefix parsed into `MEAN_WINDOW_SIZES` array
- `TEMP_OUTPUTS["bg_mean"]` added for `data/bg_mean` temp support
- `rule all` targets conditional on `MEAN_WINDOW_SIZES` being non-empty

### Bash Arithmetic Post-Increment with set -e (Feb 2026)

`((var++))` is a silent killer under `set -euo pipefail`. The post-increment operator returns the **old** value as the expression result. When `var` starts at 0:

```bash
set -euo pipefail
merged_count=0
((merged_count++))   # evaluates to ((0)) → exit code 1 → script dies
```

**Symptom:** A merge script (`Merge_density.sh`, `Merge_bigwig.sh`) processes exactly the first chromosome and then exits with non-zero status. The log shows one successful `+` line followed by no further output.

**Affected scripts:** `Merge_density.sh` (line 131) and `Merge_bigwig.sh` (line 176) both had this bug. Fixed Feb 2026.

**Fix:** Use plain arithmetic assignment, which always exits 0:
```bash
merged_count=$((merged_count + 1))   # correct — assignment always succeeds
```

**Alternatives that also work:**
- `((++merged_count))` — pre-increment, evaluates to new value (≥1 when starting from 0)
- `((merged_count += 1))` — evaluates to new value
- `((merged_count++)) || true` — suppress exit code (less readable)

**Rule of thumb:** Avoid bare `(( ))` expressions as statements under `set -e` unless you are certain the expression value will always be non-zero. Prefer `var=$((expr))` for counters.

### Read_stats.sh: N50/Q50 Always Zero — awk String Comparison Bug (Feb 2026)

`workflow/scripts/Read_stats.sh` consistently returned `0` for both N50 and Q50 for all input files (FASTQ and BAM paths).

**Root cause: awk array key comparison is lexicographic, not numeric**

The max-finding loops iterate over associative array keys with `for (l in len_hist)`. In BSD awk (macOS default), array keys are strings, and comparing a string to a number uses **lexicographic ordering** under POSIX rules. This causes `max_len` to be set to the lexicographically largest key, not the numerically largest.

Example with read lengths `{5000, 12000, 9500}`:
- `"9500" > "5000"` → true (lexicographic: `"9" > "5"`)
- `"12000" > "9500"` → **false** (lexicographic: `"1" < "9"`)
- Result: `max_len = 9500`, skipping all reads ≥ 10,000 bp

The downward traversal loop then starts at the wrong point. For typical ONT data where N50 > 10,000 bp, the cumulative sum from 9,500 down to 1 never reaches `half_bp`, so `n50` stays `0`.

The identical bug affected `max_qual` for Q50. For modern ONT data (Q15–Q25), any bin starting with digit `"9"` (e.g., bin 90 = Phred 9.0) beats bin `"200"` (Phred 20.0) lexicographically. The loop starts at the wrong bin, accumulates only bases from Q0–Q9 (a tiny fraction), and `q50` stays `0`.

**Note:** This bug may not appear on Linux (where gawk is the default `awk`), since gawk treats numeric array keys as numeric strings for comparison.

**Fix:** Force numeric coercion with `+ 0` in all four max-finding comparisons (FASTQ N50, FASTQ Q50, BAM N50, BAM Q50):

```awk
# Before (string comparison — wrong)
if (l > max_len) max_len = l

# After (numeric comparison — correct)
if (l + 0 > max_len) max_len = l + 0
```

**Rule of thumb:** Never rely on `>` / `<` comparisons when iterating awk array keys with `for (k in arr)` — always use `k + 0` to force numeric comparison.

### merge_bigwig OOM Kill — Sort Eliminated (Feb 2026)

`Merge_bigwig.sh` was OOM-killed on large genomes at the `sort` step (previously line 186):

```
workflow/scripts/Merge_bigwig.sh: line 186: 233999 Killed    sort -k1,1 -k2,2n "$MERGED_BG" > "$SORTED_BG"
```

**Root cause:** The script converted per-chromosome bigWigs to bedGraph, concatenated them into one large file, then sorted the entire merged bedGraph before passing it to `bedGraphToBigWig`. For a human genome this means sorting hundreds of millions of lines in memory.

**Why the sort is unnecessary:**

1. The merge loop (`while read ... done < "$GENOME_FAI"`) already concatenates chromosomes in FAI order.
2. Each per-chromosome `.bw` was itself created by `bedGraphToBigWig`, which requires sorted input — so `bigWigToBedGraph` on those files yields position-sorted output per chromosome.
3. `bedGraphToBigWig` only requires that records within each chromosome are position-sorted and that all records for a chromosome are contiguous — both conditions are already met.

**Fix:** Removed the `sort` step entirely. `MERGED_BG` is passed directly to `bedGraphToBigWig`. The `SORTED_BG` temp file is no longer created.

### Phase 7: Summary Tables & Plots (Mar 2026)

Phase 7 aggregates pipeline outputs into human-readable CSV tables and publication-quality PDFs. All 6 rules live in `workflow/rules/phase7_summary_tables_plots.smk`.

**Rules and scripts:**

| Rule | Script | Output |
|------|--------|--------|
| `read_stats_table` | `read_stats_table.sh` | `tables/read_stats_table.csv` |
| `alignment_stats_table` | `alignment_stats_table.sh` | `tables/alignment_stats_table.csv` |
| `summary_histogram_plot` | `Plot_summary_histograms.R` | `plots/histograms/{alignment}/{genome}/{raw_sample}_histograms.pdf` |
| `correlation` | `Correlation.sh` | `tables/correlation/{genome}/{raw_sample_a}_vs_{raw_sample_b}_{strand}.txt` |
| `summarize_correlation` | `Summarize_correlation.R` | `tables/perbase_error_correlation/{genome}/Pairwise_correlation_table.csv` + heatmap PDF |
| `plot_annotation` | `Plot_annotation.R` | `plots/annotations_averaged/{genome}/{feature}/{sample}.pdf` |

**Key design decisions:**

1. **`correlation` rule moved from phase2 → phase7**: Benchmark path changed from `benchmarks/phase2/correlation/` to `benchmarks/phase7/correlation/`. `SLURM_CONFIG.sh` is unaffected — it matches by rule name, which is unchanged.

2. **`summary_histogram_plot` decoupled from `Make_histograms.sh`**: The `-p` flag (PDF generation) was removed from `Make_histograms.sh` to eliminate the R dependency from phase 1. PDFs are now generated in phase 7 by `Plot_summary_histograms.R`, which reads the `.txt` histogram files produced by phase 1. Five panels (RL, MAPQ, INS, DEL, COV) in a 2×3 grid at 6×7 inches.

3. **Weighted winsorization in `Plot_summary_histograms.R`**: To clip outlier bins without expanding histogram data into individual rows, the script computes cumulative fractions from sorted `(value, count)` pairs to find the q01 and q99 bounds, then re-bins into 50 equal-width bins using `cut()`.

4. **`summarize_correlation` input function**: Because the `summarize_correlation` rule output has a `{genome}` wildcard but the input must expand over all `RAW_SAMPLES` combinations, a helper function is required:
   ```python
   def get_correlation_files_for_summary(wildcards):
       return expand(
           "tables/correlation/{genome}/{raw_sample_a}_vs_{raw_sample_b}_{strand}.txt",
           genome=wildcards.genome,
           raw_sample_a=RAW_SAMPLES, raw_sample_b=RAW_SAMPLES,
           strand=["for", "rev"]
       )
   ```
   For-strand and rev-strand data are pooled per sample pair before computing Spearman and Pearson correlations.

5. **`plot_annotation` strand handling**: The annotation data's internal `Strand` column (BED feature strand: `+`/`-`) is averaged away via `group_by(Distance, Sample, Genome_strand) %>% summarise(...)`. Only `Genome_strand` (forward/reverse, derived from the filename) determines the line type in the 3-panel plot (solid = forward, dotted = reverse). Colors: Treatment = black, Control = grey50.

### Pod5 / Uncalled4 Signal Analysis (Jun 2026)

Pod5 input mode was added in js4016. The pipeline detects pod5 automatically at runtime — no CONFIG flag required. The full signal analysis chain:

```
raw_data/{sample}/          (pod5 files)
    ↓ dorado_basecall (phase 0)
data/basecalled/{sample}.bam               ← dorado mv/ts/pi/sp/ns tags (move table) + MM/ML (mod calls)
    ↓ map_reads (phase 1) — samtools fastq -T "MM,ML,MN,mv,ts,pi,sp,ns,fn,BC,RG,qs" | minimap2 -y (preserves tags)
data/aligned_reads/{genome}/{sample}.bam   ← reference-aligned AND still has mv + MM/ML tags
    ↓ filter_alignments (phase 1) — samtools view preserves all tags by default
data/filtered_alignments/{genome}/{sample}.bam
    ├─→ perbase_error (phase 2)            ← standard error track (unchanged)
    └─→ uncalled4_align (phase 0)          ← needs aligned BAM with mv tags intact
data/uncalled4/{genome}/{sample}.bam       ← compact BAM with all DTW tags
    ├─→ perbase_error (phase 2)            ← replaces filtered BAM as input when pod5 present
    ├─→ perbase_signal_deviation (phase 2b) ← reads the DTW tags DIRECTLY (see the
    │                                         dev note at the end of this file); one
    │                                         strand per call via -s
    └─→ uncalled4_convert_tsv (phase 0)    ← OPTIONAL SIDE BRANCH, nothing consumes it.
         ↓                                   Kept for small datasets, locus inspection
data/uncalled4_tsv/{genome}/{sample}_{strand}.tsv   (-R) and generating test oracles.
                                             Request it by name; it is not built otherwise.

data/perbase_signal/{genome}/{sample}_{strand}.txt.gz
         ↓ split_signal_by_chr (genome_specific_rules.smk)
data/perbase_signal_by_chr/{genome}/{sample}_{strand}/{chr}.txt.gz
    ↓ calculate_signal_reactivity (phase 3b)
data/signal_reactivity/{genome}/{sample}_{strand}_{chr}.txt.gz
    ↓ signal_reactivity_to_bedgraph → signal_bedgraph_to_bigwig → merge_signal_bigwig (phase 4b)
data/signal_bw_merged/{genome}/significance_threshold_{sig}/{sample}_{strand}.bw
```

**Uncalled4 command syntax** (confirmed from js4004/Snakefile + official docs):
```bash
# Step 1 — signal alignment (slow; run once per sample):
# --bam-in must be an aligned BAM (with @SQ header) that STILL HAS the dorado mv/ts/pi/sp/ns tags.
# Map_reads.sh preserves these via: samtools fastq -T "MM,ML,MN,mv,ts,pi,sp,ns,fn,BC,RG,qs" | minimap2 -y -a ...
# Use data/filtered_alignments/ (samtools view keeps all tags; the tags are already in aligned_reads).
# Do NOT pass data/basecalled/ (unaligned BAM — no @SQ header → pysam ValueError).
uncalled4 align --bam-in <filtered_alignments.bam> --ref <fa> --reads <pod5> -p <threads> -o <out.bam>

# Step 2 — TSV extraction (fast format conversion; run once per strand):
#   pre-filter to one strand first: samtools view -b -h [-F 0x10 | -f 0x10] uncalled4.bam > strand.bam
uncalled4 convert --bam-in <strand.bam> -p <threads> \
    --tsv-out <out.tsv> \
    --tsv-cols "dtw.current,dtw.current_sd,dtw.start,dtw.length,dtw.model_diff,dtw.base"
```

`uncalled4 align` BAM and TSV outputs are mutually exclusive (one per invocation).
`uncalled4 convert` reads an existing uncalled4 BAM and writes TSV without re-running
signal alignment — use this to avoid running the expensive align step twice.

**Uncalled4 TSV key column:**
- `dtw.model_diff` (renamed to `dtw_model_diff` after loading): **observed − model** normalized
  current. Computed in `tracks.py:212–213` as `np.array(self.current) - self.seq.current`, where
  `dtw.current[i]` is the mean of raw signal samples assigned to reference position `i` by DTW
  (`aln.hpp:104`: `current[i] = seg.sum() / seg.size()`) and `seq.current[i]` is the pore model's
  predicted mean for the k-mer at that position (`seq.hpp:374`: `model.current.mean[kmer[i]]`).
  Both are in normalized pA units. Positive = observed signal **higher** than model; negative =
  observed signal **lower** than model. Sign is consistent across treatment/control so the
  reactivity calculation (treatment − control) is unaffected.
  NOTE: the CLAUDE.md previously stated "model − observed" — this was incorrect.
- `dtw.base`: **NOT a valid uncalled4 layer** — causes `ValueError: Invalid layer "dtw.base"` in
  current uncalled4 versions (js4016, 2026-06-23). Do NOT include in `--tsv-cols`.
  `perbase_signal_deviation.py` falls back to pysam FASTA lookup for nucleotide identity.
- Column names for chromosome/position vary by uncalled4 version: `ref`/`seq_name`/`chr`
  and `pos`/`seq_pos`/`ref_pos` — `perbase_signal_deviation.py` handles all variants.
- `-p` (processes) defaults to **1** in uncalled4 — always pass `-t {threads}` from Snakemake.

**Dorado model config:**
- Default model: `dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2` — pinned exact model with CpG
  5mC/5hmC calling enabled (see "CpG modification calling by default" below)
- Override with `^dorado-model <model>` in CONFIG, or `-m` for `nanoprint preprocess`.
  `sup,5mCG_5hmCG` restores chemistry auto-selection; `sup` restores the old mod-free behaviour
- Dorado must be installed separately (not on conda): https://github.com/nanoporetech/dorado/releases

**Uncalled4 installation:**
```bash
pip install setuptools==69.5.1   # REQUIRED first — newer setuptools breaks uncalled4 build
pip install uncalled4
pip install "pod5" "pyarrow>=14,<20"
```

**pod5/pyarrow deadlock — the `pyarrow<20` pin is no longer satisfiable (js4007, 2026-03-25;
revisited js4026, 2026-08-24):**
`lib-pod5 >=0.3.33` + `pyarrow >=20` deadlocked inside uncalled4's C extension during POD5
signal reading. Hangs indefinitely — no error message, no crash, no exit.

The recorded fix was to pin `pyarrow<20`. **That fix no longer applies.** `lib-pod5==0.3.10`
is not on PyPI (only 0.3.35, 0.3.36, 0.3.39), and current `pod5` requires `pyarrow >=20`, so
`pip install "pyarrow>=14,<20"` alongside `pod5` cannot resolve. A clean env built for js4026
lands on pyarrow 22. The earlier claim here that "pinning `pyarrow<20` is sufficient regardless
of which pod5 version is installed" is now false and has been removed.

Whether the deadlock still reproduces on current versions is **untested** — it was never hit in
js4026, which reads DTW tags out of existing Uncalled4 BAMs (`uncalled4 convert`) and never
opens a pod5. The next run that actually reads POD5 signal is the test. Watch for uncalled4
sitting near 0% CPU with a stalled output file; per the diagnosis notes below, near-zero CPU on
the *main* uncalled4 process is normal (workers do the DTW), so check the child processes and
whether the output BAM is still growing before concluding it is hung. If it completes normally,
delete this note and the one in `environment.yml`.

**Dorado — directory input requires `--recursive` (js4016, 2026-06-23):**
`dorado basecaller <model> <dir>` does NOT recurse into subdirectories by default. Sequencer
output directories always have pod5 files in a subdirectory (e.g. `pod5_pass/`). Without
`--recursive`, dorado reports "Failed to determine sequencing chemistry from data" and exits.
`Dorado_basecall.sh` now detects directory input and adds `--recursive` automatically.

**Dorado — GPU resource constraint (js4016, 2026-06-23):**
Each dorado job grabs ALL available GPUs. Running two jobs simultaneously on a 2-GPU node
causes CUDA out-of-memory. Fix: add `resources: gpu=1` to the `dorado_basecall` Snakemake rule
and run with `--resources gpu=1` to serialize dorado jobs:
```bash
snakemake --cores 8 --resources gpu=1
```

**Uncalled4 — `--bam-in` needs an aligned BAM WITH dorado mv tags preserved (js4016, 2026-06-23):**
`uncalled4 align --bam-in` requires BOTH a reference-aligned BAM (with `@SQ` header) AND the
dorado `mv/ts/pi/sp/ns` tags. Two errors were encountered while finding the right fix:
- `Counter({'Missing moves': N})` → BAM aligned but mv tags stripped (minimap2 without `-y`)
- `pysam ValueError: file has no sequences defined` → unaligned dorado BAM passed (no @SQ)

Root cause: `Map_reads.sh` was calling `samtools fastq` (no `-T` flag) and `minimap2` (no `-y`),
silently dropping the dorado tags during alignment. Fix: for BAM input, pipe:
```bash
samtools fastq -T "mv,ts,pi,sp,ns" dorado.bam | minimap2 -y -a -x lr:hq ref.fa -
```
`-T` embeds tags in FASTQ comment fields; `-y` in minimap2 writes them back into the SAM output.
Tags then survive `filter_alignments` (samtools view preserves all BAM tags by default).
Input to `uncalled4_align` is `data/filtered_alignments/{genome}/{raw_sample}.bam` (unchanged).
Also fixed bug in `Map_reads.sh`: intermediate FASTQ was written to `${INPUT_FILE}.bam` (wrong
path/extension); now uses a direct pipe — no temp FASTQ file needed.

**Uncalled4 — does NOT recurse into subdirectories (js4016, 2026-06-23):**
`uncalled4 align --reads <dir>` scans only the top-level directory. Pod5 files nested in
`pod5_pass/` etc. are not found, causing `ValueError: No objects to concatenate` in
`read_index.py`. Fix: `Uncalled4_align.sh` uses `find` to enumerate all pod5 files
recursively into a temp `.txt` list and passes that to `--reads` (uncalled4 accepts a file
list when given a `.txt` path). The original incorrect comment claiming pod5 C++ lib recurses
has been corrected.

**Uncalled4 — `--min-aln-length 50` required for short synthetic genomes (js4004 + js4016):**
uncalled4's default minimum alignment length is 100 aligned bases (`uncalled4 align -h`, 4.1.0; this note previously said ~200 bp). For short synthetic
targets (G4 oligos ~86–89 bp), ALL reads fail the default threshold, producing
`Counter({'Alignment too short': N})` and an empty BAM. Fix: add `--min-aln-length 50`.
This is safe for WGS too (long reads produce alignments >> 50 bp). First seen in js4004
(confirmed in js4004/Snakefile lines 153, 176); re-hit in js4016 with G4 oligo genomes.

**Phase 0 scripts tolerate 0-read inputs for off-target genomes (js4016, 2026-06-24):**
Some samples have 0 reads mapping to a given genome (e.g. a control sample sequenced without
the PolyT RC oligo). All phase 0 scripts treat this as a warning, not an error:
- `Uncalled4_align.sh`: `Counter()` + 0-read BAM → warning, exits 0; valid empty BAM + index written
- `Uncalled4_convert_tsv.sh`: header-only or empty TSV → warning, exits 0
- `perbase_signal_deviation.py`: catches `EmptyDataError` + empty DataFrame → writes empty `.txt.gz`
Downstream split/reactivity/bigwig rules receive empty inputs and produce empty outputs silently.

**Uncalled4 — output BAM is unsorted; must `samtools sort` before `samtools index` (js4016, 2026-06-23):**
`uncalled4 align` writes reads in signal-processing order, not genomic coordinate order. Passing
the raw output directly to `samtools index` fails with:
```
[E::hts_idx_push] Chromosome blocks not continuous
[E::sam_index] Read '...' cannot be indexed
```
Fix in `Uncalled4_align.sh`: run `samtools sort` into a temp file before indexing, then replace
the original output:
```bash
samtools sort -@ "$THREADS" -T "${TMP_DIR}/sort_tmp2" -o "$SORTED_TMP" "$OUTPUT"
mv "$SORTED_TMP" "$OUTPUT"
samtools index "$OUTPUT"
```
The read count check (`samtools view -c`) must run BEFORE sorting (on the raw uncalled4 output)
since sorting doesn't change read count but the temp mv would clobber the original.
Note: this sorting step is already handled inside `Uncalled4_align.sh` — no Snakemake rule change needed.

**`uncalled4 convert` needs `--ref`; without it, it uses the path baked into the
BAM at alignment time (js4026, Aug 2026):**
`uncalled4 convert` has to load the reference to look up the pore model k-mer behind
`dtw.model_diff`. If `--ref` is not given it falls back to the reference path
recorded in the BAM header by `uncalled4 align`. That path is only meaningful on the
machine and working directory where the alignment ran. Converting a BAM produced by an
earlier run dies immediately:

```
OSError: Reference index "/data/resources/genomes/hg002v1.1_MATERNAL_chrY_chrM.fa" not found.
Please specify '--ref-index [ref.fasta]'
```

**The error message names the wrong flag.** It says `--ref-index`, which is uncalled4's
internal config key; the CLI option for `uncalled4 convert` is `--ref`. Passing
`--ref-index` verbatim gets `error: unrecognized arguments`. Check `uncalled4 convert -h`
rather than trusting the remedy in the traceback — `--ref` is documented there as
"Reference FASTA file, must match --bam-in reference".

`Uncalled4_convert_tsv.sh` now takes `-g <ref.fa>` and passes it as `--ref`, and
`uncalled4_convert_tsv` supplies `resources/genomes/{genome}.fa`. A subset FASTA works as
long as it contains every contig the reads map to and matches the BAM header.

**This failed silently for a whole 3,600-job run.** `Uncalled4_convert_tsv.sh` ran
`uncalled4 convert ... || true` (needed, because convert exits non-zero on partial DTW
failures) and then only *warned* about an empty TSV, on the theory that a sample may
legitimately have no reads on a strand. So every rule downstream propagated an empty
file and Snakemake reported success. The script now distinguishes the two cases: an
empty TSV is an error when the strand-filtered BAM had reads, and a warning only when it
had none. When a script swallows an exit status, the emptiness check is the only thing
standing between a hard failure and a clean-looking run — make it compare against what
went in, not just against zero.

**Uncalled4 known issues (from js4007):**
- **Non-zero exit on partial failure:** `uncalled4 align` returns non-zero when any reads fail
  DTW, even if most succeed. Both `Uncalled4_align.sh` and `Uncalled4_align_tsv.sh` handle this
  with `|| true` followed by a check that the output is non-empty.
- **`*` sentinel:** Positions where DTW fails are marked `*` in TSV columns. `perbase_signal_deviation.py`
  handles this with `na_values=["*"]` in `pd.read_csv`.
- **Occasional missing newlines:** Rarely, two TSV lines are concatenated without a newline, producing
  a row with too many fields. Handled with `on_bad_lines="warn"` in `pd.read_csv`.
- **`aln.id` is a sequential integer, not the read name:** 0-based BAM read order index.
  (Not used in `perbase_signal_deviation.py` — we group by ref/pos only.)

**Uncalled4 resource usage on WGS (js4007 benchmarks, per POD5 file):**
- Wall time: 6–16 min
- Peak RSS: 23–75 GB (highly variable)
- CPU load: 560–1078% (~6–11 cores effectively)
- Request `mem_mb=80000` in SLURM to accommodate worst-case RSS

**New TEMP_OUTPUTS keys:**
- `signal_reactivity` → `data/signal_reactivity`
- `signal_bg` → `data/signal_bg`
- `signal_bw` → `data/signal_bw`
- `signal_bg_mean` → `data/signal_bg_mean`

Add `^t data/signal_reactivity` etc. to CONFIG to mark as temporary.

### nanoprint preprocess — batched per-pod5 uncalled4 (js4017, Jul 2026)

**Problem: uncalled4 I/O bottleneck on many-pod5 datasets**

When `nanoprint preprocess` ran `Uncalled4_align.sh` on the full filtered BAM against all pod5 files at once, uncalled4 was chronically I/O bound: 4.6% average CPU utilization over 9 days on a 36-thread job (600 CPU-minutes / 12,960 wall-clock-minutes). Root cause: the filtered BAM is coordinate-sorted, but pod5 files store reads in sequencing order. For each read in the BAM, uncalled4 must seek to whichever of the 334 pod5 files holds that read's raw signal — pure random I/O with no spatial locality.

**Solution: split filtered BAM by pod5 source, run uncalled4 per pod5**

Dorado records the source pod5 filename (basename only) in the `fn:Z:` BAM tag of every read. Step 4 of `nanoprint preprocess` now:

1. Enumerates all pod5 files via `find`; checks for duplicate basenames (see Bug 2 below) and exits with an error if any are found
2. Sorts the filtered BAM by the `fn:Z:` tag: `samtools sort -t fn -o fn_sorted.bam filtered.bam`
   - This groups all reads from the same pod5 file together
   - Eliminates the file-descriptor limit problem (see Bug 1 below)
3. Makes a single streaming pass through `fn_sorted.bam` via awk; keeps **one** `samtools view -bS -o <stem>.bam` pipe open at a time — opens a new pipe when the stem changes, closes the old one first
4. For each pod5 file in sequence: `samtools index` the split BAM → `uncalled4 align --reads <single pod5>` → delete the split BAM
5. After all pod5 batches: `samtools cat -b <list> | samtools sort | samtools index` → final output

This eliminates the random I/O problem: each uncalled4 invocation reads exactly one pod5 file sequentially. Temp disk during step 2 is ~1× filtered.bam for `fn_sorted.bam`; during step 3 split BAMs accumulate but are deleted progressively. Peak temp disk ≈ 2× filtered.bam size; plan accordingly when choosing `-T`.

**Key implementation details:**

- `fn:Z:` tag stores the **basename** of the source pod5 (e.g. `PAQ02526_0.pod5`), not the full path. The loop matches pod5 files via `basename "$pod5_file"`.
- Reads with no `fn:Z:` tag (unusual; shouldn't occur for dorado-basecalled data) are routed to `_no_fn.bam` and excluded with a warning.
- `Uncalled4_align.sh` is **not** called from `nanoprint preprocess` anymore; step 4 logic is now inline in `cmd_preprocess` in `bin/nanoprint`. `Uncalled4_align.sh` is still used by the Snakemake pipeline.
- The awk keeps only **1 pipe open at a time** (made possible by the fn-tag sort in step 2); this is the fix for Bug 1 below.
- Per-pod5 uncalled4 BAMs are unsorted (uncalled4 writes in processing order); `samtools sort` runs once at the end on the merged output.

**Bugs found and fixed (js4017, Jul 2026)**

**Bug 1 (critical) — awk open file descriptor limit:**
The original implementation kept one `samtools view -bS` pipe open per pod5 file simultaneously — all of them, for the entire duration of the awk pass. Each open pipe consumes one file descriptor. Default Linux soft limit is `ulimit -n = 1024`. A PromethION run typically produces 1000–3000+ pod5 files, so awk would hit EMFILE ("too many open files") mid-split, silently stopping output to new pods or aborting entirely. Fixed by sorting filtered.bam by fn tag first (step 2), then keeping only one pipe open at a time in awk.

**Bug 2 (moderate) — duplicate pod5 basenames cause silent read loss:**
`fn:Z:` stores only the basename. If two pod5 files in different subdirectories share a basename, their reads merge into the same split BAM. The per-pod5 loop then processes that BAM against one of the two pod5 files and silently skips the second (the split BAM has already been deleted by that point). Fixed by adding a duplicate-basename check before the split pass; nanoprint exits with a clear error listing the offending names if duplicates are found.

**Bug 3 (minor) — missing `-@` on samtools view decode:**
`samtools view "$FILTERED"` in the original split pass did not use multiple threads. Fixed to `samtools view -@ "$THREADS" "$FN_SORTED"` after the fn-sort step.

**Diagnosing a running uncalled4 process**

- uncalled4 is **completely silent** — no per-read or per-file progress lines to stdout/stderr. `nohup.out` shows nothing after startup.
- To check if it's still running: `ps aux | grep uncalled4`
- To see what it's actively doing: `ls -la /proc/<PID>/fd`
  - Output BAM open for writing (`l-wx`) = still running, hasn't closed the file
  - A pod5 file open for reading (`lr-x`) = actively fetching raw signals from that file
  - Many write-end pipes = communication channels to the N worker processes
- `top -p <PID>`: the **main** uncalled4 process typically shows ~0% CPU — it coordinates workers; the actual DTW computation happens in N child processes (set by `-p N`). Near-zero CPU on the main process does not mean the job is idle.
- The output BAM file size may **stop growing temporarily** even while uncalled4 is running — workers buffer output internally before flushing batches.
- The currently-open pod5 file (`/proc/<PID>/fd` fd 8 in the observed run) shows which file signals are being fetched from right now, but does **not** indicate overall progress (reads are processed in BAM coordinate order, not pod5 file order).
- Job is truly finished when: process exits AND `samtools sort` + `samtools index` have run (visible in `nohup.out`) AND the `.bai` index file exists next to the output BAM.

**Bug 4 — `fn:Z:` tag dropped by `Map_reads.sh`, so every pod5 split comes back empty (js4017, Jul 2026):**
After the per-pod5 batching split above shipped, a real run split 100% of reads into `_no_fn.bam`
(no reads matched any of 508 real pod5 stems), and `uncalled4 align` never ran, producing
"Error: Uncalled4 produced no output BAMs". Root cause: `Map_reads.sh`'s BAM-input path used
`samtools fastq -T "mv,ts,pi,sp,ns"` — `fn` was never in the preserved-tag list, so it was
silently dropped before minimap2 even saw it, even though the split logic in `bin/nanoprint`
depends on `fn:Z:` surviving into the filtered BAM. `fn` wasn't needed by anything until the
per-pod5 batching feature was added, and `Map_reads.sh` was never updated to match. Fixed by
adding `fn` to the tag list: `samtools fastq -T "mv,ts,pi,sp,ns,fn"`. This tag list is
duplicated as a comment in `Uncalled4_align.sh` (which doesn't itself need `fn`, so it wasn't
touched) — if a future consumer needs a new dorado tag preserved through mapping, update
`Map_reads.sh` (the actual code) and grep for other tag-list comments that describe it.

**`--keep-basecalled` / `--keep-aligned` / `--keep-filtered` / `--keep-all` + auto-resume (js4017, Jul 2026):**
Bug 4 above cost a full ~2-day Dorado basecalling rerun because `nanoprint preprocess` had no
way to preserve step 1–3 outputs across a failed run — they lived only in the ephemeral
`tmp_nanoprint_$$` dir, deleted by the `EXIT` trap regardless of success or failure. `cmd_preprocess`
in `bin/nanoprint` now supports:

- `--keep-basecalled` / `--keep-aligned` / `--keep-filtered`: write that step's output next to
  `-o` instead of into `$TMP_DIR`, e.g. `<output_dir>/<output_stem>_filtered.bam` (+ `.bai` for
  the filtered BAM). `--keep-all` sets all three.
- **Auto-resume, independent of the flags**: at startup, `cmd_preprocess` checks for
  `<output_stem>_filtered.bam`, then `_aligned.bam`, then `_basecalled.bam` (in that order —
  furthest-along checkpoint wins) and skips that step and every step before it if found, reusing
  the existing file. This works even if the flag that originally created the file isn't passed
  on the resuming invocation — the persisted path is the only thing that matters. To force a
  step to rerun from scratch, delete its persisted file manually.

Implementation notes:
- Argument parsing switched from `getopts` to the manual `while [[ $# -gt 0 ]]; case "$1"` loop
  (matching `SLURM_CONFIG.sh`'s style) because `getopts` can't parse `--long-options`.
- Skip logic is cascading, not per-step-independent: if `_filtered.bam` exists, steps 1 and 2
  are skipped too (their outputs are never even referenced), not just step 3. This avoids
  wastefully re-running Dorado when a later checkpoint already covers it.
- Ephemeral intermediates are only `rm -f`'d after use if they're NOT equal to the persisted
  path (`[[ "$BASECALLED" == "$PERSIST_BASECALLED" ]] || rm -f "$BASECALLED"`) — this correctly
  leaves both freshly-`--keep`-written files and resumed-from-persist files untouched, while
  still cleaning up the default ephemeral case.

### CpG modification calling by default (js4014, Aug 2026)

Dorado now calls CpG 5mC/5hmC by default, and the resulting MM/ML tags are carried
through every step that rewrites a BAM. Two independent changes were needed; either
one alone produces BAMs with no methylation data.

**1. The default model is pinned and carries modifications.**

```
dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2
```

Set in two places that must be kept in sync — `DEFAULT_DORADO_MODEL` in
`bin/nanoprint` (preprocess path) and `DORADO_MODEL` in `workflow/scripts/CONFIG.sh`
(Snakemake pod5 path). `Dorado_basecall.sh` passes `-m` to dorado verbatim, so
dorado's inline `model,mod` syntax works without any parsing on our side.

**Model string syntax — two forms, not interchangeable.** Dorado accepts either a
shorthand plus modifications, or a full model name as printed by
`dorado download --list`. Mixing them fails. All four tested on the P2i with
dorado 1.3.3 (2026-08-05):

| Model string | Result |
|---|---|
| `sup,5mCG_5hmCG` | works — resolves to the full name below |
| `dna_r10.4.1_e8.2_400bps_sup@v5.2.0,5mCG_5hmCG` | `'5mCG_5hmCG' is not a recognised model name` |
| `dna_r10.4.1_e8.2_400bps_sup@v5.2.0,5mCG_5hmCG@v2` | same error, for `'5mCG_5hmCG@v2'` |
| `dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2` | the current default (underscore) |

A modification after a **comma** resolves only against the shorthand, and adding a
version does not rescue it. Naming an exact model with modifications means using the
full combined name with an **underscore**.

This cost two failed runs because the syntax was inferred from the `download --list`
output rather than tested. The lesson is cheap to apply: a bad model string fails in
well under a second, before any GPU work, so **run the string once before starting
anything long**:

```bash
dorado basecaller <model-string> <one.pod5> --emit-moves > /dev/null   # Ctrl-C after it starts
```

If the default is ever rejected on a different dorado version, `sup,5mCG_5hmCG` is the
confirmed-working fallback and resolves to the same model.

**Modification models available for `sup@v5.2.0`** (dorado 1.3.3, P2i, 2026-08-05).
Availability is version-specific — re-check `dorado download --list` rather than
assuming this list holds for another simplex version:

| Modification | Context | Note |
|---|---|---|
| `5mCG_5hmCG@v1`, `@v2` | CpG only | `@v2` is the pinned default |
| `5mC_5hmC@v1`, `@v2` | all contexts | superset of the above |
| `4mC_5mC@v1` | all contexts | bacterial methylation |
| `6mA@v1` | — | Fiber-seq / 6mA studies |

Note that `sup@v5.0.0` additionally carries `5mCG_5hmCG@v2.0.1` and `@v3`, and
`sup@v4.2.0` carries `@v3.1` — the modification version numbering does not track
the simplex version, which is another reason to read the list rather than guess.

**Observed cost of modification basecalling** (P2i, A100 80GB, `-p 5`, 2 pod5 files
from a PromethION LSK114 run): 61,143 reads basecalled in 472 s with
`sup,5mCG_5hmCG` (the shorthand — this run predates the pinned default).
Extrapolating linearly, a 500-pod5 run is roughly
30–35 hours of GPU time — plan the `nohup`/lingering setup accordingly. The same
run showed minimap2 peak RSS of **14.99 GB** on the human genome, confirming the
12–16 GB figure in "map_reads: Threading and Memory" above.

`5mCG_5hmCG` is CpG-context-restricted; `5mC_5hmC` (all-context) is a different
model and its numbers are not comparable. This matches makova_fire's FIBER-Seq
pipeline (`sup,5mCG_5hmCG,6mA`) — comparing datasets basecalled by different
modification models measures the models, not the samples.

**Pinning the exact model gives up dorado's chemistry auto-selection.** `sup` is a
shorthand dorado resolves against each pod5's own chemistry metadata, so two runs
basecalled months apart can silently use different models; the pin makes the
basecaller a fixed quantity across runs. The cost is that pod5s from another
chemistry or sampling rate are now mis-called or rejected rather than auto-matched.
Escape hatches: `-m sup,5mCG_5hmCG` (auto-select, keep mod calling) or `-m sup`
(the old mod-free behaviour).

Costs to expect: basecalling with modifications is slower, and dorado must fetch
the modification model — on a compute node with no outbound network that fails
after the queue wait. Pre-fetch on a node that has network, or set
`DORADO_MODELS_DIRECTORY`.

**2. MM/ML added to the `samtools fastq -T` allowlist in `Map_reads.sh`.**

```bash
samtools fastq -T "MM,ML,mv,ts,pi,sp,ns,fn" | minimap2 -y -a ...
```

This is the same allowlist that caused the `fn` data-loss bug (js4017, above), and
it failed the same way a second time: a whole HG002 WGS BAM reached `modkit pileup`
with no modification calls in it, and every record failed —
`~9553137 failed processing / Done, processed 0 rows`. Anything not named in that
`-T` list is dropped at alignment without a word.

**3. Two runtime guards, because "silently dropped" is the recurring failure mode.**

`has_mod_tags()` in `bin/nanoprint` scans the first 5000 records of a BAM for
`MM:Z:`/`Mm:Z:`. It is used twice in `cmd_preprocess`:

- **After step 2 (align):** if the basecalled BAM has modification tags and the
  aligned BAM does not, **fail hard** with the remedy spelled out. This is the exact
  regression that shipped twice; it must never pass silently again. The check runs
  while the basecalled BAM is still on disk, before the ephemeral copy is deleted.
- **After step 4 (uncalled4):** whether `uncalled4 align` propagates tags it does not
  itself use is outside our control and **not verified**. If the tags did not survive,
  the pre-uncalled4 filtered BAM is the last copy that has them — and unless
  `--keep-filtered` was passed it is inside `TMP_DIR`, seconds from the `EXIT` trap.
  The guard copies it to `<stem>_filtered.bam` and warns, rather than destroying the
  only modBAM. Use that BAM for methylation analysis and the Uncalled4 BAM for signal
  analysis.

Note the asymmetry: step 2 is a hard error (our bug, always fixable in our code),
step 4 is a warning plus rescue (third-party behaviour we can only work around).

**Verifying end to end**, before committing to a long run — the middle line is the
one that failed before this change:

```bash
nanoprint preprocess -i <one_pod5_file> -g <genome.fa> -o /tmp/probe.bam -p 8 --keep-all
samtools view /tmp/probe_basecalled.bam | head -100 | grep -c 'MM:Z:'   # >0 → model is right
samtools view /tmp/probe_aligned.bam    | head -100 | grep -c 'MM:Z:'   # >0 → tag list is right
samtools view /tmp/probe.bam            | head -100 | grep -c 'MM:Z:'   # answers the uncalled4 question
```

### Barcoded runs: `preprocess -k` and `nanoprint demux` (js4022, Sep 2026)

js4022 (*B. subtilis*, SQK-RBK114-24, 12 barcodes over 3 MinKNOW runs, 1690 pod5 files / 703 GB) needed every barcode and run basecalled together, then split into pooled per-condition BAMs.

**Design: classify in the basecaller, keep the barcode as a tag, split last.**
- `preprocess -k <kit>` → `Dorado_basecall.sh -k` → `dorado basecaller ... --kit-name <kit> --no-trim`, still writing to stdout, so all barcodes land in one BAM.
- Reads keep `BC:Z:<kit>_barcodeNN` (unclassified reads have no `BC`) and `RG:Z:<runid>_<model>_<kit>_barcodeNN` through every step.
- `nanoprint demux` (`Demux_bam.sh`) splits the final Uncalled4 BAM with a barcode → sample sheet. Barcodes sharing a sample name are pooled.
- Nothing downstream of basecalling is per-barcode, so regrouping differently later means only rerunning demux.

**Why `--no-trim`:** trimming changes the read sequence. Whether dorado adjusts `mv`/`ts` to match is undocumented, and `dorado demux -h` warns trimming discards mapping information. Untrimmed reads keep sequence, moves and signal consistent; minimap2 soft-clips the ~90 bp barcode/adapter. In the probe, Uncalled4 aligned 1842/1842 filtered reads.

**Why samtools and not `dorado demux` for the split:** `samtools view` is known to keep every aux tag (Uncalled4 DTW tags, `MM`/`ML`); dorado demux's handling of them is untested. `dorado demux --no-classify --no-trim --emit-summary` is still a useful cross-check on counts.

**Map_reads.sh allowlist grew again — third consumer of the same trap.** It went from `MM,ML,mv,ts,pi,sp,ns,fn` to `MM,ML,MN,mv,ts,pi,sp,ns,fn,BC,RG,qs`:
- `BC`: demux.
- `RG`: run + barcode per read.
- `MN`: lets modkit check `MM`/`ML` against the sequence length.
- `qs`: read Q-score.

Guards, following the `has_mod_tags` pattern (`has_barcode_tags` in `bin/nanoprint`):
- **after step 1:** warning only if `-k` was given and no `BC` tags appear. Aborting would delete an ephemeral multi-day basecall.
- **after step 2:** hard error if `BC` is in the basecalled BAM but not the aligned BAM.
- **after step 4:** the existing MM rescue now also fires for lost `BC` (warn + keep `_filtered.bam`).

**`@RG` header lines:** minimap2 writes its own header with no `@RG`, so the per-read `RG` tags would reference undefined read groups.
- `Map_reads.sh` now `cat`s the input BAM's `@RG` header lines into the SAM stream ahead of minimap2's output. htslib accepts header lines in any order before the first record, so this costs nothing — no reheader copy of an 80 GB BAM.
- `restore_rg_header()` re-applies them after the step 4 merge if uncalled4 dropped them (untested whether it does), before indexing.

**Demux implementation notes (`Demux_bam.sh`):**
- One `samtools view | awk` pass. One `samtools view -b` pipe per sample plus `unclassified`, all opened in `BEGIN` and sent the header, so a sample with 0 reads still gets a valid (empty) BAM and a warning. Seven pipes is nowhere near the fd limit that bit step 4 (Bug 1 above), because pipes are per sample, not per pod5.
- The barcode is normalized by matching `barcode[0-9]+$`, so the sheet accepts `barcode01` or `SQK-RBK114-24_barcode01`.
- Run ID = `RG` value up to the first `_` (the MinKNOW run UUID has only hyphens).
- A coordinate-sorted input (`@HD SO:coordinate`) gives sorted outputs, indexed directly; other input is sorted per output first.
- **Count check:** input records (from `idxstats` if indexed) must equal both the sum of output records and the sum of `demux_counts.tsv`, otherwise exit 1. Same lesson as `Uncalled4_convert_tsv.sh`: when a pipeline can fail quietly, compare what came out against what went in.
- Refuses an output directory that already contains `.bam` files, rather than mixing runs.
- awk sticks to POSIX features (no `[[:space:]]`, no gawk extensions), because hermes' default awk may be mawk.

**Probe evidence (hermes, dorado 1.3.2, uncalled4 4.1.0, minimap2 2.31, one pod5, 2000 reads):**
- `sup@v5.2.0,4mC_5mC,6mA` resolves to `sup@v5.2.0` + `4mC_5mC@v1` + `6mA@v1` (`MM` codes `C+m`, `C+21839`, `A+a`).
- 1974/2007 records have `BC`.
- `mv` is kept with `--kit-name`.
- 1842 records after MAPQ ≥ 20 all align in Uncalled4; `BC`, `RG`, `MM`, `ML`, `MN`, `fn`, `mv`, `ts` and `qs` all survive.
- Uncalled4 auto-detected `FLO-PRO114M`/`SQK-RBK114-24`; `--basecaller-profile` made no difference.

**Step 4 merge hit the open-file limit, and the EXIT trap deleted ~1.5 days of Uncalled4 output (js4022, full run, Sep 2026).**
- Uncalled4 finished all 1690 pod5s (1608 had reads). Then `samtools cat -b <1608 BAMs> | samtools sort` failed with `Too many open files`, because `samtools cat` opens every input at once and hermes' soft `ulimit -n` is 1024. This is the same limit as Bug 1 above, now in the merge instead of the split.
- The per-pod5 BAMs lived in `TMP_DIR/uc4/`, so the EXIT trap deleted them. `_filtered.bam` (`--keep-all`) survived, so only step 4 had to be redone.
- **Fix 1, the merge:** raise the soft limit to the hard limit (`ulimit -n "$(ulimit -Hn)"`). If the input count still exceeds limit − 64, merge in batches into `TMP_DIR/merge_batches/` first. The batch path needs ~1× the Uncalled4 output in extra disk. (Originally `samtools cat` in batches; see the next entry for why it is `samtools merge` now.)
- **Fix 2, resume per pod5:** the per-pod5 BAMs now go to `<out_dir>/<stem>_uc4_parts/`, outside `TMP_DIR`, whatever the `--keep-*` flags.
  - uncalled4 writes into `partial/`, and the BAM is `mv`'d up a level only when finished, so a pod5 is done only if `<stem>_uc4.bam` exists.
  - Pod5s with no reads after filtering are listed in `no_reads.txt`.
  - A rerun with the same `-o` drops the done pod5s' reads in the split pass and aligns only the rest. If all are done, the fn-sort and split are skipped.
  - The folder is removed after the final BAM is indexed.
- Tested locally with a fake `uncalled4`: 310 pod5s (300 with reads), `ulimit -n 200`, killed after 150 pod5s. The rerun resumed 154 done, aligned 151 (149 + 151 = 300), batched the merge in 3 × ≤136, and gave 900/900 reads with no duplicates. It also passed with a soft limit of 200 raised to a hard limit of 1024 (no batching).

**Then the merge filled the disk: `samtools cat | samtools sort` needs ~2× the output in scratch (js4022, Sep 2026).**
The rerun with the fixes above got through all 1690 pod5s and died again in the merge:

```
samtools sort: failed writing to "…/js4022_all_uncalled4.bam": Illegal seek
```

- **"Illegal seek" is not a seek problem.** `samtools sort` prints `strerror(errno)` when the output write fails, and with `-@ 30` the errno it picks up is often stale. The real cause was ENOSPC. Two tells: the truncated output was **exactly 85,784 MiB** (a failed buffer flush lands on a round boundary; a normal BAM does not), and `/storage` could not have held what the command asked for — 263 GB of parts + ~250 GB of sort spill (`[bam_sort_core] merging from 20 files`) + a ~263 GB output + 222 GB of `--keep-all` intermediates against 837 GB free. It stopped 90 GB into the output, right where the space ran out.
- **Fix: `samtools merge` instead of `samtools cat | samtools sort`.** Merging already-sorted inputs streams straight to a sorted output with **no temp spill**, so the peak is parts + output instead of parts + spill + output.
  - **Each part is sorted when it is written** (`samtools sort` into `partial/`, then `mv` up), not all at once at the end. uncalled4 writes records in signal-processing order while inheriting the input's `SO:coordinate` header — **the part headers lie**, which is why the old code re-sorted everything. Sorting ~100 MB per pod5 costs nothing next to DTW.
  - Parts left by an older version are sorted once at merge time; `sorted.txt` in the parts folder records which are done, so a rerun does not redo them.
  - **`samtools merge -c -p` is mandatory.** Every part carries the same 25 `@RG` lines; without `-c`/`-p` samtools *amends* colliding IDs instead of combining them, and the output gets one `@RG` per part (1608 × 25 here), breaking the run_id parsing in `nanoprint demux`.
- **Disk precheck before the merge:** compares `du -sk` on the parts against `df -Pk` on the output filesystem (2× when batching), and exits with the shortfall named. Discovering it two thirds of the way through writing a 263 GB file is the failure this replaces.
- **Merge into `<stem>.merge_tmp.bam`, `samtools quickcheck`, then `mv`.** The crash left an 84 GiB truncated BAM at the output path looking finished; nothing downstream would have noticed.
- Tested locally (samtools 1.20, stub dorado/uncalled4/minimap2 that fail loudly if called) against a rebuilt post-crash state — 12 pod5s, 9 with parts deliberately written in reverse coordinate order under an `SO:coordinate` header, 3 in `no_reads.txt`, plus `_filtered.bam`:
  - resumes at step 4, 12/12 pod5s already done, sorts the 9 legacy parts, merges;
  - 72 in = 72 out, no duplicate read names, coordinate order verified, `quickcheck` clean;
  - **3 `@RG` header lines, not 27** — the `-c -p` check;
  - `fn`, `BC`, `RG`, `MM`, `ML`, `mv`, `ts`, `qs` all 72/72;
  - batched path (forced to batches of 3) gives the same 72 records and 3 `@RG`;
  - parts listed in `sorted.txt` skip the sort pass;
  - the precheck exits 1 with the parts untouched and no output file written.

### `^u`: inputs that are already Uncalled4-aligned (js4022, Sep 2026)

A BAM that has been through `uncalled4 align` had no way into the workflow. Put on an
`^r` line it is treated as ordinary reads: `map_reads` sends it through
`samtools fastq -T <allowlist> | minimap2`, which drops every DTW tag — the reason the
signal alignment was run at all. The README said the opposite ("point the `^r` line at the
Uncalled4 BAM … without re-running Phase 0"), which was never true.

js4026 and js4028 worked around it by **staging**: the BAM was symlinked into
`data/filtered_alignments/{genome}/` and `data/uncalled4/{genome}/`, so Snakemake saw
those rule outputs already present and pruned phases 0 and 1, with `--rerun-triggers mtime`
to stop it deciding to rebuild them. That needed a `01_*.sbatch` per project, a dry-run
guard against `map_reads`/`uncalled4_align` appearing, and hand-written target lists —
`rule all` gated the signal targets on `has_pod5()`, so a bare `snakemake` silently
skipped every phase 2b/3b/4b output.

**`^u` replaces the staging.** It takes the same three fields as `^r`:

```
^u	Sample	Treatment_uncalled4.bam	Control_uncalled4.bam
```

- CONFIG.sh parses it exactly like `^r` (so `RAW_PATHS`, `SAMPLES` and `RELATIONSHIPS`
  are unchanged) and additionally writes `UNCALLED4_PATHS = {raw_sample: path}`.
- It rejects a sample declared on both an `^r` and a `^u` line, and a `^u` path that is
  not a `.bam`. A missing file is a warning, since the Snakefile is often generated
  before the data is staged. A `^u` BAM with no index gets one — `uncalled4 convert`
  needs it, and this is the same reasoning as the `samtools faidx` call above it.
- `phase0_pod5_processing.smk` gains `has_uncalled4()`, `has_signal()` (pod5 *or* `^u`,
  which is what phases 2b/3b/4b actually require), `uncalled4_bam()`/`uncalled4_bai()`
  and `igv_sources()`.
- `uncalled4_convert_tsv` and `find_perbase_bam` call `uncalled4_bam()`. **Returning the
  supplied path verbatim is the whole mechanism**: `data/uncalled4/{genome}/{sample}.bam`
  is never requested for that sample, so Snakemake never instantiates `uncalled4_align`,
  and therefore nothing upstream of it either. No staging, no symlinks, no ruleorder
  against `filter_alignments`, nothing to keep in step.
- `rule all` now gates the signal targets on `has_signal()` instead of `has_pod5()`, so a
  bare `snakemake` builds them for `^u` samples.

**QC: the supplied BAM is the filtered alignment.** It is one — MAPQ ≥ 20, no secondary
or supplementary records — and the pre-filter reads no longer exist, so there is nothing
to put in the `aligned_reads` half. `alignment_stats_uncalled4` (guarded by
`if UNCALLED4_PATHS:`, constrained to those sample names, `ruleorder` above
`alignment_stats`) writes the filtered stats/flagstat files into
`data/filtered_alignments/{genome}/` where the `histograms` rule reads them, and the
`Raw_alignment` column reads `NA`. `rule all` asks only for the `filtered_alignments`
histograms and IGV exports for these samples.

`Alignment_stats.sh` gained the two flags this needs: `-a` is now optional (without it
the raw column is `NA`), and `-d <dir>` places the per-BAM stats/flagstat files somewhere
other than next to the BAM — necessary because a `^u` BAM lives outside the `data/` tree
it is reported under.

**Mixing works.** `^r` and `^u` relationships can sit in one CONFIG; each sample follows
its own route. Verified on a synthetic workspace (2 `^u` samples + 2 `^r` BAM samples,
snakemake 9.23.1 dry run):

- `^u` only: 56 jobs, none of them `dorado_basecall`, `map_reads`, `filter_alignments` or
  `uncalled4_align`; `perbase_error`, `uncalled4_convert_tsv` and
  `alignment_stats_uncalled4` all read the supplied path.
- Mixed: `map_reads` and `filter_alignments` appear twice — for the `^r` pair only —
  which also get both histogram sets, while the `^u` pair gets the filtered set and the
  whole signal chain.
- Really executed (samtools only): `read_stats`, `perbase_error`, `alignment_stats_uncalled4`,
  `histograms`, `alignment_stats_table` — the aggregate CSV carries one all-`NA`
  `Not_filtered` row and one real `Filtered` row per `^u` sample.

### perbase_signal_deviation.py: chunked, and the DTW TSV is now deletable (js4022, Sep 2026)

`pd.read_csv(<whole TSV>)` was only ever viable on small data. The TSV `uncalled4 convert`
writes holds **one row per aligned base per read**, so it scales with depth x genome, not
with genome. js4022 (4.2 Mb at ~1000x per strand) is ~9.5e9 rows, ~570 GB, for one sample
strand — the load would OOM long before the disk filled, and on Roar Collab memory is the
scarce resource (~8 GB per core), not disk.

**Two passes, bounded memory.**

1. Stream the TSV line by line; bin every observation into a fixed-width genome window
   (`-w`, default 10 kb) under a temp directory beside the output. Rows buffer in
   `array.array` (12 bytes: int32 position + float64 value) and flush in batches
   (`--buffer-rows`, default 20M ≈ 240 MB). Binary, so the temp files are about a fifth
   of the text TSV.
2. Read back one window at a time, `np.lexsort` by (position, value), and compute that
   window's statistics as index arithmetic on contiguous runs: `np.add.reduceat` for the
   sums, and a vectorised order-statistic interpolation for the four quantiles.

Peak memory is the busiest single window — coverage x window size x 12 bytes — plus the
buffer. Windows are cut on genome coordinates, so every observation at a position lands in
the same window and `-w` changes only the peak, never the result.

Measured on a 10M-row TSV (macOS, `/usr/bin/time -l`):

| | Peak RSS | Wall |
|---|---|---|
| old (pandas, whole file) | 1.89 GB | 80 s |
| new, defaults | 254 MB | 9.2 s |
| new, `--buffer-rows 2000000 -w 2000` | 142 MB | 9.4 s |

It is also faster, because the old groupby computed quantiles through Python lambdas.

**Agreement with the old implementation** on the same inputs: identical positions,
nucleotides, coverage, quantiles and mean-squared deviation. The mean column differs by at
most 1 ulp of the printed value (1e-6) on ~0.4% of positions, from summation order —
pandas sums in row order with compensation, this sums value-sorted runs.

Two details worth keeping:

- **Quantile interpolation must mirror numpy's `_lerp`**, which switches from
  `a + t*(b - a)` to `b - (b - a)*(1 - t)` once `t >= 0.5`. The naive form alone disagrees
  at ~1e-6, which is enough to move the last printed digit.
- **The old script crashed on a short malformed line** — pandas' `on_bad_lines="warn"`
  does not cover a row with *fewer* fields than the header; it pads with NaN, and the
  wrong field lands in `pos` (`ValueError: invalid literal for int() with base 10: 'is'`).
  The new pass 1 compares the field count against the header and skips, counting the
  skips. Those malformed rows are a known uncalled4 quirk (js4007), so this was a real bug.

**`data/uncalled4_tsv` became a temp-able output.** `TEMP_OUTPUTS` gained an
`uncalled4_tsv` key and `uncalled4_convert_tsv` wraps its output in `wrap_output()`.

> **Superseded, Sep 2026.** `perbase_signal_deviation` now reads the Uncalled4 BAM
> directly, so nothing in the workflow consumes the TSV and `^t data/uncalled4_tsv` no
> longer deletes anything — a temp output is removed once its consumers finish, and
> there are none. A TSV you request by name is a TSV you keep. See the dev note at the
> end of this file.

**`uncalled4 convert`'s own memory use was never solved** — on a 50 kb slice of a js4022
sample it was OOM-killed on a Roar Collab submit node, and inside a job it wrote 349 GB
of TSV before being killed again. It is no longer on the critical path, so this stopped
being a blocker rather than getting fixed. It still applies if you request a TSV by name
on a deep dataset: use `-R` to limit convert to a region.

### `rule all` reached signal reactivity only through the bigWigs (js4022, Sep 2026)

`data/reactivity/{genome}/{sample}_{strand}_{chr}.txt.gz` has always been a direct
target of `rule all`. Its signal counterpart was not: phases 3b/4b entered only via
`data/signal_bw_merged/.../significance_threshold_{sig}/...`, which expands over
`SIG_LEVELS`. A CONFIG with no `^s` line therefore builds `data/reactivity` and
`data/perbase_signal` but **silently no `data/signal_reactivity`** — the branch
disappears with no error, because nothing asked for it. js4022 hit exactly that after
dropping `^s`, `^w` and `^a` from its CONFIG to skip the bigWig and density outputs:
156 jobs, no `calculate_signal_reactivity`, no `split_signal_by_chr`.

`rule all` now lists the per-chromosome signal reactivity files directly, mirroring
phase 3 and gated on `has_signal()` for both sides of the relationship. Same CONFIG:
176 jobs, with `calculate_signal_reactivity` (8) and `split_signal_by_chr` (12) back.
Significance levels are a phase 4 concern and no longer decide whether phase 3b runs.


### perbase_signal_deviation reads the Uncalled4 BAM directly (js4022, Sep 2026)

`uncalled4 convert` was the whole cost of the signal branch. Its TSV holds one row per
aligned base per read — ~570 GB for one js4022 sample strand — and `io/tsv.py:30` appends
`seq.kmer` to whatever `--tsv-cols` asks for, on top of `seq.name`, `seq.pos`, `seq.strand`
and `aln.id`, so every row spends ~65 bytes of text to deliver five numbers. Worse, on ROAR
(2026-09-22) `convert_pool` took both job slots, was OOM-killed *inside* — 74 oom_kill
events — **without failing the snakemake job**, and burned a 48 h allocation with
`perbase_error` never starting. The pool is the cause: `iter_str_chunks` batches 500
alignments (`params.py:19`), each worker returns a list of CSV strings, and both the input
chunks and the output buffers queue in the parent.

**None of that is needed.** The DTW payload is already in the BAM (`ur ul uc ud un`), and
`sam_to_aln()` decodes it without touching a pod5 — `read_index[query_name]` returns None
with `load_signal=False`, and only a record *without* DTW tags needs a read object.

`perbase_signal_deviation.py` now calls `Tracks(conf)` with `conf.tracks.io.bam_in`,
`conf.tracks.ref` and `conf.tracks.layers = ["dtw"]`, iterates `bam_in.iter_sam()`,
filters on `sam.is_reverse` **before** decoding, and calls
`bam_in.sam_to_aln(sam, load_moves=False)`. It takes `aln.seq.pos` and
`aln.dtw.model_diff` as numpy arrays and skips uncalled4's pandas/TSV layer entirely.

**Use uncalled4's decoder, not our own tag parsing.** Reading `ur`/`ul`/`uc` is easy;
turning them into genome coordinates is not. `Sequence()` shifts the `ur` bounds by
`model.PRMS.shift` at the start and `k-shift-1` at the end, **swaps those two for a
reverse-strand read**, and puts reverse-strand coordinates in negative `mpos` space where
`pos = -mpos-1` (`src/cpp/seq.hpp:270-306`, `pore_model.py:519-527`). A hand-rolled parser
that gets this wrong shifts every reactivity value by a few bases and still looks
plausible. It is visible in real output: the js4028 mtDNA oracle starts at position 7 on
the forward strand and 5 on the reverse.

**Streaming, one pass, no disk.** The BAM is coordinate-sorted, so observations arrive in
genome order. Each read's `(pos, deviation)` pairs are binned into `-w` windows, and a
window is finalised once a read starts at or past its end. An observation arriving below
the watermark raises rather than being dropped: a track quietly missing a slice of its
data looks entirely normal downstream.

**Measured cost at scale (js4022, 4,215,606 bp, ~1150-2250x total, `-w 10000`):**

| | per sample strand |
|---|---|
| Wall time | 23-44 min (mean 36) |
| Peak RSS | **3.86-4.22 GB** (mean 4.05) |
| io_in | 26-45 GB (the sample BAM) |
| cpu/wall | 0.97 — CPU-bound, single-threaded |

All 12 strand-jobs are ~7.2 CPU-hours, about 0.9 h wall at `--cores 8`. For comparison,
the `uncalled4 convert` path it replaced wrote 349 GB of TSV, was OOM-killed, and never
finished a single sample.

**Peak RSS is ~35x higher than the `window x coverage x 12 bytes` rule of thumb** (which
predicted ~120 MB). The rule undercounts three things:
- The in-memory arrays are int64 position + float64 value = **16 bytes**, not the 12 the
  old implementation's binary temp files used.
- `format_window` allocates ~4 transient full-size arrays per window — the `lexsort`
  index, sorted copies of `pos` and `val`, and `val * val` — roughly tripling a window's
  footprint while it is being reduced.
- More windows stay open than on a short contig. The mtDNA test reported 2 on a 16 kb
  contig; on 4.2 Mb with long reads it is several, and buffers scale with that count.

So budget **~4-5 GB per concurrent job**, not megabytes. At `--cores 8` that is ~34 GB
against a 64 GB allocation — comfortable, but raising `--cores` without raising
`--mem-per-cpu`, or running deeper data, would OOM. `-w` is the dial: it scales the
window buffer and all the transients linearly, and cannot change the result.

**The statistics block is unchanged** (lexsort, `add.reduceat`, `group_quantile` with
numpy's `_lerp` switch at t>=0.5), so old and new outputs are directly diffable. Verified
locally on synthetic observation streams fed to both implementations — 5 trials, windows
1 kb to 100 kb, with `min_cov` filtering, duplicate positions, exact ties and reads
spanning up to 16 windows: **byte-identical every time**.

**`uncalled4_convert_tsv` stays**, but nothing in the workflow consumes it now. It runs
only when a TSV is requested by name — small datasets, inspecting a locus (`-R`), or
producing the oracle that the BAM path is tested against. One consequence worth knowing:
`^t data/uncalled4_tsv` no longer auto-deletes anything, because a temp output is removed
when its consumers finish and there are none.

**Test data:** `js4022_.../dtw_signal_calculation_test_data/` — the js4028 mtDNA BAM
(3,171 reads, chrM, ~250-666x) with its `perbase_signal` output as the oracle, plus nine
edge-case BAMs from `make_dtw_test_cases.py`. Note that the js4028 BAMs under
`data/uncalled4/` are **symlinks** into `data/mtDNA/` (the pre-`^u` staging workaround);
copy from `data/mtDNA/` or use `rsync -L`.

**Result against the mtDNA oracle (2026-09-30): PASSED on BOTH strands, and the two do
NOT match byte-for-byte — by design.** Forward: 1,528 reads, 264 NaN positions skipped,
16,560 rows. Reverse: 1,643 reads, 334 skipped, 16,560 rows. Peak 2 windows open in
both. Read counts match the BAM and row counts match the oracle exactly. Chromosome,
position, nucleotide and **coverage are identical on every row of both strands**, so the
decode, the strand filter, the coordinate mapping (including the reverse-strand `mpos`
flip) and the NaN handling all agree. The mean and the four quantiles differ in the last
printed digit on a minority of rows, worst case 5e-6.

**The cause is in `uncalled4 convert`, not in either implementation.**
`io/tsv.py:67` writes the TSV with `float_format="%.6g"`, so the oracle's statistics
were computed from `dtw.model_diff` values already rounded to **6 significant digits**.
The BAM-direct path never serialises, so it keeps the full float64. Six significant
digits costs up to 5e-6 absolute near 1.2 and 5e-8 near 0.04, which is why the largest
gap in the mtDNA comparison is at a position whose deviation is -1.2233.

The per-column profile is the signature of `%.6g` and of nothing else. Differing rows
out of 16,560 (forward / reverse), worst absolute difference:

| mean | q25 | q75 | q025 | q975 | mean_sq |
|---|---|---|---|---|---|
| 140 / 131 | 1022 / 1208 | 1191 / 1327 | 3080 / 3092 | 2897 / 3013 | 182 / 260 |
| 1e-6 | 4e-6 | 3e-6 | 5e-6 | 5e-6 | 1e-6 |

**The 5e-6 worst case is the theoretical ceiling, hit but never crossed**: six
significant digits on a value in [1,10) leaves five decimals, and the model's
`norm_max` is 5.0 so deviations live in that decade. The outer quantiles drift most
(~19% of rows) because they sample the tails where the values are largest and `%.6g`'s
relative rounding costs the most absolute error; the inner quantiles less (~7%); and
mean and mean squared least (~1%), averaging hundreds of values so errors cancel.
Column 10 is the one phase 3b consumes via `-f 10`.

Where they differ, the BAM path is the correct one. Do not "fix" this toward the
oracle. `compare_to_oracle.py` in the test data directory reports per-column agreement,
fails loudly on any chr/pos/nt/coverage mismatch (a real decode bug), and with
`--prove-precision` re-runs the decode applying `%.6g` per observation and requires
byte-identity with the oracle — turning the diagnosis into a proof rather than an
argument. `run_case_tests.sh` drives the whole nine-case set through convert + the
pre-rewrite script + the comparison, and refuses to run if the git ref it recovers the
oracle generator from already contains the rewrite.

### `samtools view | head -1` is a silent lie under pipefail (js4022, Oct 2026)

`igv_coverage_bigwig` tested for an empty BAM with:

```bash
if ! samtools view {input.bam} | head -1 | grep -q .; then
    touch {output.bw}      # "No reads"
```

Snakemake wraps every shell block in `set -euo pipefail`. `head -1` exits after one
line and closes the pipe, `samtools view` dies of **SIGPIPE (141)**, and `pipefail`
promotes that to the pipeline's exit status — so `!` is true and the rule concludes the
BAM is empty. `grep -q` succeeding is irrelevant.

**It is size-dependent, which is why it survived so long.** On a small BAM samtools
finishes writing before `head` exits, there is no SIGPIPE, and the test is correct.
js4022's 14-26 GB strand-split BAMs failed every single time: all 12 bigWigs came out
**0 bytes**, each with a matching log line reading `No reads in … — creating empty
bigWig` next to a 24 GB BAM and a 3.5 MB index. Reproduced outside the pipeline with a
2M-line file: `set -o pipefail; cat big | head -1 | grep -q .` exits **141**; without
`pipefail`, 0.

**Fix: count from the index.**

```bash
N_READS=$(samtools idxstats {input.bam} | awk '{n += $3 + $4} END {print n + 0}')
if [[ "$N_READS" -eq 0 ]]; then
```

`samtools idxstats` reads only the `.bai` — already a declared input of the rule — so it
is instant on a 24 GB BAM instead of streaming it, and `awk` drains its input so it
cannot SIGPIPE. The non-empty branch now logs the read count, so "ran correctly" and
"silently decided it was empty" are distinguishable in the log.

**Rule of thumb: never put `head -N` downstream of a long-running producer in a
pipeline whose exit status you test.** `head` closing the pipe is normal and expected;
`pipefail` turns it into a failure. Either read from an index or a small file, or
compute the thing and check the *result* was non-empty afterwards — which is what
`20261002_coverage_bigwigs.sh` in the js4022 project directory does, and why it would
have produced correct bigWigs here.

Audited the rest of the toolkit for the same shape: `Alignment_stats.sh:253,257`,
`bg_to_bw.sh:137`, `react_dens.sh:138` and `bin/nanoprint:493` all feed `head` from
`grep`/`cut` over small files, where the producer finishes first, and all sit in command
substitutions whose status is not tested. None need changing.

### `conda activate` does not work in a batch job — SLURM_CONFIG.sh now avoids it (js4022, Oct 2026)

`SLURM_CONFIG.sh` generated this into every script it emitted:

```bash
module load anaconda
conda activate ${CONDA_ENV}
```

`conda activate` is a shell **function**. It does not exist in a non-interactive batch
shell, and generated scripts carry no `set -e`, so the call fails and the job proceeds
on whatever python the anaconda module provides. On Roar that python has numpy and
snakemake but **not pysam or uncalled4** — so every rule through phase 2 succeeds and
only the signal rules notice, which is the worst possible failure shape.

**Three js4022 jobs were lost to it, and two plausible fixes did not work:**

| Attempt | Job | Result |
|---|---|---|
| `conda activate <name>` | 55925757 | python3 = base anaconda |
| `conda activate /abs/path/to/env` | 55927396 | python3 = base anaconda |
| `source "$(conda info --base)/etc/profile.d/conda.sh"` then activate the abs path | 56009102 | python3 = base anaconda |

No conda error appeared on stderr in any of them. Sourcing the hook — the textbook fix —
did not help either, so the cause is not simply the missing function.

**What works: put the env's `bin` on PATH.** Job 56120020, first clean run:

```bash
export PATH="${CONDA_PREFIX_WANTED}/bin:${PATH}"
```

Unlike `conda activate`, that cannot silently no-op. `conda activate` is still attempted
afterwards, non-fatally, for packages that need their activation scripts — and with PATH
set first it does then take (`CONDA_PREFIX` came out correct in 56120020), so ordering is
what mattered.

**The generator now also:**
- Resolves `--env` to an absolute prefix **at generation time**, since PATH needs a path
  and `--env` accepts a name. An unresolvable name fails immediately with the absolute
  form to use, instead of after a queue wait.
- Emits a preflight that **asserts `command -v python3` equals `<prefix>/bin/python3`**.
  This is the check that matters: the failures were the wrong *interpreter*, not missing
  packages, and an import test alone would pass on a base install that happened to carry
  pysam while everything else was still wrong. Then it imports `numpy, pysam`, requires
  snakemake and samtools, and warns (not fails) on bedtools/UCSC/uncalled4, which only
  some phases need. Non-zero exit before snakemake starts.
- Writes the preflight to **stderr**. Stdout on `/storage` lags far enough that a `.out`
  file can look empty while the job has already finished — that cost an hour of
  misdiagnosis on 56009102.
- Fixes `$SLURM_QUEUE` → `$SLURM_JOB_PARTITION` in the banner, unset since the generator
  was written, which is why every log to date printed a blank `Partition:` line.

Verified by generating scripts against stub conda/snakemake and running them: a name
resolves to a prefix; an unresolvable name fails at generation; and the generated
preflight correctly rejects both a wrong interpreter and an env missing pysam, while
passing a healthy one.

`js4022_.../20261002_submit_nanoprint.sh` is the hand-written reference implementation
this was derived from, and additionally carries a disk precheck for the phase 6 split
BAMs.

### Phases 2c/3c: direct modification calling by sample comparison (js4031, Oct 2026)

A third readout next to per-base error and DTW signal deviation: every read is tested
base by base against a canonical k-mer signal model built from the relationship's
control, and the track is the **fraction of reads called modified**. The method is
Rembo's (P2-seq preprint: per-k-mer n/mean/SD from the untreated sample after a 15-MAD
filter, restricted to k-mers aligned without mismatch or indel; z-score; two-sided
Gaussian p; modified at p < 0.02). The test is Tombo's `model_sample_compare`
(`tombo_stats.py compute_sample_compare_read_stats`), including optional Fisher's-method
smoothing along the read. Neither tool is a dependency — Tombo cannot read POD5/R10 and
Remora has no sample-comparison test — the statistics are ported into
`workflow/scripts/mod_calling_common.py`.

**Enabled by CONFIG, off by default:**

```
^mod-calls	uncalled4
^mod-calls	remora
^pod5	<raw_sample>	/path/to/pod5        # raw signal for a ^u sample (remora only)
^remora-levels	/path/to/9mer_levels_v1.txt  # REQUIRED with remora: signal mapping refinement
^mod-pool	<name>	<control>	<control> ...    # optional: a model pooled over controls
```

**Two backends, one test.** Both hand the shared code `(position, level, k-mer)` per read:

| | `uncalled4` | `remora` |
|---|---|---|
| Level | `dtw.current` from the Uncalled4 BAM | `trimmean` from `Read.compute_per_base_metric` |
| Mapping | Uncalled4 DTW | move table, refined against `^remora-levels` (required) |
| K-mer | `seq.kmer` (pore model 9-mer, shift 6) | centred 9-mer (4+1+4); `--kmer-context` overrides |
| Needs | `has_signal()` | that, plus pod5 (`^r` path or `^pod5`), `ont-remora`, `pod5` |

The remora backend reads the **Uncalled4 BAM** as its alignment (it keeps `mv`/`ts`), so
both backends score exactly the same reads. No MD tag is needed: Remora's
`get_reference_sequence()` wants one and minimap2 is not run with `--MD`, so `ref_seq` is
filled from the FASTA and `compute_ref_to_signal()` re-run. A model is refused by
`perbase_mod_calls.py` unless backend, k, k-mer context and level table all match the run
— levels from the two backends differ in units and in which base they belong to.

**Files:**

```
data/kmer_model/{backend}/{genome}/{model}.tsv                                      kmer_signal_model
data/perbase_mod_null/{backend}/{genome}/{member}_vs_{model}_{strand}.hist.tsv      perbase_mod_null (fpr only)
data/perbase_mod/{backend}/{genome}/{thr}/{raw_sample}_vs_{model}_{strand}.txt.gz   perbase_mod_calls
data/mod_reactivity/{backend}/{genome}/{thr}/{model_set}/{sample}_{strand}.txt.gz   calculate_mod_reactivity
```

`{model}` is a control's raw_sample name or a `^mod-pool` name; `{model_set}` is
`matched` or the pool name; `{thr}` is `p0.02`, `fpr0.02`, … from `mod_pval` / `mod_fpr`.

`perbase_mod` columns: chr, pos, nt, coverage, modified fraction, modified reads, mean z,
mean |z| (1–5 match perbase_error). `mod_reactivity`: chr, pos, nt, treatment − control
modified fraction, then both coverages and both fractions. Whole-genome files merged by
contig and position in `mod_reactivity.py` — no per-chromosome split, so no
`genome_specific_rules.smk` entry.

**Design decisions worth keeping:**

- **The control is scored on reads the model never saw.** Reads are split in two by
  `crc32(read name)`: the model takes half A, the control is scored on half B
  (`--half`), the treatment on all reads. Scoring the control against a model built from
  the same reads is circular and understates the background.
- **Matched and pooled control models are built side by side.** `matched` is the
  relationship's own control. `^mod-pool` builds one model from several controls
  (`kmer_signal_model.py -i a.bam b.bam …`) for every relationship whose control is a
  member; members are scored on their held-out half B. Reactivity under the two is the
  sample-to-sample reproducibility of the canonical signal: a batch offset between
  controls widens the pooled SD and shifts its mean, so pooled calls lose sensitivity
  and the control's own modified fraction moves off the threshold. For a direct
  control-vs-control check, request `data/perbase_mod/…/{thr}/{ctrlB}_vs_{ctrlA}_{strand}.txt.gz`
  by name — a control that is not in the model is scored on all its reads.
- **Two ways to set the call threshold, selectable together.** `mod_pval` (default
  0.02) trusts the Gaussian null. `mod_fpr` takes the cutoff that fraction of the
  model's held-out control reads exceed: `perbase_mod_null` histograms the statistic
  (|z|, or −log10 p under Fisher) for each member's half B, both strands, in 0.01 bins,
  and `perbase_mod_calls.py --fpr F --null-hist …` pools them. One global cutoff, not
  per position or per k-mer. The histogram records the model path, statistic and Fisher
  lag and is refused if they differ. Each threshold writes under its own `{thr}/`.
- **The Remora k-mer is a centred 9-mer.** The R10 pore has two reader heads, so there
  is no single dominant base; the level table's `determine_dominant_pos` is not used
  for the context.
- **Background is ~the p-value threshold, not zero.** A Gaussian null flags 2% of
  unmodified observations at p < 0.02 by construction. The control's modified fraction
  measures it; reactivity subtracts it.
- **The mismatch/indel filter applies to the model only.** A modified base is what makes
  the basecaller err, so filtering the scored sample would remove the signal. The mask
  is from CIGAR + query + reference with a ±(k−1) flank, which covers every k-mer that
  can contain the position whichever base the level is registered to.
- **On a short reference the "k-mer" model is a per-position model** — a few hundred
  9-mers, each at one position and strand. Correct there, but not transferable; the
  k-mer keying is what makes the same code meaningful on a plasmid or genome.
- **`--max-obs-per-kmer` (20000) is an exact uniform sample**, by random priority, not
  "the first N" — a coordinate-sorted BAM would otherwise fill each k-mer from one locus.
- **A requested backend that cannot run prints a WARNING at parse time** naming the
  relationship, instead of dropping out of the DAG (the js4022 `^s` lesson).
- Thresholds are `--config` keys: `mod_pval`, `mod_mad`, `mod_min_kmer_obs`,
  `mod_fisher_lag`, `mod_max_obs_per_kmer`, `mod_per_read` (per-read z/p table, written
  under `data/perbase_mod_reads/`, untracked).

**Tested / not tested (2026-10-07).** `workflow/tests/test_mod_calling.py` runs the
shared code and all three scripts on simulated reads through a stand-in source: the
held-out control comes back at 2.0% modified, planted 60% and 25% sites are recovered,
a model from the other backend is refused, an fpr of 0.02 on a Gaussian null lands on
|z| > 2.33 (and above 4 on a t(3) null), and a model pooled over two controls offset by
a batch effect has the expected mean and widened SD. A snakemake 9.27 dry run with two
`^u` relationships, `^pod5`, a `^mod-pool` and `mod_fpr=0.02` schedules, per backend,
3 models, 8 null histograms, 32 call jobs and 16 reactivity jobs.
At the time of this note neither backend had been run on real data (written without
uncalled4, pod5 or remora installed). **Both have since run successfully on js4031**
(hermes, 2026-10-08 onward) - see "first run on real data" below for what that run
found and fixed. The checks for a first run on a new dataset, in order:

1. uncalled4: `aln.dtw.current` and `aln.seq.kmer` decode with `layers=["dtw"]` and are
   the same length as `aln.seq.pos` (the script exits if not). No start-up warning about
   the k-mer encoding.
2. remora: reads are found in the pod5 (`reads missing from pod5: 0`), `reads failed`
   is a small minority, and positions line up — a strongly reactive T should sit within
   a few bases of the same T in the uncalled4 track.
3. Both: held-out control modified fraction ≈ `mod_fpr` (under `mod_pval` it was
   3.5-4.6% on js4031, not 2%); mean z ≈ 0.

### TO CHECK: concatemer reads may bias against modified units (js4031, Oct 2026)

**Status: open question, not measured. No code changed.**

Short blunt-ended duplexes ligate to each other during LSK114 library prep, so many
reads are concatemers of the ~88-nt unit. The reference is one unit long, so minimap2
reports one **primary** alignment (the best-scoring unit) and the others as
**supplementary**. `Filter_alignments.sh` is hardcoded to
`samtools view -q 20 -F 0x100 -F 0x800`, so only the primary survives and Uncalled4
aligns signal for that one unit.

Measured on `dGd_B-DNA-5mMMnO4_js4021-2` vs `G4_strand` (`samtools flagstat`, aligned BAM):

| | Count |
|---|---|
| Reads | 871,786 |
| Primary mapped | 562,147 (64.5%) |
| Unmapped | 309,639 (35.5%) |
| Supplementary | 376,105 — 40% of all aligned units |

**The concern (Jacob):** the primary is the best-scoring unit, and permanganate-modified
bases cause basecall errors, which lower the alignment score. In a treated sample a
concatemer's unmodified unit would be kept over its modified one, biasing every track —
per-base error, DTW signal and modification rate — toward lower reactivity. The control
is unaffected, so the bias would not cancel in treatment − control.

**Decision:** leave the filter alone. Depth is not the issue (~90k reads per construct
per strand without the supplementary units), and keeping them risks breaking Uncalled4
and Remora:
- minimap2 hard-clips supplementary records by default while the `mv` tag copied onto
  each record still describes the whole read; `-Y` (soft clip) would be needed in
  `Map_reads.sh`.
- Whether `uncalled4 align` correctly handles several alignments of one read is
  unverified (its source does not filter on the supplementary flag).
- `RemoraLevels` skips supplementary records, and `^u` handling, QC and the notes
  above all assume one record per read.

**The check to run, after the js4031 run finishes:** compare per-base error (and
modified fraction) in a treated sample between
1. reads with **no** supplementary alignment — single units, no selection possible, and
2. primaries from reads that **do** have a supplementary alignment (`SA` tag present).

Split the filtered BAM on the `SA` tag (`samtools view -d SA` / `-e '![SA]'`) and run
`perbase_error.sh` on each half. Do the same split on the matching control as the
null. If (2) is less reactive than (1) in the treated sample but not in the control,
the bias is real. Then the options are: restrict the analysis to single-unit reads
(simple, costs depth), or add an opt-in setting to keep supplementary units (`-Y` in
mapping, configurable filter flag, and a proof on concatemer reads that each unit's
signal lands on the right reference positions in both backends).

**Also unexplained: 35.5% of reads do not map.** Likely very short or adapter-only
reads, possibly the `lr:hq` preset failing to seed on fragments shorter than a unit.
Look at the length distribution of the unmapped reads (`samtools view -f 4`).

### bigWig steps: "no positions passed the filter" is not an error (js4031, Oct 2026)

`bg_to_bw.sh` exited 1 when no position cleared the significance threshold, which
stopped the whole js4031 run at 15:13 on 2026-10-07:

```
Significance level: p < 0.01
Reactivity threshold: >= 0.0145786
Error: No positions passed the filter. Cannot create bigWig.
```

On a genome that never happens — some position always passes. On an 86-nt contig it
is ordinary, and it is guaranteed for a sample on a reference it does not contain:
the failing jobs were `dGd_G4-5mMMnO4_js4001-3` on `Reverse_complement` (a G4 library
has no perfect reverse complement) and on the `rev` strand of `G4_strand` (the same
missing strand seen from the other reference).

**Fix:** `bg_to_bw.sh` now warns, writes a **0-byte placeholder** and exits 0 — the
convention `igv_coverage_bigwig` already uses, since `bedGraphToBigWig` cannot write
an empty bigWig. `Merge_bigwig.sh` skips 0-byte inputs, and writes a 0-byte output
itself when every chromosome was empty. The warning reports how many positions the
input held, so "nothing passed" is distinguishable from "nothing was there".

**A second bug this uncovered in `Merge_bigwig.sh`:** `bw_file=$(get_file_for_chr "$chr")`
under `set -euo pipefail`. The function returns 1 for a chromosome with no input file,
and a failing command substitution in a plain assignment ends the script immediately
with no message — the log just stops after "Converting bigWig files...". It had never
fired because every chromosome always had a file. Now `$(get_file_for_chr "$chr" || true)`.

Tested with the real UCSC tools: nothing passes → 0-byte file, exit 0; one empty + one
real → merged bigWig holding the real chromosome; all empty → 0-byte output, exit 0;
all real → unchanged. **A 0-byte `.bw` is not a valid bigWig**: IGV and
`bigWigToBedGraph` will refuse it, so check file size before loading these tracks.

**Same day, second failure in the same script — the silent one.** The log ended at
`Parsing significance threshold from header...` with exit 1 and no error text. Cause:

```bash
THRESHOLD=$(grep "$SIG_PATTERN" "$INPUT" | grep -oE '...' | head -1)
```

When `react_to_bg.sh` finds no negative reactivity values it has no null distribution,
so it writes the header `# Reactivity bedGraph - No significance thresholds (null
distribution empty)` with no `p < ...` lines. `grep` then matches nothing, `pipefail`
fails the pipeline, and `set -e` ends the script inside the assignment — before the
"Could not find threshold" message two lines below could ever print. This is the third
instance of one pattern in this file (`((var++))`, `get_file_for_chr`, now this):
**under `set -euo pipefail`, a command substitution that can legitimately fail needs
`|| true`, and the emptiness check after it is what reports the problem.**

Now: `|| true` on the substitution; a bedGraph with the no-thresholds header (or no
data lines) gets the 0-byte placeholder and a warning; a header that should have had
the threshold and does not is still a hard error, with the header printed. The number
pattern was also widened from `[0-9]+\.[0-9e+-]+` to `[0-9][0-9.e+-]*` — the old one
could not match a threshold R prints as `5e-04` or `0`, which would have hit the same
silent exit. `react_dens.sh` had the identical line and got the same two changes.

Tested: no-null header with data → placeholder; no data → placeholder; header missing
only the requested level → exit 1 with message; `5e-04` threshold → parsed, bigWig
written; the two earlier cases unchanged.

### Phases 2c/3c: first run on real data (js4031, 2026-10-08, hermes)

**uncalled4 backend: works.** `aln.dtw.current` / `aln.seq.kmer` / `aln.seq.pos` decode
at equal length, no k-mer encoding warning, 0 reads failed. Example,
`dGd_G4-0mMMnO4_js4021-1` on `PolyT_reverse_complement`: 93,661 half-A reads, 6.88 M
observations of which 4.70 M (68%) sit in error-free k-mers, 240 k-mers modelled, 2,508
removed by the 15-MAD filter. Every model on the correct reference built.

**The held-out control is NOT at 2%:** the same sample scored on half B came out at
**3.62% modified** at p < 0.02. The Gaussian null understates the tails of the real level
distribution by nearly a factor of two. Nothing is broken — this is the case `mod_fpr`
exists for — but it means p < 0.02 and fpr 0.02 are genuinely different thresholds on
this data, and the control's modified fraction must be subtracted, never assumed.

**remora backend: every job failed** on
`TypeError: DatasetReader.reads() got an unexpected keyword argument 'missing_ok'`.
Only the single-file `pod5.Reader.reads()` takes `missing_ok`; `DatasetReader.reads()`
(pod5 0.3.49, `dataset.py`) takes `selection` and `preload` and passes
`missing_ok=True` to each file's reader itself. Argument removed. Written from memory of
the wrong class's signature, with pod5 not installed to check against.

**A sample with no reads on a reference is no longer a failed job.**
`dGd_B-DNA-0mMMnO4_js4021-1` has 0 reads on `PolyT_reverse_complement`, and
`kmer_signal_model.py` exited 1 on the empty model, which fails the workflow's exit
status for an off-target pair. Now, matching the phase 0 convention: **0 candidate
reads** → warning, empty model, exit 0; `perbase_mod_calls.py` against an empty model →
warning, empty output; an fpr cutoff from an empty null → infinity, nothing called.
Reads present but none with an error-free k-mer is still a hard error — that is not an
empty sample.

**`^mod-pool` lines split on any whitespace**, not only tabs: a line pasted from a chat
arrives with spaces, and tab-only splitting glued it into one long pool name.

**The Remora level table is required, not optional (2026-10-08).** The first Remora
model that built, without `^remora-levels`, had per-k-mer SDs of 0.4-1.0 where the
k-mer means span ~2 units, and means that disagreed with medians. With
`kmer_models/dna_r10.4.1_e8.2_400bps/9mer_levels_v1.txt` the same k-mers came out at
0.05-0.13 (AAAACCCGC 1.00 -> 0.11; AAAGGGGGC 1.06 -> 0.05), the same order as
uncalled4. Unrefined, base boundaries are the basecaller's moves at a stride of 6
samples against ~12 samples per base. The workflow ran to completion either way, which
is the problem: `CONFIG.sh` now exits if `^mod-calls remora` has no `^remora-levels`,
and `RemoraLevels` exits if `--levels` is missing, so a remora target requested by
name cannot bypass it either. A table path that does not exist yet is still only a
warning, like every other not-yet-staged input.

**Results of the first full run** (both backends, matched and pooled, p0.02 and fpr0.02)
are summarised in the js4031 project `CLAUDE.md`: held-out controls at 3.5-4.6% under
p < 0.02 and ~2% under fpr 0.02 (cutoff |z| > 2.9-3.1 in both backends); treated PolyT
strand 5-6% against ~2%; the two backends agree. **Several defaults are due a second
look before these numbers are used** (Jacob, 2026-10-08) - nothing has been decided:
`mod_pval`/`mod_fpr` and the global cutoff, `mod_min_kmer_obs` (30),
`mod_max_obs_per_kmer` (20000), `mod_mad` (15), the +/-(k-1) clean flank, the Remora
k-mer context (4,4) and trim, and Fisher smoothing (off).

### Tunable alignment filter and the modification-calling parameter sweep (js4031, 2026-10-08)

**Why.** On js4031 the MAPQ >= 20 filter removes most of what permanganate does to the
PolyT strand: in treated G4 libraries only 10-14% of mapped PolyT reads pass it, against
~60% in controls (rep 2: 12,319 mapped -> 1,734 passing). The reads it removes are the
modified ones. Model oligos are also the only data small enough to tune the mod-calling
defaults on; the genome datasets are far too large to sweep.

**`filter_mapq` (main workflow).** `Filter_alignments.sh -q N`, set by
`--config filter_mapq=N` (default 20, behaviour unchanged). The command is now
`samtools view -q N -F 0x904`: unmapped, secondary and supplementary are always
removed. Unmapped is excluded by flag because unmapped reads carry MAPQ 0, so `-q 0`
alone would pass them to uncalled4. Supplementary stays out for the reasons in the
concatemer note. Changing the key reruns everything from the filter down, in place.

**The sweep (`workflow/sweeps/mod_sweep.smk`)** compares settings side by side without
touching the main outputs. It `include`s the generated `Snakefile` (for the samples,
relationships, pod5 paths, pools and the phase 0/2c helpers) and defines `sweep_all`
before the include so that it, not `rule all`, is the default target.

```bash
snakemake -s workflow/sweeps/mod_sweep.smk --cores 30 --keep-going \
    --config sweep_table=workflow/sweeps/mod_sweep_example.tsv
```

One row of the table = one parameter set: `set backend mapq mad max_obs flank scale
min_kmer_obs fisher_lag threshold`. Everything goes under `sweep/`, keyed by parameters,
so sets sharing a filter or a model share files:

```
sweep/filtered_alignments/mapq{q}/{genome}/{raw_sample}.bam       re-filtered data/aligned_reads
sweep/uncalled4/mapq{q}/{genome}/{raw_sample}.bam                 signal re-aligned
sweep/kmer_model/{backend}/mapq{q}/mad{m}_cap{c}_flank{f}/{genome}/{model}.tsv
sweep/perbase_mod/{backend}/mapq{q}/{model tag}/{thr}_min{n}_fl{l}_{scale}/{genome}/…
sweep/tables/{name}/positions.tsv.gz, summary.tsv, manifest.tsv   mod_sweep_table.py
```

- **A set at the main workflow's MAPQ reuses `data/uncalled4/`** instead of re-aligning,
  which also makes it the exact baseline. Pass `filter_mapq=` to the sweep if the main
  run did not use 20.
- A `^u` sample has no pre-filter reads and can only be in sets at that MAPQ; the sweep
  raises a named error otherwise.
- `sweep_relationships=`, `sweep_genomes=`, `sweep_pools=true`, `sweep_name=` narrow or
  extend it. The example table is 24 mod-calling settings, each run identically at
  three filters (MAPQ 20, 10, 0) and with both backends = 144 sets, named
  `<backend>_q<mapq>_<setting>` so a setting lines up across filters. One factor at a
  time around the defaults, mostly at fpr 0.02 so sets are compared at equal background.
  On js4031 (15 samples, 3 references) that is roughly 18,000 jobs.
- `summary.tsv` reports per set x relationship x contig: coverage, `background` (the
  control's realised modified fraction), mean and max reactivity, reactivity at T vs
  non-T, and `n_reactive`. It ranks nothing.

**Options, and where each is set** (sweep column; main-workflow `--config` key):

| What | Sweep | Main | Default | Script flag |
|---|---|---|---|---|
| Minimum MAPQ | `mapq` | `filter_mapq` | 20 | `Filter_alignments.sh -q` |
| Signal backend | `backend` | `^mod-calls` | — | `--backend` |
| Model outlier filter (x MAD) | `mad` | `mod_mad` | 15 | `--mad` |
| Observations kept per k-mer | `max_obs` | `mod_max_obs_per_kmer` | 20000 | `--max-obs-per-kmer` |
| Model error-mask flank | `flank` | — | k-1 | `--clean-flank` (new; -1 = off) |
| Centre/spread of the test | `scale` | — | mean, SD | `--scale sd\|mad` (new) |
| Minimum k-mer observations to score | `min_kmer_obs` | `mod_min_kmer_obs` | 30 | `--min-kmer-obs` |
| Fisher window along the read | `fisher_lag` | `mod_fisher_lag` | 0 | `--fisher-lag` |
| Threshold | `threshold` | `mod_pval` / `mod_fpr` | p 0.02 | `--pval` / `--fpr` |
| Control model | `sweep_pools` | `^mod-pool` | matched | — |

Not wired into the sweep, each needing a decision or new code first: the Remora k-mer
context (`--kmer-context`, default 4,4) and its per-base trim and refinement iterations;
a per-k-mer or per-position cutoff in place of the global fpr cutoff; the half-A/half-B
split fraction; using dwell (`dtw.length`) as a second signal; keeping supplementary
alignments.

**Caveat for unfiltered sets on js4031 - corrected.** An earlier version of this note
said VEGF-WT and VEGF-NMR are near-identical and would be mixed at `mapq 0`. That was
asserted without looking at the sequences and is wrong: on `G4_strand` and
`Reverse_complement` the three constructs share only the two constant spacers (longest
common run 15-18 nt) and have different 20-nt flanks, as Jacob pointed out. What IS
shared is on `PolyT_reverse_complement`: all three constructs have an identical 46-nt
core (spacer - polyT - spacer), flanked by 20 unique bases on each side. A full-length
PolyT read is assignable from its flanks; one with a truncated or badly called flank is
not, and that is true of cMYC as well as the two VEGFs. So at `mapq 0` some PolyT reads
may be assigned among the three constructs arbitrarily. How many has not been measured.

**Tested / not tested.** Filter on a hand-made BAM: default identical to the old command;
`-q 0` keeps MAPQ 0 primaries and still drops unmapped, secondary and supplementary.
`--scale mad` and `--clean-flank` are covered in `test_mod_calling.py`. The sweep
dry-runs under snakemake 9.27 on a synthetic two-relationship workspace (362 jobs for
the example table) with the right commands; `mod_sweep_table.py` was run on hand-made
call files. **The sweep has since been run on real data:** the 144-set example table on
js4031 (hermes, 17,786 jobs) completed, and the workflow defaults were chosen from its
tables (see "New workflow defaults" below). The Default column in the table above is
as of this note; MAPQ, Fisher window and threshold changed afterwards.

**Use `--rerun-triggers mtime` after the `filter_mapq` change (js4031, 2026-10-08).**
Adding `params: mapq` and `-q {params.mapq}` to `filter_alignments` changed that rule's
code and params, so Snakemake's provenance triggers want to rebuild every existing
`data/filtered_alignments/` BAM and the `data/uncalled4/` BAMs behind them — the first
sweep dry run on hermes scheduled 45 `filter_alignments` + 45 `uncalled4_align` jobs it
had no reason to run. The rebuilt files would be identical (the default filter selects
the same reads), but it costs 45 signal alignments and re-stamps the main outputs, which
then makes everything downstream of them look stale. With `--rerun-triggers mtime` the
same dry run schedules only `sweep_*` rules (17,786 jobs for the 144-set example table).
Pass it to the sweep and to the next main-workflow run on any project whose filtered BAMs
predate this change. Both `mod_sweep.smk` usage lines should be read as including it.

### Phase 2d: per-read, per-nucleotide tables, behind `^per-read` (js4031, 2026-10-08)

The single-molecule, single-nucleotide view is central to this project but one row per
aligned base per read is impractical at genome scale (js4022 would be ~9.5e9 rows per
sample strand), so these tables are **off by default** and built only when CONFIG asks:

```
^per-read	uncalled4     data/perread_signal/uncalled4/{genome}/{raw_sample}_{strand}.tsv.gz
^per-read	remora        data/perread_signal/remora/{genome}/{raw_sample}_{strand}.tsv.gz
^per-read	mod-calls     data/perread_mod/{backend}/{genome}/{thr}/{raw_sample}_vs_{model}_{strand}.tsv.gz
```

- **Signal tables** (`perread_signal.py`, rule `perread_signal`): `read_id chr pos strand
  nt kmer level level_sd dwell`, plus `model_diff` for uncalled4. Rows are in reference
  order within a read on either strand.
- **Call tables** (`perbase_mod_calls.py --per-read`, rule `perread_mod_calls`):
  `read_id chr pos strand level z p called`. `called` is new and is the call at that
  run's threshold, which is why `{thr}` is in the path. One table per `^mod-calls`
  backend x threshold x control model, for treated and control.
- All three share `read_id`, `chr`, `pos`, `strand`, so a molecule can be followed from
  either backend's signal to its calls.

**The uncalled4 table does not come from `uncalled4 convert`.** That TSV's index columns
are `seq.name, seq.pos, seq.strand, aln.id`, and `aln.id` is a running number per file,
not the read name, so it cannot be joined to the Remora or call tables - which defeats
the point. (`aln.read_id` exists as a layer in the uncalled4 source, but whether
`--tsv-cols` accepts it is untested, and `dtw.base` looked just as valid and was not.)
The table is written from the BAM's DTW tags by the same decoder the mod calling uses,
with `sam.query_name`. `uncalled4_convert_tsv` is unchanged and can still be requested
by name.

**Design notes.**
- `perread_mod_calls` is a separate rule that re-scores the sample, not an extra output
  of `perbase_mod_calls`: a rule's outputs cannot depend on a CONFIG flag without
  defining the rule twice, and a per-read file written as an untracked side effect (the
  old `mod_per_read` config key, now removed) is not rebuilt when the flag is turned on
  after the per-position files exist. The cost is scoring twice, only when asked.
- `CONFIG.sh` rejects `^per-read mod-calls` without a `^mod-calls` line, and
  `^per-read remora` without `^remora-levels`.
- The extra uncalled4 columns (`dtw.current_sd`, `dtw.length`, `dtw.model_diff`) are read
  defensively: if an attribute is missing or the wrong length the column is `NA` and the
  log counts `reads without <attr>`, rather than the table failing. `dtw.current`,
  `seq.kmer` and `seq.pos` are proven on real data; the three extras are not.
- Removing the `per_read` param changed `perbase_mod_calls`' code, so the main workflow
  will want to rebuild existing calls unless run with `--rerun-triggers mtime`.

**Tested / not tested.** `test_mod_calling.py` writes signal tables for both strands
through the stand-in source and checks row count, reference order, strand, reference
base, k-mer, NA handling and that every signal row has a matching call row; and that
`--per-read` alone gives the same table as with `-o`. Six CONFIG variants dry-run as
intended (off by default; all three on = 8 `perread_signal` + 8 `perread_mod_calls` for
one relationship; the three rejected cases exit with their messages). **Since run on real
data:** all three tables were built for the js4031 manuscript run (38 GB in total), and
reads sampled from the uncalled4 call table were found in all three. On a new dataset, check `reads without current_sd / length / model_diff` is absent
from the uncalled4 log.

### New workflow defaults from the js4031 sweep; `^filter-mapq` (2026-10-09)

Jacob chose `uncalled4_q0_fisher1_fpr02` and `remora_q0_fisher1_fpr02` from the 144-set
sweep, and those settings are now what the workflow does with no overrides:

| Setting | Was | Now | Where |
|---|---|---|---|
| Alignment filter | MAPQ >= 20 | MAPQ >= 0 | `^filter-mapq` in CONFIG (`FILTER_MAPQ`), or `--config filter_mapq=` |
| Calling threshold | p < 0.02 | fpr 0.02 | `--config mod_fpr=` (`mod_pval=` adds a p threshold) |
| Fisher window | 0 | 1 | `--config mod_fisher_lag=` |

Unchanged: mean/SD scale, 15-MAD outlier filter, k-1 error-mask flank, 20,000
observations per k-mer, 30 minimum. **The scripts' own defaults are unchanged**
(`perbase_mod_calls.py` alone still means p < 0.02, no smoothing) - an fpr threshold
needs a null histogram a bare script call does not have. The workflow passes its
settings explicitly.

**MAPQ 0 is a model-oligo result.** Secondary alignments were 0.04% of mapped reads
there. On a genome MAPQ 0 is multimapping, so whole-genome projects should set
`^filter-mapq 10` or `20`; that is why it is a CONFIG line and not only a `--config` key.
**`bin/nanoprint preprocess` follows (2026-10-12, before the merge to main):** it gained
`-q <min_mapq>`, default 0, passed to `Filter_alignments.sh`, whose own default is now 0
as well. A `^u` BAM is filtered once, at preprocess time, and `^filter-mapq` cannot
undo that - so the two defaults have to agree. Whole-genome preprocess runs should
pass `-q 10` or `-q 20`. Older `^u` BAMs, and any reused `<stem>_filtered.bam`, are
MAPQ >= 20. Syntax-checked and the argument validation run; the preprocess path itself
has not been re-run with this change.

Fisher smoothing was scored on a 22-base homopolymer, the ideal case for averaging
neighbours; a window of 1 costs about one base of resolution either side.

Changing these defaults changes rule params, so an existing project re-run without
`--rerun-triggers mtime` rebuilds from the filter down. For js4031 that is intended:
`js4031_manuscript_CONFIG` regenerates everything.

### K-mer model compaction re-sorted the buffer after every read (js4037, 2026-11-05)

`KmerModelBuilder` compacts its buffer to the `max_obs` lowest-priority observations
per k-mer once 20 M observations are buffered, then reset `buffered` to what survived.
When the cap rarely binds - a genome at low depth, where 262,144 9-mers x 1000 is far
more than was seen - nearly everything survives, `buffered` stays above 20 M, and the
next `add()` (one read) triggered another full `lexsort` of 20 M+ values. js4037: both
matched control models (~14 M observations) finished, and both `Bsub_0mM_pool` models
(~22 M) sat at 100% CPU for 4.5 h+, uncalled4 included.

Fix: after a compaction the next one waits until the buffer has doubled
(`compact_at = max(COMPACT_AT, 2 x kept)`), so the cost is amortised O(n log n). The
kept sample is the lowest-priority `max_obs` per k-mer whenever compaction happens, so
the model is unchanged: byte-identical to the old builder on synthetic streams with the
cap binding hard, lightly and not at all; 6.6 s -> 0.14 s on the not-binding case.

### Per-read call rates: `--read-summary` and `sweep_read_summary_sets` (js4037, 2026-11-09)

The per-position tables pool reads, so 3% reactivity cannot be told apart from 10% of
molecules at 30%. In vivo permanganate is expected to be the second kind - it reaches
cells with damaged envelopes and not intact ones - which would dilute the T signal
and any footprint. `perbase_mod_calls.py --read-summary` writes one row per read
(`n_scored`, `n_called`, `n_T`, `n_T_called`, `mean_absz`, span, `qs`), a few MB per
sample where `--per-read` would be ~1 GB on a genome. `ReadLevels` now carries the
read's `qs` tag for it (NaN if absent).

In the sweep it is opt-in: `--config sweep_read_summary_sets=a,b` adds
`sweep_read_summary` (a second scoring pass with the same inputs and options as
`sweep_perbase_mod_calls`; an extra output on that rule would have rerun every set of
a finished sweep) and `sweep_read_table` -> `read_summary_table.py`, which judges
each treated read against the control's own rate distribution within qs bins (the
control's false calls are not binomial: worse reads make more) and reports the
reactive fraction, the share of calls in reactive reads, a dispersion ratio, and T vs
non-T call rates inside and outside the reactive tail. Use a Fisher-lag-0 set for
it: lag 1 copies one modified base into its neighbours' calls and inflates the
per-read spread. Tested on a stub source (counts, the T/A switch on 'rev', qs NA) and
on simulated reads (a 10%-hit sample comes back at 11.7% reactive = 10% + the 1% tail,
T-biased; an unhit one at ~0 excess); not yet run on real data.

### `perbase_mod_calls.py --bam-out`: calls as MM/ML tags (js4038, 2026-11-18)

Writes each read of the strand back out with its calls, for IGV/modkit. Uncalled4 only
(`ReadLevels` now carries the pysam record as `sam`). Encoding in `mod_bam_tags.py`:
- A call is a signal call, not base-specific, so every scored base gets the SAM
  ambiguity code of its own base: `A+A?`, `C+C?`, `G+G?`, `T+T?`. '?' mode: unlisted
  bases were not scored (no model k-mer, no level, deletion), status unknown.
- ML is the binary call: 255 called at the run's threshold, 0 scored and not called.
- MM counts bases of the read as sequenced; reverse reads are reverse-complemented back.
  pysam's `modified_bases` then reports strand 1 and SEQ coordinates for those - correct.
- Existing MM/ML/MN (dorado) replaced; tags outside `KEEP_TAGS` (Uncalled4 DTW tags,
  `mv`) dropped, so the BAM is far smaller than the input. Hard-clipped records get no MM.
- One run per strand; `samtools merge` the two (input order = coordinate order).
Tested: `test_bam_out` (MM/ML of every read decodes to exactly its `--per-read` rows,
both strands) and a 300-read random CIGAR test (indels, soft clips, deleted positions)
against pysam's decoder. **Not yet run on a real Uncalled4 BAM, and IGV/modkit handling of
the ambiguity codes is unverified.**

## Dev note (2026-11-19, js4038): ^f annotates mod-call reactivity too

`annotate_features.sh` takes optional `-m <phase 3c mod_reactivity file>` (whole genome;
other contigs ignored). Output gains `Mod_frac` (treated fraction on Treatment rows,
control fraction on Control rows), `Mod_reactivity` (Treatment rows), and `Feature`,
`Feature_start`, `Feature_strand` so per-site rows in data/annotations_merged are
identifiable. Same windows as the basecall-error columns. `phase5_annotate_features.smk`
passes `data/mod_reactivity/{MOD_BACKENDS[0]}/{genome}/{MOD_THRESHOLDS[0]}/matched/...`
when the sample is in mod_relationships(); otherwise the columns are empty.
`average_feature_annotation.sh` averages the two mod columns; `Plot_annotation.R` adds
two panels (Mod-call Fraction, Mod-call Reactivity) when present. Tested on synthetic
files (annotate + average); the R change is untested (R broken on the laptop).
Known, unchanged: for + features distance 0 is the 1-based position equal to the BED
start, i.e. the base before a 1-nt feature; - features are anchored on the site itself.
