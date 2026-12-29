# NanoPrint toolkit: notes for working on the code

Read README.md for what the pipeline does and how it is run. This file is how the code is
put together and what not to break. `docs/devnotes.md` is the history before the js4041
rewrite (Dec 2026): search it for a surviving script's name to learn why it works as it does.

## Shape

- `bin/nanoprint`: `preprocess` and `demux` (bash, GPU side); `config`, `dry-run`, `run` go to
  `workflow/scripts/nanoprint_cli.py`. `bin/sweep` goes to the same file.
- `nanoprint config` writes an output folder: CONFIG, `mod_settings.tsv`, `manifest.txt`, a copy
  of `workflow/`, `resources/genomes|features/`, then runs `workflow/scripts/CONFIG.sh` there,
  which checks every input and writes the Snakefile. **Runs use the copy in the output folder**:
  after changing the toolkit, rerun `nanoprint config` to copy it over.
- `CONFIG.sh` reads its modification defaults from `workflow/mod_settings_default.tsv`, as if they
  were the first lines of CONFIG. Unknown CONFIG lines are errors.
- Rules: `workflow/rules/`, one file per phase. `common.smk` has the sample helpers.
  Sweep: `workflow/sweeps/mod_sweep.smk`, which includes the generated Snakefile.

| Phase | File | Writes |
|---|---|---|
| 1 | phase1_inputs, phase1b_mapping_stats | MAPQ filter (data/); `mapping_stats_table.csv` |
| 2 | phase2_perbase_error, 2b_signal_deviation, 2c_mod_calling, 2d_current | `results/{g}/error/` |
| 3 | phase3_reactivity | `results/{g}/reactivity/` (text and bigWig) |
| 5 | phase5_annotation, 5b_single_molecule | `annotation/`, `single_molecule/` |
| 6 | phase6_natural_modification, 6b_variants | controls only |
| 7 | phase7_report | `{date}_report.html` |

## Rules for changes

- **Inputs are Uncalled4 BAMs only.** Each is matched to one genome by its @SQ lines.
- **`data/` is temporary**: every output there is `temp()`; `run --keep-all` passes `--notemp`.
  Rules read from `results/` wherever they can, so adding a feature set later reruns only it.
- **Names:** `raw_sample` is a BAM, `sample`/`pair_name` a treated/control pair, `mod_name` a
  BAM scored against a model (`{bam}`, `{bam}_vs_{control}`, `{bam}_vs_{pool}`). Never set a global
  wildcard constraint on a common name such as `{name}`: the sweep includes the Snakefile.
- **Strands:** per-position files are per genome strand (`_for`, `_rev`); their `nt` column is
  the forward reference base, so a T read on `rev` is an A there. Annotation and single-molecule
  files give strand relative to the feature (`+` coding, `-` template) and the genome strand too.
- **No base is special.** Nothing may assume a reagent reacts with T; report per base.
- **Distance 0** is a feature's first base in its own direction (`features.py`), on both strands.
- **Memory:** heavy rules declare `resources: mem_mb`, which `run --mem-max` schedules against.
- Snakemake input names must not be list methods (`reverse`, `index`, `count`, ...).
- bash scripts must run on macOS bash 3.2: no associative arrays, no `mapfile`; expand
  possibly empty arrays as `${a[@]+"${a[@]}"}`.
- Under `set -euo pipefail`: never test a pipeline that ends in `head` (SIGPIPE fails it);
  add `|| true` to command substitutions that may legitimately fail, then check the result.
- Paths may contain spaces (OneDrive): quote BAM and model paths (`{input.bam:q}`).
- Do not decode Uncalled4 tags by hand: use uncalled4's decoder (`Uncalled4Levels`,
  `perbase_signal_deviation.py`). The reverse-strand coordinate flip is easy to get wrong.
- `Map_reads.sh` keeps only the tags on its `samtools fastq -T` allowlist: a tag that a later
  step needs and is not listed disappears without an error. This has happened three times.
- In a SLURM script, put the environment's `bin` on PATH; `conda activate` fails silently there.

## Testing

```
python3 workflow/tests/test_mod_calling.py   # calling, models, current, reactivity, single molecule
python3 workflow/tests/test_bam_stats.py     # stats table against samtools
python3 workflow/tests/test_features.py      # distances, windows, strands
python3 workflow/tests/test_report.py        # report summaries
```

None needs uncalled4 or real data. For the whole pipeline, run `nanoprint config / run` on
small synthetic BAMs with a stand-in `uncalled4` module on PYTHONPATH (it only has to provide
`Config`, `Tracks` and `sam_to_aln` returning positions, k-mers and levels). Real-data checks
are listed in the js4041 project notes.
