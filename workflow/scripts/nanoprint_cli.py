#!/usr/bin/env python3
"""
nanoprint_cli.py - 'nanoprint config / dry-run / run' and 'sweep config / dry-run / run'.

Called by bin/nanoprint and bin/sweep; run '<program> <command> -h' for the options.

config   Sets up an output folder: copies this toolkit's workflow/ and the genomes and
         features into it, writes CONFIG, manifest.txt and the Snakefile (through
         CONFIG.sh, which checks every input). Rerun it to change settings; results stay.
dry-run  Lists the jobs a run would do (snakemake -n).
run      Runs the pipeline, or with --slurm writes a batch script for Roar Collab.

sweep config / dry-run / run   Compares modification-calling settings on a folder set up by
         'nanoprint config': each set of the sweep table is run side by side under sweep/,
         and each gets a settings file for 'nanoprint config --mod-settings'.
"""

import argparse
import csv
import datetime
import os
import re
import shlex
import shutil
import subprocess
import sys

TOOLKIT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORKFLOW = os.path.join(TOOLKIT, "workflow")

# Modification-calling settings: key in a --mod-settings file -> CONFIG line. The keys
# are the column names of the parameter sweep's table, so a set can be copied across.
MOD_SETTINGS = {
    "mapq": "^filter-mapq",
    "threshold": "^mod-threshold",
    "fisher_lag": "^mod-fisher-lag",
    "mad": "^mod-mad",
    "max_obs": "^mod-max-obs",
    "min_kmer_obs": "^mod-min-kmer-obs",
    "flank": "^mod-flank",
    "scale": "^mod-scale",
    "min_cov": "^min-cov",
}
DEFAULT_SETTINGS = os.path.join(WORKFLOW, "mod_settings_default.tsv")
RERUN_TRIGGERS = ["mtime", "input", "params"]
CLAIR3_MODELS = "https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/"


def die(message):
    sys.exit(f"Error: {message}")


def stem(path):
    """File name without folders and the usual extensions."""
    name = os.path.basename(path.rstrip("/"))
    for ext in (".gz", ".bam", ".fasta", ".fa", ".fna", ".bed", ".tsv", ".csv", ".txt"):
        if name.endswith(ext):
            name = name[:-len(ext)]
    return name


def read_table(path, columns):
    """Rows of a tab- or comma-separated file as dicts. A header is optional: without one
    the columns are taken in the order given. Blank lines and '#' lines are skipped."""
    with open(path, newline="") as fh:
        lines = [line for line in fh if line.strip() and not line.startswith("#")]
    if not lines:
        die(f"{path} is empty.")
    # Each line on its own: tabs if it has any, else commas, so a hand-edited file may mix them.
    rows = [[field.strip() for field in next(csv.reader([line], delimiter="\t" if "\t" in line else ","))]
            for line in lines]
    header = [field.lower() for field in rows[0]]
    if all(column in header for column in columns):
        index = [header.index(column) for column in columns]
        rows = rows[1:]
    else:
        index = list(range(len(columns)))
    table = []
    for number, row in enumerate(rows, 1):
        if len(row) < len(columns):
            die(f"{path} row {number} has {len(row)} columns; expected {', '.join(columns)}.")
        table.append({column: row[i] for column, i in zip(columns, index)})
    return table


def absolute(path, what):
    path = os.path.abspath(os.path.expanduser(path))
    if not os.path.exists(path):
        die(f"{what} not found: {path}")
    return path


def run_quiet(command):
    """A command's output, or '' if it cannot run."""
    try:
        return subprocess.run(command, capture_output=True, text=True, timeout=60).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


# ---------------------------------------------------------------------------
# clair3 helpers
# ---------------------------------------------------------------------------

def basecaller_model(bam):
    """dorado's model name from a BAM header (RG DS basecall_model=..., or the -m of its
    @PG command line), or None."""
    header = run_quiet(["samtools", "view", "-H", bam])
    found = re.search(r"basecall_model=(\S+)", header)
    if found:
        return found.group(1)
    found = re.search(r"@PG\tID:basecaller.*?\bCL:dorado\S* basecaller (\S+)", header)
    return found.group(1).split(",")[0] if found else None


def has_move_table(bam):
    reads = run_quiet(["bash", "-c", f"samtools view {shlex.quote(bam)} 2>/dev/null | head -n 50"])
    return "\tmv:B:" in reads


def suggest_clair3_model(bams):
    """Print which clair3 model matches the basecaller, and where to get it."""
    print("clair3 needs a model trained on data from the same basecaller model.\n")
    names = set()
    for bam in bams:
        model = basecaller_model(bam)
        print(f"  {os.path.basename(bam)}: basecalled with {model or 'an unknown model'}")
        found = re.search(r"r(\d+)\.(\d+)\.(\d+)_e(\d+)\.(\d+)_(\d+)bps_(sup|hac|fast)@v(\d+)\.(\d+)\.(\d+)", model or "")
        if found:
            g = found.groups()
            names.add(f"r{g[0]}{g[1]}{g[2]}_e{g[3]}{g[4]}_{g[5]}bps_{g[6]}_v{g[7]}{g[8]}{g[9]}"
                      + ("_with_mv" if has_move_table(bam) else ""))
    print()
    if names:
        for name in sorted(names):
            print(f"Look for:  {name}")
            print(f"           {CLAIR3_MODELS}{name}/  (pileup.pt and full_alignment.pt)")
        print("\nNot every basecaller version has a matching model; if this one does not exist, "
              "use the closest older version for the same pore and accuracy.")
        print("'_with_mv' models use the move table, which 'nanoprint preprocess' keeps.")
    else:
        print("The basecaller model could not be read from the BAM header. Models are listed at")
        print(f"  {CLAIR3_MODELS}")
    print("\nThen rerun config with --clair3-variant-caller <model folder> --ploidy haploid|diploid.")


def find_clair3():
    """run_clair3.sh on PATH, or in a conda environment of its own."""
    found = shutil.which("run_clair3.sh")
    if found:
        return found
    for line in run_quiet(["conda", "env", "list"]).splitlines():
        prefix = line.split()[-1] if line.strip() and not line.startswith("#") else ""
        candidate = os.path.join(prefix, "bin", "run_clair3.sh")
        if prefix.startswith("/") and os.path.exists(candidate):
            return candidate
    return None


# ---------------------------------------------------------------------------
# config
# ---------------------------------------------------------------------------

def config_parser(sub):
    p = sub.add_parser(
        "config", help="Set up an output folder for a run",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="Set up an output folder: CONFIG, Snakefile, a copy of the workflow, the genomes "
                    "and features, and manifest.txt. Inputs are Uncalled4-aligned BAMs from "
                    "'nanoprint preprocess'.",
        epilog="""examples:
  nanoprint config -t treated.bam -c control.bam -g genome.fa -o run1/
  nanoprint config -f pairs.tsv -g genome.fa plasmid.fa -o run1/ --annotations features.tsv

files (tab- or comma-separated; a header row with these names is optional):
  -f                 sample, treatment, control    one row per pair
  --annotations      bed, n_windows, window_size   profiles n_windows x window_size nt each
                                                   side of every feature in the BED
  --single-molecule  name, chr, start, end         regions for per-read tables, 1-based and
                                                   inclusive (as in chr:start-end)
  --mod-settings     key, value                    any of: """ + ", ".join(MOD_SETTINGS) + """
                     Defaults and what each means: workflow/mod_settings_default.tsv. Each
                     output folder gets mod_settings.tsv with the values that run used.""")
    inputs = p.add_argument_group("inputs (give -t and -c, or -f)")
    inputs.add_argument("-t", "--treatment", help="Treated BAM")
    inputs.add_argument("-c", "--control", help="Control BAM")
    inputs.add_argument("-f", "--pairs", help="Table of pairs: sample, treatment, control")
    inputs.add_argument("-g", "--genome", nargs="+", required=True,
                        help="Genome FASTA(s). Each BAM is matched to the one it was aligned to.")
    p.add_argument("-o", "--output", required=True, help="Output folder")
    p.add_argument("--annotations", help="Feature sets to profile (see below)")
    p.add_argument("--single-molecule", help="Regions for single-molecule tables (see below)")
    p.add_argument("--mod-max-obs", type=int, help="Observations kept per k-mer (default 1000)")
    p.add_argument("--mod-settings", help="Modification-calling settings (see below)")
    p.add_argument("--remora-backend", metavar="POD5_DIR",
                   help="Also call modifications with Remora, reading raw signal from this folder "
                        "(searched recursively). Needs --remora-levels.")
    p.add_argument("--remora-levels", help="ONT k-mer level table for Remora "
                                           "(kmer_models/dna_r10.4.1_e8.2_400bps/9mer_levels_v1.txt)")
    p.add_argument("--clair3-variant-caller", "--clair3-varient-caller", nargs="?", const="",
                   metavar="MODEL_DIR",
                   help="Call variants in the controls with this clair3 model. Without a folder, "
                        "prints which model matches the BAMs and stops.")
    p.add_argument("--ploidy", choices=["haploid", "diploid"],
                   help="Required with clair3: haploid for bacteria, mtDNA and plasmids")
    p.add_argument("--clair3-bin", help="run_clair3.sh, if not found on PATH or in a conda environment")
    p.add_argument("--force", action="store_true",
                   help="Replace a changed workflow/ copy without keeping the old one")
    return p


def pairs_from_args(args):
    if args.pairs and (args.treatment or args.control):
        die("give either -t and -c, or -f, not both.")
    if args.pairs:
        rows = read_table(absolute(args.pairs, "pairs table"), ["sample", "treatment", "control"])
        return [(row["sample"], absolute(row["treatment"], "BAM"), absolute(row["control"], "BAM"))
                for row in rows]
    if not (args.treatment and args.control):
        die("give a treated and a control BAM (-t and -c), or a table of pairs (-f).")
    treated, control = absolute(args.treatment, "BAM"), absolute(args.control, "BAM")
    return [(f"{stem(treated)}_vs_{stem(control)}", treated, control)]


def copy_if_changed(source, target):
    """Copy unless an identical file (same size and time) is already there."""
    if os.path.exists(target):
        a, b = os.stat(source), os.stat(target)
        if a.st_size == b.st_size and int(a.st_mtime) == int(b.st_mtime):
            return
    shutil.copy2(source, target)


def same_tree(a, b):
    """True if two folders hold the same files with the same content."""
    def files(root):
        out = {}
        for folder, dirs, names in os.walk(root):
            dirs[:] = [d for d in dirs if d != "__pycache__"]
            for name in names:
                if not name.endswith(".pyc"):
                    path = os.path.join(folder, name)
                    out[os.path.relpath(path, root)] = path
        return out
    fa, fb = files(a), files(b)
    if fa.keys() != fb.keys():
        return False
    for rel in fa:
        with open(fa[rel], "rb") as x, open(fb[rel], "rb") as y:
            if x.read() != y.read():
                return False
    return True


def copy_workflow(out, force):
    target = os.path.join(out, "workflow")
    if os.path.isdir(target):
        if same_tree(WORKFLOW, target):
            return "unchanged"
        if not force:
            keep = os.path.join(out, "workflow_previous", datetime.datetime.now().strftime("%Y%m%d_%H%M%S"))
            os.makedirs(os.path.dirname(keep), exist_ok=True)
            shutil.move(target, keep)
            print(f"The workflow copy changed; the previous one is kept in {os.path.relpath(keep, out)}")
        else:
            shutil.rmtree(target)
    shutil.copytree(WORKFLOW, target, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    return "copied"


def read_settings(path):
    """{key: value} from a settings file."""
    settings = {}
    for row in read_table(path, ["key", "value"]):
        key = row["key"].lower()
        if key in ("set", "backend"):           # sweep table columns with no setting here
            continue
        if key not in MOD_SETTINGS:
            die(f"{path}: unknown setting '{row['key']}'. Settings: {', '.join(MOD_SETTINGS)}")
        settings[key] = row["value"]
    return settings


def write_settings(path, settings):
    """The default file with this run's values in place of the defaults, comments kept."""
    with open(DEFAULT_SETTINGS) as fh:
        lines = fh.readlines()
    with open(path, "w") as out:
        out.write(f"# The settings this run used, written by nanoprint config on "
                  f"{datetime.datetime.now():%Y-%m-%d %H:%M}.\n"
                  f"# Give this file to 'nanoprint config --mod-settings' to use them again.\n#\n")
        for line in lines[1:]:                  # the first line calls itself the defaults
            key = re.split(r"[\t,]", line.strip())[0].lower()
            if line.startswith("#") or key not in settings:
                out.write(line)
            else:
                out.write(f"{key}\t{settings[key]}\n")


def write_manifest(out, argv):
    """What made this folder: command, code version and tools."""
    git = ["git", "-C", TOOLKIT]
    commit = run_quiet(git + ["rev-parse", "HEAD"]) or "not a git checkout"
    changes = run_quiet(git + ["status", "--porcelain"])
    tools = {
        "python": sys.version.split()[0],
        "snakemake": run_quiet(["snakemake", "--version"]),
        "samtools": run_quiet(["samtools", "--version"]).split("\n")[0],
        "modkit": run_quiet(["modkit", "--version"]),
        "uncalled4": run_quiet([sys.executable, "-c",
                                "import importlib.metadata as m; print(m.version('uncalled4'))"]),
        "plotly": run_quiet([sys.executable, "-c", "import plotly; print(plotly.__version__)"]),
    }
    with open(os.path.join(out, "manifest.txt"), "w") as fh:
        fh.write(f"Configured: {datetime.datetime.now():%Y-%m-%d %H:%M}\n")
        fh.write(f"Command:    {shlex.join(argv)}\n")
        fh.write(f"Folder:     {os.getcwd()}\n")
        fh.write(f"Toolkit:    {TOOLKIT}\n")
        fh.write(f"Commit:     {commit}\n")
        fh.write("Changes:    " + ("none" if not changes else
                                   "uncommitted changes, saved in workflow_changes.diff") + "\n\n")
        fh.write("Tools:\n" + "".join(f"  {k}: {v or 'not found'}\n" for k, v in tools.items()))
    diff = os.path.join(out, "workflow_changes.diff")
    if changes:
        with open(diff, "w") as fh:
            fh.write(changes + "\n\n" + run_quiet(git + ["diff", "HEAD"]))
    elif os.path.exists(diff):
        os.remove(diff)


def cmd_config(args, argv):
    pairs = pairs_from_args(args)
    genomes = [absolute(g, "genome FASTA") for g in args.genome]
    for g in genomes:
        if g.endswith(".gz"):
            die(f"{g} is compressed. Give the uncompressed FASTA.")
    if args.clair3_variant_caller == "":
        suggest_clair3_model(sorted({control for _, _, control in pairs}))     # it runs on controls
        return
    if args.remora_backend and not args.remora_levels:
        die("--remora-backend needs --remora-levels, the ONT k-mer level table: "
            "git clone https://github.com/nanoporetech/kmer_models.git")
    if args.clair3_variant_caller and not args.ploidy:
        die("--clair3-variant-caller needs --ploidy: haploid (bacteria, mtDNA, plasmids) or diploid.")

    out = os.path.abspath(args.output)
    for folder in ("resources/genomes", "resources/features"):
        os.makedirs(os.path.join(out, folder), exist_ok=True)

    lines = [f"# Written by nanoprint config on {datetime.datetime.now():%Y-%m-%d %H:%M}. "
             f"Rerun config to change it, or edit it and run workflow/scripts/CONFIG.sh here.",
             "", "# Genomes"]
    for g in genomes:
        name = stem(g)
        copy_if_changed(g, os.path.join(out, "resources/genomes", f"{name}.fa"))
        if os.path.exists(g + ".fai"):
            copy_if_changed(g + ".fai", os.path.join(out, "resources/genomes", f"{name}.fa.fai"))
        lines.append(f"^g\t{name}.fa")

    lines += ["", "# Pairs: name, treated BAM, control BAM"]
    lines += [f"^u\t{name}\t{treated}\t{control}" for name, treated, control in pairs]

    if args.annotations:
        lines += ["", "# Feature sets: BED, nt upstream, nt downstream, step"]
        for row in read_table(absolute(args.annotations, "annotations table"),
                              ["bed", "n_windows", "window_size"]):
            bed = absolute(row["bed"], "BED file")
            try:
                n, size = int(row["n_windows"]), int(row["window_size"])
            except ValueError:
                die(f"{args.annotations}: n_windows and window_size must be whole numbers.")
            copy_if_changed(bed, os.path.join(out, "resources/features", f"{stem(bed)}.bed"))
            lines.append(f"^f\t{stem(bed)}.bed\t{n * size}\t{n * size}\t{size}")

    if args.single_molecule:
        lines += ["", "# Single-molecule regions, each written as a one-line BED"]
        for row in read_table(absolute(args.single_molecule, "single-molecule table"),
                              ["name", "chr", "start", "end"]):
            try:
                start, end = int(row["start"]), int(row["end"])
            except ValueError:
                die(f"{args.single_molecule}: start and end must be whole numbers.")
            if not 1 <= start <= end:
                die(f"{args.single_molecule}: region {row['name']} needs 1 <= start <= end.")
            feature = f"{row['name']}_{row['chr']}_{start}_{end}"
            with open(os.path.join(out, "resources/features", f"{feature}.bed"), "w") as fh:
                fh.write(f"{row['chr']}\t{start - 1}\t{end}\t{row['name']}\t0\t+\n")
            # Distance 0 is the region's first base, and the window ends at its last.
            lines.append(f"^sm\t{feature}.bed\t0\t{end - start}")

    # Every setting is written out, defaults included, so CONFIG says what the run does.
    settings = read_settings(DEFAULT_SETTINGS)
    changed = read_settings(absolute(args.mod_settings, "mod-settings file")) if args.mod_settings else {}
    if args.mod_max_obs is not None:
        if changed.get("max_obs", str(args.mod_max_obs)) != str(args.mod_max_obs):
            die("--mod-max-obs and the max_obs in --mod-settings disagree.")
        changed["max_obs"] = str(args.mod_max_obs)
    changed = {k: v for k, v in changed.items() if settings[k] != v}
    settings.update(changed)
    lines += ["", "# Modification calling and coverage (also in mod_settings.tsv, with explanations)"]
    lines += [f"{MOD_SETTINGS[key]}\t{value}" for key, value in settings.items()]
    if args.remora_backend:
        pod5 = absolute(args.remora_backend, "pod5 folder")
        lines += ["^mod-calls\tuncalled4", "^mod-calls\tremora",
                  f"^remora-levels\t{absolute(args.remora_levels, 'Remora level table')}"]
        names = sorted({stem(bam) for _, t, c in pairs for bam in (t, c)})
        lines += [f"^pod5\t{name}\t{pod5}" for name in names]

    if args.clair3_variant_caller:
        binary = args.clair3_bin or find_clair3()
        if not binary:
            die("run_clair3.sh was not found on PATH or in any conda environment. Give --clair3-bin.")
        lines += ["", "# Variants (controls only)",
                  f"^clair3-model\t{absolute(args.clair3_variant_caller, 'clair3 model')}",
                  f"^clair3-bin\t{binary}", f"^ploidy\t{args.ploidy}"]

    print(f"Output folder: {out}")
    print(f"Workflow:      {copy_workflow(out, args.force)}")
    with open(os.path.join(out, "CONFIG"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    write_settings(os.path.join(out, "mod_settings.tsv"), settings)
    if changed:
        print("Settings changed from the defaults: "
              + ", ".join(f"{k} {v}" for k, v in changed.items()))
    write_manifest(out, argv)
    print("Checking inputs and writing the Snakefile...\n")
    status = subprocess.run(["bash", "workflow/scripts/CONFIG.sh", "-i", "CONFIG", "-o", "Snakefile"],
                            cwd=out).returncode
    if status:
        sys.exit(status)
    print(f"\nNext:\n  nanoprint dry-run -o {args.output}\n  nanoprint run -o {args.output}")


# ---------------------------------------------------------------------------
# dry-run and run
# ---------------------------------------------------------------------------

def output_folder(path):
    out = os.path.abspath(path)
    if not os.path.exists(os.path.join(out, "Snakefile")):
        die(f"{out} has no Snakefile. Run 'nanoprint config' first.")
    return out


def snakemake_command(out, keep_all=False):
    command = ["snakemake", "--snakefile", os.path.join(out, "Snakefile"), "--directory", out,
               "--rerun-incomplete", "--rerun-triggers", *RERUN_TRIGGERS,
               "--default-resources", "mem_mb=1000"]
    return command + (["--notemp"] if keep_all else [])


def cmd_dry_run(args):
    out = output_folder(args.output)
    command = snakemake_command(out, args.keep_all) + ["--cores", "1", "--dry-run", "--quiet", "rules"]
    if args.reasons:
        command[-1] = "progress"
        command += ["--printshellcmds"]
    sys.exit(subprocess.run(command).returncode)


def cmd_run(args):
    out = output_folder(args.output)
    command = snakemake_command(out, args.keep_all) + ["--cores", str(args.cores), "--keep-going"]
    if args.mem_max:
        command += ["--resources", f"mem_mb={int(args.mem_max * 1000)}"]
    if args.slurm:
        write_slurm(out, args, command)
        return
    print("Running:", shlex.join(command), "\n")
    sys.exit(subprocess.run(command).returncode)


def write_slurm(out, args, command):
    """A batch script for Penn State's Roar Collab. The account is left for the user."""
    prefix = os.environ.get("CONDA_PREFIX") or sys.prefix
    memory = int(args.mem_max * 1000) if args.mem_max else args.cores * 8000
    # The job's own cores and memory, whatever this machine has; 10% of the memory is left
    # for snakemake itself.
    if "--resources" in command:
        at = command.index("--resources")
        del command[at:at + 2]
    at = command.index("--cores")
    command[at + 1] = "$SLURM_NTASKS"
    command += ["--resources", f"mem_mb={int(memory * 0.9)}"]
    # One option and its values per line.
    groups, current = [], []
    for c in command:
        if c.startswith("--") and current:
            groups.append(current)
            current = []
        current.append(c if c.startswith("$") else shlex.quote(c))
    run_line = " \\\n    ".join(" ".join(g) for g in groups + [current])
    script = os.path.join(out, "submit_nanoprint.sh")
    with open(script, "w") as fh:
        fh.write(f"""#!/bin/bash
# NanoPrint run for {out}
# Written by 'nanoprint run --slurm' on {datetime.datetime.now():%Y-%m-%d %H:%M}. Submit with:
#   sbatch {script}
#
# Before submitting:
#   - Paid allocation: put its name after --account=, remove one '#' from that line, and change
#     the partition to sla-prio. Without one, the free 'open' partition is used.
#   - Check the time limit. It is a guess: a genome-sized run with several pairs can take days.
#SBATCH --job-name=nanoprint
#SBATCH --partition=open
##SBATCH --account=
#SBATCH --nodes=1
#SBATCH --ntasks={args.cores}
#SBATCH --mem={memory // 1000}G
#SBATCH --time={args.time}
#SBATCH --output={out}/logs/slurm/nanoprint_%j.out
#SBATCH --error={out}/logs/slurm/nanoprint_%j.err

# The environment's programs, by PATH. 'conda activate' fails silently in a batch job
# and leaves the wrong python in charge (js4022).
export PATH={shlex.quote(prefix)}/bin:"$PATH"
if [[ "$(command -v python3)" != {shlex.quote(prefix)}/bin/python3 ]]; then
    echo "Error: python3 is $(command -v python3), not the one in {prefix}." >&2
    exit 1
fi
for tool in snakemake samtools; do
    command -v "$tool" > /dev/null || {{ echo "Error: $tool not found in {prefix}." >&2; exit 1; }}
done

echo "Job $SLURM_JOB_ID on $SLURM_NODELIST, $SLURM_NTASKS cores, started $(date)" >&2
{run_line}
status=$?
echo "Finished $(date) with status $status" >&2
exit $status
""")
    os.makedirs(os.path.join(out, "logs", "slurm"), exist_ok=True)
    os.chmod(script, 0o755)
    print(f"Wrote {script}")
    print(f"  {args.cores} cores, {memory // 1000} GB, time limit {args.time}, partition open, no account.")
    print("Read the notes at the top of the script, then submit it with sbatch.")


# ---------------------------------------------------------------------------
# sweep
# ---------------------------------------------------------------------------

SWEEP_DEFAULT = os.path.join("workflow", "sweeps", "mod_sweep_default.tsv")
SWEEP_COLUMNS = ["set", "backend", "mapq", "mad", "max_obs", "flank", "scale", "min_kmer_obs",
                 "fisher_lag", "threshold"]


def sweep_command(out):
    """snakemake on the sweep, with the table 'sweep config' chose."""
    table = os.path.join(out, "sweep", "sweep_table.tsv")
    if not os.path.exists(table):
        die(f"{out} has no sweep set up. Run 'sweep config -o {out}' first.")
    with open(os.path.join(out, "sweep", "sweep_name.txt")) as fh:
        name = fh.read().strip()
    return ["snakemake", "--snakefile", os.path.join(out, "workflow", "sweeps", "mod_sweep.smk"),
            "--directory", out, "--rerun-incomplete", "--rerun-triggers", *RERUN_TRIGGERS,
            "--default-resources", "mem_mb=1000",
            "--config", "sweep_table=sweep/sweep_table.tsv", f"sweep_name={name}"]


def cmd_sweep_config(args):
    out = output_folder(args.output)
    source = absolute(args.table, "sweep table") if args.table else os.path.join(out, SWEEP_DEFAULT)
    rows = read_table(source, SWEEP_COLUMNS)
    names = [row["set"] for row in rows]
    if len(set(names)) != len(names):
        die(f"{source}: set names must be unique.")
    folder = os.path.join(out, "sweep")
    os.makedirs(os.path.join(folder, "settings"), exist_ok=True)
    # The sweep reads the table back with its own checks; a tab-separated copy keeps it simple.
    with open(os.path.join(folder, "sweep_table.tsv"), "w") as fh:
        fh.write(f"# Copied from {source} by sweep config on {datetime.datetime.now():%Y-%m-%d %H:%M}\n")
        fh.write("\t".join(SWEEP_COLUMNS) + "\n")
        fh.writelines("\t".join(row[c] for c in SWEEP_COLUMNS) + "\n" for row in rows)
    name = stem(source)
    with open(os.path.join(folder, "sweep_name.txt"), "w") as fh:
        fh.write(name + "\n")
    # One settings file per set: this run's settings (min_cov, for one, is not in the
    # table), with the set's values on top.
    run_settings = os.path.join(out, "mod_settings.tsv")
    defaults = read_settings(run_settings if os.path.exists(run_settings) else DEFAULT_SETTINGS)
    for row in rows:
        settings = dict(defaults)
        settings.update({k: row[k] for k in SWEEP_COLUMNS if k in MOD_SETTINGS})
        write_settings(os.path.join(folder, "settings", f"{row['set']}.tsv"), settings)
    remora = [n for n, row in zip(names, rows) if row["backend"] == "remora"]
    print(f"Sweep: {len(rows)} sets from {source}")
    print(f"Tables will be written to {os.path.join(folder, 'tables', name)}/")
    print(f"Settings files, one per set: {os.path.join(folder, 'settings')}/")
    if remora:
        print(f"{len(remora)} set(s) use remora; they run only if the run was configured with "
              f"--remora-backend, and their settings files need it again.")
    print(f"\nNext:\n  sweep dry-run -o {args.output}\n  sweep run -o {args.output}")
    print(f"Then pick a set and rerun 'nanoprint config' with --mod-settings "
          f"{os.path.join(args.output, 'sweep', 'settings', '<set>.tsv')}")


def cmd_sweep_dry_run(args):
    out = output_folder(args.output)
    sys.exit(subprocess.run(sweep_command(out) + ["--cores", "1", "--dry-run", "--quiet", "rules"]).returncode)


def cmd_sweep_run(args):
    out = output_folder(args.output)
    command = sweep_command(out) + ["--cores", str(args.cores), "--keep-going"]
    print("Running:", shlex.join(command), "\n")
    status = subprocess.run(command).returncode
    if status == 0:
        with open(os.path.join(out, "sweep", "sweep_name.txt")) as fh:
            tables = os.path.join(out, "sweep", "tables", fh.read().strip())
        print(f"\nDone. Compare the sets in {tables}/summary.tsv")
    sys.exit(status)


def sweep_main():
    p = argparse.ArgumentParser(
        prog="sweep", formatter_class=argparse.RawDescriptionHelpFormatter,
        description="Compare modification-calling settings on a run set up by 'nanoprint config'.",
        epilog="""steps:
  sweep config  -o run/ [-t my_table.tsv]   default table: workflow/sweeps/mod_sweep_default.tsv
  sweep dry-run -o run/
  sweep run     -o run/
  nanoprint config ... --mod-settings run/sweep/settings/<chosen set>.tsv""")
    sub = p.add_subparsers(dest="command", required=True)
    c = sub.add_parser("config", help="Choose the sweep table for a run")
    c.add_argument("-o", "--output", required=True, help="Folder set up by 'nanoprint config'")
    c.add_argument("-t", "--table", help="Sweep table (default: the toolkit's default table)")
    d = sub.add_parser("dry-run", help="List the jobs the sweep would do")
    d.add_argument("-o", "--output", required=True)
    r = sub.add_parser("run", help="Run the sweep")
    r.add_argument("-o", "--output", required=True)
    r.add_argument("--cores", type=int, default=8, help="Cores (default 8)")
    args = p.parse_args(sys.argv[2:])
    {"config": cmd_sweep_config, "dry-run": cmd_sweep_dry_run, "run": cmd_sweep_run}[args.command](args)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "sweep":
        sweep_main()
        return
    p = argparse.ArgumentParser(prog="nanoprint", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    config_parser(sub)
    d = sub.add_parser("dry-run", help="List the jobs a run would do")
    d.add_argument("-o", "--output", required=True, help="Output folder set up by 'nanoprint config'")
    d.add_argument("--reasons", action="store_true", help="Show every job, why it runs, and its command")
    d.add_argument("--keep-all", action="store_true", help="As 'run --keep-all'")
    r = sub.add_parser("run", help="Run the pipeline, or write a SLURM script")
    r.add_argument("-o", "--output", required=True, help="Output folder set up by 'nanoprint config'")
    r.add_argument("--cores", type=int, default=8, help="Cores (default 8)")
    r.add_argument("--mem-max", type=float, metavar="GB",
                   help="Most memory the jobs may use together, in GB (default: no limit; "
                        "with --slurm, 8 GB per core)")
    r.add_argument("--keep-all", action="store_true",
                   help="Keep the intermediate files in data/ (deleted by default)")
    r.add_argument("--slurm", action="store_true",
                   help="Write submit_nanoprint.sh for Roar Collab instead of running")
    r.add_argument("--time", default="48:00:00", help="SLURM time limit (default 48:00:00)")
    args = p.parse_args()
    if args.command == "config":
        cmd_config(args, ["nanoprint"] + sys.argv[1:])
    elif args.command == "dry-run":
        cmd_dry_run(args)
    else:
        cmd_run(args)


if __name__ == "__main__":
    main()
