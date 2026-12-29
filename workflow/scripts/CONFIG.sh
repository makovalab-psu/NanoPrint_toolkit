#!/bin/bash

# CONFIG.sh - Generate a Snakefile from a CONFIG file
#
# Usage: CONFIG.sh [-i CONFIG] [-o Snakefile]
#
# Run it from the output directory: genomes and features are read from
# resources/genomes/ and resources/features/ there.
#
# Every input is an Uncalled4-aligned BAM ('nanoprint preprocess' output). This
# script checks each one, works out which genome it was aligned to, and writes the
# answers into the Snakefile as plain Python values.
#
# Must run under bash 3.2 (macOS): no associative arrays, no mapfile, and empty
# arrays are expanded as ${a[@]+"${a[@]}"} because of 'set -u'.

set -euo pipefail

CONFIG_FILE="CONFIG"
OUTPUT_FILE="Snakefile"

usage() {
    echo "Usage: CONFIG.sh [-i CONFIG] [-o Snakefile]"
    echo ""
    echo "Options:"
    echo "  -i    Input CONFIG file (default: CONFIG)"
    echo "  -o    Output Snakefile (default: Snakefile)"
    echo "  -h    Show this help message"
}

while getopts "i:o:h" opt; do
    case $opt in
        i) CONFIG_FILE="$OPTARG" ;;
        o) OUTPUT_FILE="$OPTARG" ;;
        h) usage; exit 0 ;;
        *) usage >&2; exit 1 ;;
    esac
done

die() {
    echo "Error: $1" >&2
    shift
    for line in "$@"; do echo "  $line" >&2; done
    exit 1
}

warn() { echo "Warning: $1" >&2; }

[[ -f "$CONFIG_FILE" ]] || die "CONFIG file not found: $CONFIG_FILE"

# ============================================================================
# Settings and their defaults
# ============================================================================
declare -a GENOMES=()
declare -a FEATURES=() FEATURE_UP=() FEATURE_DOWN=() FEATURE_STEP=()
declare -a FEATURE_ERRORS=()
declare -a SM_FEATURES=() SM_UP=() SM_DOWN=()       # single-molecule feature sets
declare -a SM_ERRORS=()
declare -a PAIRS=() TREATMENTS=() CONTROLS=()
declare -a RAW_KEYS=() RAW_VALS=()          # raw sample name -> BAM path
declare -a MOD_BACKENDS=()
declare -a POD5_KEYS=() POD5_VALS=()
declare -a POOL_NAMES=() POOL_MEMBERS=()
REMORA_LEVELS=""
SIGNAL_WINDOW="10000"       # memory dial of the signal scripts, not a result setting
# Modification-calling settings and the coverage cutoff: defaults from
# workflow/mod_settings_default.tsv, read below as if they were the first lines of CONFIG.
FILTER_MAPQ="" MIN_COV="" MOD_THRESHOLD="" MOD_FISHER_LAG="" MOD_MAD="" MOD_MAX_OBS=""
MOD_MIN_KMER_OBS="" MOD_FLANK="" MOD_SCALE=""
declare -a MOTIFS=()        # "motif offset", restricting natural modification sites
CLAIR3_MODEL=""             # giving a model turns variant calling on
CLAIR3_BIN="run_clair3.sh"
PLOIDY=""

# ============================================================================
# Helpers
# ============================================================================
strip_ext() {
    local f="$1"
    f="${f%.gz}"; f="${f%.bam}"; f="${f%.fasta}"; f="${f%.fa}"; f="${f%.bed}"
    echo "$f"
}

trim() {
    local s="$1"
    s="${s#"${s%%[![:space:]]*}"}"
    s="${s%"${s##*[![:space:]]}"}"
    echo "$s"
}

in_list() {     # in_list <needle> <item>...
    local needle="$1" item
    shift
    for item in "$@"; do [[ "$item" == "$needle" ]] && return 0; done
    return 1
}

check_name() {  # names become file names and wildcard values
    [[ "$2" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || \
        die "$1 name '$2' may only contain letters, digits, '.', '_' and '-'."
}

check_uint() {
    [[ "$2" =~ ^[0-9]+$ ]] || die "$1 takes a non-negative integer, got '$2'."
}

check_number() {
    [[ "$2" =~ ^[0-9]*\.?[0-9]+$ ]] || die "$1 takes a non-negative number, got '$2'."
}

add_raw() {     # add_raw <name> <path>: one name, one path
    local i
    for i in "${!RAW_KEYS[@]}"; do
        if [[ "${RAW_KEYS[$i]}" == "$1" ]]; then
            [[ "${RAW_VALS[$i]}" == "$2" ]] && return 0
            die "sample name '$1' comes from two different BAMs:" \
                "${RAW_VALS[$i]}" "$2" "Rename one of the files."
        fi
    done
    RAW_KEYS+=("$1")
    RAW_VALS+=("$2")
}

python_list() {
    local result="[" sep="" item
    for item in "$@"; do result+="${sep}\"$item\""; sep=", "; done
    echo "${result}]"
}

# ============================================================================
# Parse CONFIG
# ============================================================================
# The default settings file, as CONFIG lines: key -> CONFIG prefix.
DEFAULTS_FILE="$(cd "$(dirname "$0")/.." && pwd)/mod_settings_default.tsv"
[[ -f "$DEFAULTS_FILE" ]] || die "default settings not found: $DEFAULTS_FILE"
DEFAULT_LINES="$(awk -F'[\t,]' '
    BEGIN { split("mapq filter-mapq threshold mod-threshold fisher_lag mod-fisher-lag mad mod-mad " \
                  "max_obs mod-max-obs min_kmer_obs mod-min-kmer-obs flank mod-flank scale mod-scale " \
                  "min_cov min-cov", a, " ")
            for (i = 1; i < 18; i += 2) prefix[a[i]] = a[i + 1] }
    /^#/ || NF < 2 { next }
    { gsub(/[ \r]/, "", $1); gsub(/[ \r]/, "", $2)
      if (!($1 in prefix)) { print "^unknown-default\t" $1; next }
      print "^" prefix[$1] "\t" $2 }' "$DEFAULTS_FILE")"
N_DEFAULTS="$(printf '%s\n' "$DEFAULT_LINES" | grep -c . || true)"

LINE_NO=0
while IFS= read -r line || [[ -n "$line" ]]; do
    LINE_NO=$((LINE_NO + 1))
    if [[ "$LINE_NO" -le "$N_DEFAULTS" ]]; then
        WHERE="the default settings ($DEFAULTS_FILE)"
    else
        WHERE="$CONFIG_FILE line $((LINE_NO - N_DEFAULTS))"
    fi
    line="${line%$'\r'}"
    [[ -z "$(trim "$line")" || "$line" == \#* ]] && continue
    [[ "$line" == ^* ]] || \
        die "$WHERE starts with neither '^' nor '#':" "$line"

    prefix="${line%%[[:space:]]*}"
    values="$(trim "${line#"$prefix"}")"
    IFS=$'\t' read -r v1 v2 v3 v4 _ <<< "$values" || true
    v1="$(trim "${v1:-}")"; v2="$(trim "${v2:-}")"
    v3="$(trim "${v3:-}")"; v4="$(trim "${v4:-}")"

    case "$prefix" in
        "^g")
            value="$(strip_ext "$(basename "$v1")")"
            check_name "Genome" "$value"
            in_list "$value" ${GENOMES[@]+"${GENOMES[@]}"} && die "genome '$value' is listed twice."
            GENOMES+=("$value")
            ;;
        "^u")
            # Pair name, treated BAM, control BAM - all three tab-separated. A line
            # pasted from a chat arrives with spaces instead of tabs, and paths may
            # themselves contain spaces, so this cannot be guessed at.
            [[ -n "$v1" && -n "$v2" && -n "$v3" ]] || \
                die "$WHERE: ^u needs a pair name, a treated BAM and a control BAM, separated by TABS:" "$line"
            check_name "Pair" "$v1"
            in_list "$v1" ${PAIRS[@]+"${PAIRS[@]}"} && die "pair '$v1' is listed twice."
            for path in "$v2" "$v3"; do
                [[ "$path" == *.bam ]] || \
                    die "input for pair '$v1' is not a .bam file: $path" \
                        "Inputs are Uncalled4-aligned BAMs from 'nanoprint preprocess'."
                name="$(strip_ext "$(basename "$path")")"
                check_name "Sample" "$name"
                add_raw "$name" "$path"
            done
            [[ "$v2" != "$v3" ]] || die "pair '$v1' uses the same BAM as treated and control."
            PAIRS+=("$v1")
            TREATMENTS+=("$(strip_ext "$(basename "$v2")")")
            CONTROLS+=("$(strip_ext "$(basename "$v3")")")
            ;;
        "^f")
            # BED, then nt upstream, nt downstream and window step. The old format
            # had two numbers (number of windows, window size), which would be
            # misread as upstream and downstream.
            [[ -z "$v2" || -n "$v4" ]] || \
                die "$WHERE: ^f takes a BED file and optionally three numbers: upstream, downstream, step (e.g. 500 500 10)." \
                    "The old form (number of windows, window size) is no longer used."
            value="$(strip_ext "$(basename "$v1")")"
            check_name "Feature set" "$value"
            in_list "$value" ${FEATURES[@]+"${FEATURES[@]}"} && die "feature set '$value' is listed twice."
            for n in "${v2:-500}" "${v3:-500}" "${v4:-10}"; do check_uint "^f" "$n"; done
            [[ "${v4:-10}" -gt 0 ]] || die "^f step must be at least 1."
            [[ $((${v2:-500} % ${v4:-10})) -eq 0 && $((${v3:-500} % ${v4:-10})) -eq 0 ]] || \
                die "^f upstream and downstream must be multiples of the step, or no window would sit on distance 0."
            FEATURES+=("$value")
            FEATURE_UP+=("${v2:-500}")
            FEATURE_DOWN+=("${v3:-500}")
            FEATURE_STEP+=("${v4:-10}")
            ;;
        "^sm")
            # BED, then nt upstream and nt downstream.
            [[ -z "$v2" || -n "$v3" ]] || \
                die "$WHERE: ^sm takes a BED file and optionally two numbers: upstream, downstream (e.g. 100 100)."
            value="$(strip_ext "$(basename "$v1")")"
            check_name "Feature set" "$value"
            in_list "$value" ${SM_FEATURES[@]+"${SM_FEATURES[@]}"} && die "single-molecule feature set '$value' is listed twice."
            for n in "${v2:-100}" "${v3:-100}"; do check_uint "^sm" "$n"; done
            SM_FEATURES+=("$value")
            SM_UP+=("${v2:-100}")
            SM_DOWN+=("${v3:-100}")
            ;;
        "^f-error"|"^sm-error")
            for value in $values; do
                in_list "$value" basecall_error dtw_error current_error modification || \
                    die "$prefix takes basecall_error, dtw_error, current_error or modification, got '$value'."
                if [[ "$prefix" == "^f-error" ]]; then
                    in_list "$value" ${FEATURE_ERRORS[@]+"${FEATURE_ERRORS[@]}"} || FEATURE_ERRORS+=("$value")
                else
                    in_list "$value" ${SM_ERRORS[@]+"${SM_ERRORS[@]}"} || SM_ERRORS+=("$value")
                fi
            done
            ;;
        "^filter-mapq")     check_uint "$prefix" "$v1"; FILTER_MAPQ="$v1" ;;
        "^min-cov")         check_uint "$prefix" "$v1"; MIN_COV="$v1" ;;
        "^signal-window")   check_uint "$prefix" "$v1"; SIGNAL_WINDOW="$v1" ;;
        "^mod-calls")
            [[ "$v1" == "uncalled4" || "$v1" == "remora" ]] || \
                die "^mod-calls takes 'uncalled4' or 'remora', got '$v1'."
            in_list "$v1" ${MOD_BACKENDS[@]+"${MOD_BACKENDS[@]}"} || MOD_BACKENDS+=("$v1")
            ;;
        "^mod-threshold")
            [[ "$v1" =~ ^(p|fpr)(0?\.[0-9]+|[0-9.]+e-[0-9]+)$ ]] || \
                die "^mod-threshold looks like fpr0.02 or p0.02, got '$v1'."
            MOD_THRESHOLD="$v1"
            ;;
        "^mod-fisher-lag")   check_uint "$prefix" "$v1"; MOD_FISHER_LAG="$v1" ;;
        "^mod-mad")          check_number "$prefix" "$v1"; MOD_MAD="$v1" ;;
        "^mod-max-obs")      check_uint "$prefix" "$v1"; MOD_MAX_OBS="$v1" ;;
        "^mod-min-kmer-obs") check_uint "$prefix" "$v1"; MOD_MIN_KMER_OBS="$v1" ;;
        "^mod-flank")
            [[ "$v1" == "default" || "$v1" == "off" || "$v1" =~ ^[0-9]+$ ]] || \
                die "^mod-flank takes 'default', 'off' or a number, got '$v1'."
            MOD_FLANK="$v1"
            ;;
        "^mod-scale")
            [[ "$v1" == "sd" || "$v1" == "mad" ]] || die "^mod-scale takes 'sd' or 'mad', got '$v1'."
            MOD_SCALE="$v1"
            ;;
        "^motif")
            [[ "$v1 $v2" =~ ^[A-Za-z]+\ [0-9]+$ ]] || \
                die "^motif takes a sequence and the 0-based position of the modified base, e.g. GATC 1, separated by a TAB."
            [[ "$v2" -lt "${#v1}" ]] || die "^motif $v1 has no base at position $v2 (the first base is 0)."
            MOTIFS+=("$v1 $v2")
            ;;
        "^clair3-model")    [[ -n "$v1" ]] || die "^clair3-model needs a path."; CLAIR3_MODEL="${v1%/}" ;;
        "^clair3-bin")      [[ -n "$v1" ]] || die "^clair3-bin needs a path."; CLAIR3_BIN="$v1" ;;
        "^ploidy")
            [[ "$v1" == "haploid" || "$v1" == "diploid" ]] || die "^ploidy takes 'haploid' or 'diploid', got '$v1'."
            PLOIDY="$v1"
            ;;
        "^mod-pool")
            # Split on any whitespace: none of these names can contain a space.
            pool_fields=($values)
            [[ ${#pool_fields[@]} -ge 3 ]] || die "^mod-pool needs a name and at least two samples."
            check_name "Pool" "${pool_fields[0]}"
            in_list "${pool_fields[0]}" ${POOL_NAMES[@]+"${POOL_NAMES[@]}"} && \
                die "^mod-pool '${pool_fields[0]}' is declared twice."
            POOL_NAMES+=("${pool_fields[0]}")
            POOL_MEMBERS+=("${pool_fields[*]:1}")
            ;;
        "^pod5")
            [[ -n "$v1" && -n "$v2" ]] || die "^pod5 needs a sample name and a pod5 path, separated by a TAB."
            POD5_KEYS+=("$v1")
            POD5_VALS+=("${v2%/}")
            ;;
        "^remora-levels") REMORA_LEVELS="$v1" ;;
        "^unknown-default")
            die "unknown setting '$v1' in $DEFAULTS_FILE."
            ;;
        "^r")
            die "$WHERE: ^r (pod5, FASTQ or plain BAM input) is no longer supported." \
                "Run 'nanoprint preprocess' first, then give its BAMs on a ^u line:" \
                "^u<TAB>pair_name<TAB>treated.bam<TAB>control.bam"
            ;;
        "^t"|"^a"|"^w"|"^s"|"^igv-bam"|"^igv-bigwig"|"^dorado-model"|"^per-read")
            warn "$prefix is no longer used and is ignored ($WHERE)."
            ;;
        *)
            die "$WHERE: unknown setting '$prefix'."
            ;;
    esac
done < <(printf '%s\n' "$DEFAULT_LINES"; cat "$CONFIG_FILE")

for setting in FILTER_MAPQ MIN_COV MOD_THRESHOLD MOD_FISHER_LAG MOD_MAD MOD_MAX_OBS \
               MOD_MIN_KMER_OBS MOD_FLANK MOD_SCALE; do
    [[ -n "${!setting}" ]] || die "$DEFAULTS_FILE does not set every setting ($setting is missing)."
done
[[ ${#GENOMES[@]} -gt 0 ]] || die "CONFIG has no ^g line (reference genome)."
[[ ${#PAIRS[@]} -gt 0 ]]   || die "CONFIG has no ^u line (treated and control BAMs)."
[[ ${#MOD_BACKENDS[@]} -gt 0 ]] || MOD_BACKENDS=("uncalled4")
[[ ${#FEATURE_ERRORS[@]} -gt 0 ]] || FEATURE_ERRORS=("basecall_error" "modification")
[[ ${#SM_ERRORS[@]} -gt 0 ]] || SM_ERRORS=("current_error")

# Error files are named after the BAM and reactivity files after the pair.
for pair in "${PAIRS[@]}"; do
    in_list "$pair" "${RAW_KEYS[@]}" && \
        die "'$pair' is both a pair name and a BAM name. Rename the pair."
done

# ============================================================================
# Genomes: index, and contig names + lengths to match BAMs against
# ============================================================================
declare -a GENOME_CONTIGS=()    # "name<TAB>length" lines, parallel to GENOMES
for genome in "${GENOMES[@]}"; do
    fasta="resources/genomes/${genome}.fa"
    [[ -f "$fasta" ]] || die "genome not found: $fasta"
    if [[ ! -f "${fasta}.fai" ]]; then
        echo "Indexing $fasta"
        samtools faidx "$fasta"
    fi
    contigs="$(cut -f1,2 "${fasta}.fai")"
    for i in "${!GENOME_CONTIGS[@]}"; do
        [[ "${GENOME_CONTIGS[$i]}" != "$contigs" ]] || \
            die "genomes '${GENOMES[$i]}' and '$genome' have identical contigs, so a BAM cannot be matched to one of them."
    done
    GENOME_CONTIGS+=("$contigs")
done

# ============================================================================
# BAMs: Uncalled4-aligned, indexed, and matched to a genome
# ============================================================================
# A BAM belongs to the genome whose contigs - names, lengths and order - are its
# @SQ lines. Order matters: reactivity merges files in .fai order.
declare -a RAW_GENOMES=()       # parallel to RAW_KEYS
declare -a RAW_DEPTHS=()        # rough mean depth, for size warnings only
declare -a RAW_MODS=()          # codes in the MM tags of controls, e.g. "21839 a m"
for i in "${!RAW_KEYS[@]}"; do
    name="${RAW_KEYS[$i]}"
    bam="${RAW_VALS[$i]}"
    [[ -f "$bam" ]] || die "BAM not found for sample '$name': $bam"

    contigs="$(samtools view -H "$bam" | awk -F'\t' '
        $1 == "@SQ" {
            sn = ln = ""
            for (i = 2; i <= NF; i++) {
                if (substr($i, 1, 3) == "SN:") sn = substr($i, 4)
                if (substr($i, 1, 3) == "LN:") ln = substr($i, 4)
            }
            print sn "\t" ln
        }')" || die "samtools could not read the header of $bam"
    [[ -n "$contigs" ]] || die "$bam has no reference sequences in its header; it is not aligned."

    match=""
    for g in "${!GENOMES[@]}"; do
        [[ "${GENOME_CONTIGS[$g]}" == "$contigs" ]] && match="${GENOMES[$g]}"
    done
    if [[ -z "$match" ]]; then
        for g in "${!GENOMES[@]}"; do
            if [[ "$(sort <<< "${GENOME_CONTIGS[$g]}")" == "$(sort <<< "$contigs")" ]]; then
                die "$bam has the contigs of '${GENOMES[$g]}' in a different order." \
                    "Use the FASTA the reads were aligned to."
            fi
        done
        die "$bam was not aligned to any genome in CONFIG." \
            "First contig in the BAM: $(head -n 1 <<< "$contigs" | tr '\t' ' ') nt" \
            "Genomes in CONFIG:       ${GENOMES[*]}" \
            "Contig names and lengths must match the FASTA exactly."
    fi
    RAW_GENOMES+=("$match")

    # Uncalled4 writes the DTW reference coordinates to the 'ur' tag. '|| true' on
    # samtools: head closes the pipe early, and pipefail would report that as a failure.
    records="$({ samtools view "$bam" 2>/dev/null || true; } | head -n 200)"
    if [[ -z "$records" ]]; then
        warn "$bam has no reads."
    elif ! grep -q $'\tur:B:' <<< "$records"; then
        die "$bam has no Uncalled4 signal alignment (no 'ur' tag in its first reads)." \
            "Inputs are BAMs from 'nanoprint preprocess', not plain alignments."
    fi

    if [[ ! -f "${bam}.bai" ]]; then
        echo "Indexing $bam"
        samtools index "$bam"
    fi

    # Reads from the index x mean length of the first reads / genome size.
    mean_length="$(awk -F'\t' '{ n += length($10) } END { print (NR ? n / NR : 0) }' <<< "$records")"
    RAW_DEPTHS+=("$(samtools idxstats "$bam" | awk -F'\t' -v m="$mean_length" \
        '{ size += $2; n += $3 } END { printf "%d", n * m / size }')")

    # Natural modifications, controls only. An MM tag is a list of <base><strand><codes>
    # entries (C+m?,5,12;A+a?,1); codes are single letters, or one ChEBI number.
    mods=""
    if in_list "$name" "${CONTROLS[@]}"; then
        mods="$(awk -F'\t' '{
                for (i = 12; i <= NF; i++) if ($i ~ /^M[Mm]:Z:/) {
                    n = split(substr($i, 6), entry, ";")
                    for (j = 1; j <= n; j++) {
                        code = entry[j]
                        sub(/,.*/, "", code)
                        code = substr(code, 3)
                        gsub(/[?.]/, "", code)
                        if (code ~ /^[0-9]+$/) seen[code] = 1
                        else for (k = 1; k <= length(code); k++) seen[substr(code, k, 1)] = 1
                    }
                }
            } END { for (code in seen) print code }' <<< "$records" | sort | tr '\n' ' ')"
        if [[ -z "$mods" && -n "$records" ]]; then
            warn "$bam has no methylation calls (MM/ML tags), so natural modification is skipped for it. It was basecalled without a modification model."
        fi
        if [[ "$(basename "${CLAIR3_MODEL:-none}")" == *with_mv* && -n "$records" ]] && \
           ! grep -q $'\tmv:B:' <<< "$records"; then
            die "$CLAIR3_MODEL needs the basecaller's move table, and $bam has none ('mv' tag)." \
                "Use a model without '_with_mv' in its name."
        fi
    fi
    RAW_MODS+=("$mods")
done

raw_genome() {  # raw_genome <sample>
    local i
    for i in "${!RAW_KEYS[@]}"; do
        [[ "${RAW_KEYS[$i]}" == "$1" ]] && { echo "${RAW_GENOMES[$i]}"; return 0; }
    done
}

declare -a PAIR_GENOMES=()
for i in "${!PAIRS[@]}"; do
    t_genome="$(raw_genome "${TREATMENTS[$i]}")"
    c_genome="$(raw_genome "${CONTROLS[$i]}")"
    [[ "$t_genome" == "$c_genome" ]] || \
        die "pair '${PAIRS[$i]}' mixes genomes: treated is aligned to '$t_genome', control to '$c_genome'."
    PAIR_GENOMES+=("$t_genome")
done

for genome in "${GENOMES[@]}"; do
    in_list "$genome" "${RAW_GENOMES[@]}" || warn "no BAM is aligned to genome '$genome'."
done

# ============================================================================
# Features: which genomes each BED applies to
# ============================================================================
features_on() {         # features_on <genome index> <bed>: number of features
    awk -F'\t' 'NR == FNR { seen[$1] = 1; next } ($1 in seen) { n++ } END { print n + 0 }' \
        <(echo "${GENOME_CONTIGS[$1]}") "$2"
}

feature_genomes() {     # feature_genomes <set>: RESULT = names of the genomes it is on
    local bed="resources/features/$1.bed" g n
    RESULT=""
    [[ -f "$bed" ]] || die "feature BED file not found: $bed"
    for g in "${!GENOMES[@]}"; do
        n="$(features_on "$g" "$bed")"
        if [[ "$n" -gt 0 ]]; then RESULT="$RESULT ${GENOMES[$g]}"; fi
    done
    RESULT="${RESULT# }"
    [[ -n "$RESULT" ]] || die "no feature in $bed is on a contig of any genome in CONFIG."
}

declare -a FEATURE_GENOMES=() SM_GENOMES=()     # space-separated, parallel to the sets
for feature in ${FEATURES[@]+"${FEATURES[@]}"}; do
    feature_genomes "$feature"
    FEATURE_GENOMES+=("$RESULT")
done
for i in "${!SM_FEATURES[@]}"; do
    feature_genomes "${SM_FEATURES[$i]}"
    SM_GENOMES+=("$RESULT")
    # One row per read, feature and position adds up quickly, so say so before the run.
    for k in "${!RAW_KEYS[@]}"; do
        for g in "${!GENOMES[@]}"; do
            [[ "${GENOMES[$g]}" == "${RAW_GENOMES[$k]}" ]] || continue
            n="$(features_on "$g" "resources/features/${SM_FEATURES[$i]}.bed")"
            rows="$(awk -v n="$n" -v w="$((SM_UP[i] + SM_DOWN[i] + 1))" -v d="${RAW_DEPTHS[$k]}" \
                    'BEGIN { printf "%d", n * w * d / 1e6 }')"
            if [[ "$rows" -ge 200 ]]; then
                warn "^sm ${SM_FEATURES[$i]} would give about $rows million rows for ${RAW_KEYS[$k]} ($n features, depth ${RAW_DEPTHS[$k]}), per error type. Consider fewer features or a narrower window."
            fi
        done
    done
done

# ============================================================================
# Modification calling
# ============================================================================
for i in "${!POD5_KEYS[@]}"; do
    in_list "${POD5_KEYS[$i]}" "${RAW_KEYS[@]}" || \
        die "^pod5 names '${POD5_KEYS[$i]}', which is not a sample." "Samples: ${RAW_KEYS[*]}"
    [[ -e "${POD5_VALS[$i]}" ]] || die "^pod5 path not found: ${POD5_VALS[$i]}"
done

# Remora is unusable without the k-mer level table: on js4031 the run completed and
# its files looked plausible, but the per-k-mer SD was 0.4-1.0 against 0.05-0.13.
if in_list "remora" "${MOD_BACKENDS[@]}"; then
    [[ -n "$REMORA_LEVELS" ]] || \
        die "'^mod-calls remora' needs a k-mer level table (^remora-levels)." \
            "git clone https://github.com/nanoporetech/kmer_models.git" \
            "R10.4.1 400 bps: dna_r10.4.1_e8.2_400bps/9mer_levels_v1.txt"
    for name in "${RAW_KEYS[@]}"; do
        in_list "$name" ${POD5_KEYS[@]+"${POD5_KEYS[@]}"} || \
            die "'^mod-calls remora' reads raw signal, and sample '$name' has no ^pod5 line."
    done
fi
[[ -z "$REMORA_LEVELS" || -f "$REMORA_LEVELS" ]] || die "^remora-levels table not found: $REMORA_LEVELS"

for i in "${!POOL_NAMES[@]}"; do
    pool="${POOL_NAMES[$i]}"
    [[ "$pool" != "matched" ]] || die "^mod-pool cannot be named 'matched'."
    in_list "$pool" "${RAW_KEYS[@]}" && die "^mod-pool name '$pool' is also a sample name."
    pool_genome=""
    for m in ${POOL_MEMBERS[$i]}; do
        in_list "$m" "${RAW_KEYS[@]}" || \
            die "^mod-pool '$pool' names '$m', which is not a sample." "Samples: ${RAW_KEYS[*]}"
        g="$(raw_genome "$m")"
        [[ -z "$pool_genome" || "$pool_genome" == "$g" ]] || die "^mod-pool '$pool' mixes genomes."
        pool_genome="$g"
    done
done

# ============================================================================
# Variant calling
# ============================================================================
if [[ -n "$CLAIR3_MODEL" ]]; then
    [[ -d "$CLAIR3_MODEL" ]] || die "^clair3-model is not a folder: $CLAIR3_MODEL"
    # No default: either choice is wrong for half the genomes this runs on, and quietly.
    [[ -n "$PLOIDY" ]] || die "variant calling needs ^ploidy: 'haploid' (bacteria, mtDNA, plasmids) or 'diploid'."
    command -v "$CLAIR3_BIN" > /dev/null || \
        warn "clair3 was not found: $CLAIR3_BIN. Set ^clair3-bin to the full path of run_clair3.sh."
fi

# ============================================================================
# Tools the run will need, some of them only hours in
# ============================================================================
missing=""
for tool in snakemake samtools bedGraphToBigWig; do
    command -v "$tool" > /dev/null || missing="$missing $tool"
done
if [[ -n "${RAW_MODS[*]// /}" ]] && ! command -v modkit > /dev/null; then missing="$missing modkit"; fi
if [[ -n "$CLAIR3_MODEL" ]] && ! command -v bedToBigBed > /dev/null; then missing="$missing bedToBigBed"; fi
for module in numpy pysam uncalled4 plotly; do
    python3 -c "import importlib.util, sys; sys.exit(importlib.util.find_spec('$module') is None)" || \
        missing="$missing $module(python)"
done
[[ -z "$missing" ]] || warn "not found in this environment, and the run will fail without:$missing"

# ============================================================================
# Write the Snakefile
# ============================================================================
{
    echo "# Generated by CONFIG.sh from $CONFIG_FILE on $(date '+%Y-%m-%d %H:%M')."
    echo "# Do not edit: change CONFIG and regenerate."
    echo ""
    echo "REPORT_DATE = \"$(date '+%Y%m%d')\"        # names the report; set when CONFIG.sh runs"
    echo ""
    echo "GENOMES = $(python_list "${GENOMES[@]}")"
    echo "STRANDS = [\"for\", \"rev\"]"
    echo ""
    echo "# Uncalled4-aligned BAM of each sample, and the genome it is aligned to"
    echo "RAW_SAMPLES = $(python_list "${RAW_KEYS[@]}")"
    echo "UNCALLED4_PATHS = {"
    for i in "${!RAW_KEYS[@]}"; do echo "    \"${RAW_KEYS[$i]}\": \"${RAW_VALS[$i]}\","; done
    echo "}"
    echo "RAW_GENOME = {"
    for i in "${!RAW_KEYS[@]}"; do echo "    \"${RAW_KEYS[$i]}\": \"${RAW_GENOMES[$i]}\","; done
    echo "}"
    echo ""
    echo "# Pairs: name -> (treated sample, control sample)"
    echo "SAMPLES = $(python_list "${PAIRS[@]}")"
    echo "RELATIONSHIPS = {"
    for i in "${!PAIRS[@]}"; do
        echo "    \"${PAIRS[$i]}\": (\"${TREATMENTS[$i]}\", \"${CONTROLS[$i]}\"),"
    done
    echo "}"
    echo "PAIR_GENOME = {"
    for i in "${!PAIRS[@]}"; do echo "    \"${PAIRS[$i]}\": \"${PAIR_GENOMES[$i]}\","; done
    echo "}"
    echo ""
    echo "# Feature sets: nt upstream, nt downstream, window step; genomes they are on"
    echo "FEATURES = $(python_list ${FEATURES[@]+"${FEATURES[@]}"})"
    echo "FEATURE_WINDOWS = {"
    for i in "${!FEATURES[@]}"; do
        echo "    \"${FEATURES[$i]}\": (${FEATURE_UP[$i]}, ${FEATURE_DOWN[$i]}, ${FEATURE_STEP[$i]}),"
    done
    echo "}"
    echo "FEATURE_GENOMES = {"
    for i in "${!FEATURES[@]}"; do
        echo "    \"${FEATURES[$i]}\": $(python_list ${FEATURE_GENOMES[$i]}),"
    done
    echo "}"
    echo "FEATURE_ERRORS = $(python_list "${FEATURE_ERRORS[@]}")"
    echo ""
    echo "# Single-molecule feature sets: nt upstream, nt downstream; genomes they are on"
    echo "SM_FEATURES = $(python_list ${SM_FEATURES[@]+"${SM_FEATURES[@]}"})"
    echo "SM_WINDOWS = {"
    for i in "${!SM_FEATURES[@]}"; do echo "    \"${SM_FEATURES[$i]}\": (${SM_UP[$i]}, ${SM_DOWN[$i]}),"; done
    echo "}"
    echo "SM_GENOMES = {"
    for i in "${!SM_FEATURES[@]}"; do echo "    \"${SM_FEATURES[$i]}\": $(python_list ${SM_GENOMES[$i]}),"; done
    echo "}"
    echo "SM_ERRORS = $(python_list "${SM_ERRORS[@]}")"
    echo ""
    echo "# Read filter and coverage cutoff"
    echo "FILTER_MAPQ = $FILTER_MAPQ"
    echo "MIN_COV = $MIN_COV"
    echo "SIGNAL_WINDOW = $SIGNAL_WINDOW"
    echo ""
    echo "# Modification calling"
    echo "MOD_BACKENDS = $(python_list "${MOD_BACKENDS[@]}")"
    echo "MOD_THRESHOLD = \"$MOD_THRESHOLD\""
    echo "MOD_FISHER_LAG = $MOD_FISHER_LAG"
    echo "MOD_MAD = $MOD_MAD"
    echo "MOD_MAX_OBS = $MOD_MAX_OBS"
    echo "MOD_MIN_KMER_OBS = $MOD_MIN_KMER_OBS"
    echo "MOD_FLANK = \"$MOD_FLANK\""
    echo "MOD_SCALE = \"$MOD_SCALE\""
    echo "MOD_POOLS = {"
    for i in "${!POOL_NAMES[@]}"; do
        echo "    \"${POOL_NAMES[$i]}\": $(python_list ${POOL_MEMBERS[$i]}),"
    done
    echo "}"
    echo "POD5_PATHS = {"
    for i in "${!POD5_KEYS[@]}"; do echo "    \"${POD5_KEYS[$i]}\": \"${POD5_VALS[$i]}\","; done
    echo "}"
    echo "REMORA_LEVELS = \"$REMORA_LEVELS\""
    echo ""
    echo "# Natural modification: MM codes of each control that has any; motifs to restrict to"
    echo "NATURAL_MODS = {"
    for i in "${!RAW_KEYS[@]}"; do
        if [[ -n "${RAW_MODS[$i]}" ]]; then
            echo "    \"${RAW_KEYS[$i]}\": $(python_list ${RAW_MODS[$i]}),"
        fi
    done
    echo "}"
    echo "MOTIFS = ["
    for m in ${MOTIFS[@]+"${MOTIFS[@]}"}; do echo "    (\"${m% *}\", ${m#* }),"; done
    echo "]"
    echo ""
    echo "# Variants: off without a model"
    echo "CLAIR3_MODEL = \"$CLAIR3_MODEL\""
    echo "CLAIR3_BIN = \"$CLAIR3_BIN\""
    echo "PLOIDY = \"$PLOIDY\""
    cat << 'EOF'

include: "workflow/rules/common.smk"
include: "workflow/rules/phase1_inputs.smk"
include: "workflow/rules/phase2_perbase_error.smk"
include: "workflow/rules/phase2b_signal_deviation.smk"
include: "workflow/rules/phase2c_mod_calling.smk"
include: "workflow/rules/phase2d_current.smk"
include: "workflow/rules/phase1b_mapping_stats.smk"
include: "workflow/rules/phase3_reactivity.smk"
include: "workflow/rules/phase5_annotation.smk"
include: "workflow/rules/phase5b_single_molecule.smk"
include: "workflow/rules/phase6_natural_modification.smk"
include: "workflow/rules/phase6b_variants.smk"
include: "workflow/rules/phase7_report.smk"


rule all:
    input:
        REPORT,
        mapping_stats_targets(),
        basecall_error_targets(),
        dtw_error_targets(),
        modification_targets(),
        current_error_targets(),
        reactivity_targets(),
        annotation_targets(),
        single_molecule_targets(),
        natural_modification_targets(),
        variant_targets(),
EOF
} > "$OUTPUT_FILE"

# ============================================================================
# Summary
# ============================================================================
echo "Generated $OUTPUT_FILE from $CONFIG_FILE"
echo ""
echo "Samples:"
for i in "${!RAW_KEYS[@]}"; do echo "  ${RAW_KEYS[$i]}  (${RAW_GENOMES[$i]})"; done
echo "Pairs:"
for i in "${!PAIRS[@]}"; do echo "  ${PAIRS[$i]}: ${TREATMENTS[$i]} vs ${CONTROLS[$i]}"; done
echo "Feature sets:         ${FEATURES[*]:-none}"
echo "Single molecules:     ${SM_FEATURES[*]:-none}"
echo "MAPQ cutoff:          $FILTER_MAPQ"
echo "Coverage cutoff:      $MIN_COV per strand"
echo "Modification calling: ${MOD_BACKENDS[*]}, $MOD_THRESHOLD"
echo "Natural modification (controls):"
for i in "${!RAW_KEYS[@]}"; do
    if in_list "${RAW_KEYS[$i]}" "${CONTROLS[@]}"; then echo "  ${RAW_KEYS[$i]}: ${RAW_MODS[$i]:-none}"; fi
done
echo "Variants (controls):  ${CLAIR3_MODEL:-off}${PLOIDY:+, $PLOIDY}"
