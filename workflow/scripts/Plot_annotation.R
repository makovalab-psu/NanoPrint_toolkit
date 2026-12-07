#!/usr/bin/env Rscript

# Plot Annotation: Plot mean coverage, per-base error, and reactivity
# around genomic features from averaged annotation files.
#
# Reads one forward-strand and one reverse-strand averaged annotation file,
# then produces a 3-panel PDF (Coverage | Per-base Error | Reactivity) arranged
# in a single row, plus Mod-call Fraction | Mod-call Reactivity panels when the
# files carry mod-call columns (phase 3c, ^mod-calls).  Lines are coloured by Sample (Treatment/Control) and use
# solid (forward) or dotted (reverse) line type for the genome strand.
#
# Usage:
#   Rscript Plot_annotation.R <forward.txt.gz> <reverse.txt.gz> <output.pdf>

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(gridExtra)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("Usage: Rscript Plot_annotation.R <forward.txt.gz> <reverse.txt.gz> <output.pdf>\n")
  quit(status = 1)
}

for_file <- args[1]
rev_file <- args[2]
out_pdf  <- args[3]

# ── Read both files and tag with genome strand ────────────────────────────────
read_strand_file <- function(path, genome_strand) {
  tryCatch({
    con <- gzfile(path, "rt")
    on.exit(close(con))
    dat <- read.delim(con, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    dat$Genome_strand <- genome_strand
    dat
  }, error = function(e) {
    warning("Could not read: ", path, " — ", conditionMessage(e))
    NULL
  })
}

dat_for <- read_strand_file(for_file, "forward")
dat_rev <- read_strand_file(rev_file, "reverse")

# The two files can differ in columns (mod-call columns present in one only, e.g. a
# file from before ^f gained them): pad each to the union before binding.
parts <- Filter(Negate(is.null), list(dat_for, dat_rev))
all_cols <- unique(unlist(lapply(parts, names)))
parts <- lapply(parts, function(d) {
  for (col in setdiff(all_cols, names(d))) d[[col]] <- NA
  d[all_cols]
})
dat <- do.call(rbind, parts)
if (is.null(dat) || nrow(dat) == 0) stop("No data loaded from input files.")

# ── Coerce to numeric ─────────────────────────────────────────────────────────
dat$Distance      <- suppressWarnings(as.numeric(dat$Distance))
dat$Coverage      <- suppressWarnings(as.numeric(dat$Coverage))
dat$Perbase_error <- suppressWarnings(as.numeric(dat$Perbase_error))
dat$Reactivity    <- suppressWarnings(as.numeric(dat$Reactivity))
for (col in c("Mod_frac", "Mod_reactivity")) {
  if (!col %in% names(dat)) dat[[col]] <- NA_real_
  dat[[col]] <- suppressWarnings(as.numeric(dat[[col]]))
}

# Order genome strand so forward appears first in the legend
dat$Genome_strand <- factor(dat$Genome_strand, levels = c("forward", "reverse"))

# ── Aggregate across BED feature strand ("+"/"-") ─────────────────────────────
# The "Strand" column inside each file is the BED feature strand; we average
# it away so each (Distance, Sample, Genome_strand) has a single value.
dat_cov <- dat %>%
  filter(!is.na(Distance), !is.na(Coverage)) %>%
  group_by(Distance, Sample, Genome_strand) %>%
  summarise(Coverage = mean(Coverage, na.rm = TRUE), .groups = "drop")

dat_err <- dat %>%
  filter(!is.na(Distance), !is.na(Perbase_error)) %>%
  group_by(Distance, Sample, Genome_strand) %>%
  summarise(Perbase_error = mean(Perbase_error, na.rm = TRUE), .groups = "drop")

# Reactivity is only non-empty for Treatment rows
dat_react <- dat %>%
  filter(!is.na(Distance), !is.na(Reactivity)) %>%
  group_by(Distance, Sample, Genome_strand) %>%
  summarise(Reactivity = mean(Reactivity, na.rm = TRUE), .groups = "drop")

dat_mfrac <- dat %>%
  filter(!is.na(Distance), !is.na(Mod_frac)) %>%
  group_by(Distance, Sample, Genome_strand) %>%
  summarise(Mod_frac = mean(Mod_frac, na.rm = TRUE), .groups = "drop")

dat_mreact <- dat %>%
  filter(!is.na(Distance), !is.na(Mod_reactivity)) %>%
  group_by(Distance, Sample, Genome_strand) %>%
  summarise(Mod_reactivity = mean(Mod_reactivity, na.rm = TRUE), .groups = "drop")

has_mod <- nrow(dat_mreact) > 0

# ── Shared aesthetics ─────────────────────────────────────────────────────────
sample_colors  <- c("Treatment" = "black", "Control"   = "grey50")
strand_types   <- c("forward"   = "solid", "reverse"   = "dotted")

base_theme <- theme_classic(base_size = 6) +
  theme(
    text            = element_text(size = 6, color = "black"),
    axis.text       = element_text(size = 6, color = "black"),
    axis.title      = element_text(size = 6, color = "black"),
    legend.text     = element_text(size = 6, color = "black"),
    legend.title    = element_text(size = 6, color = "black"),
    plot.title      = element_text(size = 6, color = "black", hjust = 0.5),
    strip.text      = element_text(size = 6, color = "black"),
    axis.line       = element_line(color = "black"),
    axis.ticks      = element_line(color = "black"),
    legend.position = "none"
  )

# ── Panel 1: Mean coverage ────────────────────────────────────────────────────
p1 <- ggplot(dat_cov,
             aes(x = Distance, y = Coverage,
                 color = Sample, linetype = Genome_strand,
                 group = interaction(Sample, Genome_strand))) +
  geom_line(linewidth = 0.4) +
  scale_color_manual(values = sample_colors, name = "Sample") +
  scale_linetype_manual(values = strand_types, name = "Strand") +
  labs(title = "Mean Coverage", x = "Distance (bp)", y = "Coverage") +
  base_theme

# ── Panel 2: Per-base error ───────────────────────────────────────────────────
p2 <- ggplot(dat_err,
             aes(x = Distance, y = Perbase_error,
                 color = Sample, linetype = Genome_strand,
                 group = interaction(Sample, Genome_strand))) +
  geom_line(linewidth = 0.4) +
  scale_color_manual(values = sample_colors, name = "Sample") +
  scale_linetype_manual(values = strand_types, name = "Strand") +
  labs(title = "Per-Base Error", x = "Distance (bp)", y = "Per-base error") +
  base_theme

# ── Panel 3: Reactivity ───────────────────────────────────────────────────────
p3 <- ggplot(dat_react,
             aes(x = Distance, y = Reactivity,
                 color = Sample, linetype = Genome_strand,
                 group = interaction(Sample, Genome_strand))) +
  geom_line(linewidth = 0.4) +
  scale_color_manual(values = sample_colors, name = "Sample") +
  scale_linetype_manual(values = strand_types, name = "Strand") +
  labs(title = "Reactivity", x = "Distance (bp)", y = "Reactivity") +
  base_theme

# ── Panels 4-5: Mod-call fraction and reactivity (phase 3c) ──────────────────
if (has_mod) {
  p4 <- ggplot(dat_mfrac,
               aes(x = Distance, y = Mod_frac,
                   color = Sample, linetype = Genome_strand,
                   group = interaction(Sample, Genome_strand))) +
    geom_line(linewidth = 0.4) +
    scale_color_manual(values = sample_colors, name = "Sample") +
    scale_linetype_manual(values = strand_types, name = "Strand") +
    labs(title = "Mod-call Fraction", x = "Distance (bp)", y = "Modified fraction") +
    base_theme

  p5 <- ggplot(dat_mreact,
               aes(x = Distance, y = Mod_reactivity,
                   color = Sample, linetype = Genome_strand,
                   group = interaction(Sample, Genome_strand))) +
    geom_line(linewidth = 0.4) +
    scale_color_manual(values = sample_colors, name = "Sample") +
    scale_linetype_manual(values = strand_types, name = "Strand") +
    labs(title = "Mod-call Reactivity", x = "Distance (bp)", y = "Mod-call reactivity") +
    base_theme
}

# Move legend to left side of the Coverage panel only (single vertical column)
p1 <- p1 + theme(
  legend.position  = "left",
  legend.direction = "vertical"
)

# ── Render PDF: 7 × 3 inches, three panels in one row (11 × 3, five, with mod calls)
dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
if (has_mod) {
  pdf(out_pdf, width = 11, height = 3)
  grid.arrange(p1, p2, p3, p4, p5, ncol = 5, nrow = 1, widths = c(1.4, 1, 1, 1, 1))
} else {
  pdf(out_pdf, width = 7, height = 3)
  grid.arrange(p1, p2, p3, ncol = 3, nrow = 1, widths = c(1.4, 1, 1))
}
dev.off()

cat("PDF written to:", out_pdf, "\n")
