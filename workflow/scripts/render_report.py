#!/usr/bin/env python3
"""
render_report.py - The run's HTML report: one self-contained page.

Reads a plan (JSON, written by the report_plan rule) that lists the run's settings and,
for each genome, its samples, pairs and summary files. Every input is already small:
distributions and correlations come from report_sample.py's fixed random positions, never
from the per-base files.

plotly.js is embedded once, so the page works without a network.

Colours mean the same thing on every plot: blue is a control, orange a treated sample;
aqua and red are a feature's coding and template strand; A, C, G and T are green, violet,
yellow and pink. Nothing here assumes which base a reagent reacts with.

Usage:
    render_report.py -p <plan.json> -o <report.html>
"""

import argparse
import csv
import gzip
import html
import json
import os
from datetime import datetime

import numpy as np
import plotly.graph_objects as go
from plotly.offline import get_plotlyjs
from plotly.subplots import make_subplots

CONTROL, TREATED = "#257de0", "#f47230"
STRAND_COLOURS = {"+": "#00b894", "-": "#ec4647"}
BASE_COLOURS = {"A": "#008a17", "C": "#6a4ce2", "G": "#f2a600", "T": "#ee7fac"}
DIVERGING = [[0, "#ec4647"], [0.5, "#efefef"], [1, "#257de0"]]
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

TITLES = {"basecall_error": "Basecall error", "dtw_error": "DTW error",
          "current_error": "Current", "modification": "Modification rate"}
UNITS = {"basecall_error": "error probability", "dtw_error": "mean squared deviation",
         "current_error": "mean current (normalised)", "modification": "fraction of reads modified"}


# ---------------------------------------------------------------------------
# Formatting
# ---------------------------------------------------------------------------

esc = html.escape


def title_of(error_type, backends):
    name, _, backend = error_type.partition("/")
    return TITLES[name] + (f" ({backend})" if backend and len(backends) > 1 else "")


def unit_of(error_type):
    return UNITS[error_type.partition("/")[0]]


def number(value, digits=3):
    """A table cell: thousands separators for large values, NA for missing ones."""
    if value in (None, "", "NA"):
        return "NA"
    x = float(value)
    if not np.isfinite(x):
        return "NA"
    if x == int(x) and abs(x) < 1e15:
        return f"{int(x):,}"
    return f"{x:,.1f}" if abs(x) >= 100 else f"{x:.{digits}g}"


def table(headers, rows, note=""):
    """rows of ready-made strings; the first column is a name, the rest are numbers."""
    head = "".join(f"<th>{esc(h)}</th>" for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{esc(str(c))}</td>" for c in row) + "</tr>"
                   for row in rows)
    return (f'<div class="scroll"><table><thead><tr>{head}</tr></thead>'
            f"<tbody>{body}</tbody></table></div>" + (f'<p class="note">{note}</p>' if note else ""))


def details(summary, content):
    return f"<details><summary>{esc(summary)}</summary>{content}</details>"


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

class Figure:
    """A grid of small plots with shared styling and one legend."""

    def __init__(self, titles, columns, x="", y="", height=230, **options):
        self.columns = min(columns, len(titles))
        self.rows = -(-len(titles) // self.columns)
        gap = 70 / (self.rows * height)
        self.fig = make_subplots(rows=self.rows, cols=self.columns,
                                 subplot_titles=[esc(t) for t in titles],
                                 horizontal_spacing={1: 0, 2: 0.085, 3: 0.06}.get(self.columns, 0.045),
                                 vertical_spacing=min(gap, 0.9 / max(1, self.rows - 1))
                                 if self.rows > 1 else 0, **options)
        self.fig.update_layout(
            height=self.rows * height + 90, margin=dict(l=62, r=16, t=64, b=46),
            paper_bgcolor="#ffffff", plot_bgcolor="#ffffff", hovermode="closest",
            font=dict(family="system-ui, -apple-system, 'Segoe UI', sans-serif", size=12, color=MUTED),
            legend=dict(orientation="h", x=0, y=1, yref="container", yanchor="top",
                        font=dict(color=INK, size=12)))
        self.fig.update_annotations(font=dict(size=12, color=INK))
        self.fig.update_layout(separators=".,")
        self.fig.update_xaxes(separatethousands=True, showgrid=False, linecolor=GRID, ticks="outside", tickcolor=GRID)
        self.fig.update_yaxes(gridcolor=GRID, zeroline=False, rangemode="tozero", exponentformat="power")
        for column in range(1, self.columns + 1):
            # The last plot of a column carries its x title, even if the last row is short.
            row = self.rows if column <= len(titles) - (self.rows - 1) * self.columns else self.rows - 1
            self.fig.update_xaxes(title_text=x, title_font_size=12, title_standoff=6,
                                  row=row, col=column)
        for row in range(1, self.rows + 1):
            self.fig.update_yaxes(title_text=y, title_font_size=12, title_standoff=8, row=row, col=1)
        self.named = set()

    def place(self, i):
        return dict(row=i // self.columns + 1, col=i % self.columns + 1)

    def line(self, i, x, y, name, colour, hover, step=False):
        self.fig.add_trace(go.Scatter(
            x=x, y=y, customdata=y if step else None, name=esc(name), legendgroup=name, showlegend=name not in self.named,
            mode="lines", line=dict(color=colour, width=2, shape="hvh" if step else "linear"),
            hovertemplate=hover + f"<extra>{esc(name)}</extra>"), **self.place(i))
        self.named.add(name)

    def html(self, caption=""):
        body = self.fig.to_html(full_html=False, include_plotlyjs=False,
                                config={"displaylogo": False, "responsive": True})
        return f'<figure>{body}' + (f"<figcaption>{caption}</figcaption>" if caption else "") + "</figure>"


def histogram(values, low, high, bins=80):
    """Bin centres and the share of values in each; the ends collect what lies outside."""
    counts, edges = np.histogram(np.clip(values, low, high), bins, (low, high))
    return (edges[:-1] + edges[1:]) / 2, counts / max(1, values.size)


def mostly_zero(error_type):
    """Types where most positions sit at or near zero: their shares go on a log scale, or
    that one spike would flatten everything else."""
    return error_type.partition("/")[0] in ("dtw_error", "modification")


def log_shares(fig, floor=1e-4):
    """Shares below the floor, empty bins included, are drawn on the baseline: a log axis
    cannot show 0, and leaving them out would hide a lone tall bin between two empty ones.
    The tooltip keeps the true share."""
    for trace in fig.fig.data:
        trace.y = np.maximum(np.asarray(trace.customdata, dtype=float), floor)
    fig.fig.update_yaxes(type="log", dtick=1, tickformat=".3~g", rangemode="normal",
                         range=[np.log10(floor), 0.1])


def limits(arrays, tail=0.005):
    """Common x range: the central 99% of all values together."""
    pooled = np.concatenate(arrays) if arrays else np.zeros(0)
    if pooled.size == 0:
        return 0.0, 1.0
    low, high = np.quantile(pooled, [tail, 1 - tail])
    return (float(low), float(high)) if high > low else (float(low) - 0.5, float(low) + 0.5)


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------

class Samples:
    """report_sample.py files, each loaded once."""

    def __init__(self):
        self.cache = {}

    def get(self, path):
        if path not in self.cache:
            with np.load(path) as data:
                self.cache[path] = (data["value"].astype(np.float64), data["base"])
        return self.cache[path]

    def values(self, path, only=None):
        """Values present; only, a string such as 'T' or 'ACG', limits the bases."""
        value, bases = self.get(path)
        keep = np.isfinite(value)
        if only is not None:
            keep &= np.isin(bases, ["ACGT".index(base) for base in only])
        return value[keep]


def ranks(x):
    """Ranks with ties averaged."""
    _, inverse, counts = np.unique(x, return_inverse=True, return_counts=True)
    last = np.cumsum(counts)
    return (last - (counts - 1) / 2)[inverse]


def correlation(a, b):
    """(Spearman, Pearson, positions) over positions both files have."""
    both = np.isfinite(a) & np.isfinite(b)
    n = int(both.sum())
    if n < 3 or np.ptp(a[both]) == 0 or np.ptp(b[both]) == 0:
        return np.nan, np.nan, n
    return (np.corrcoef(ranks(a[both]), ranks(b[both]))[0, 1],
            np.corrcoef(a[both], b[both])[0, 1], n)


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def value(row, column):
    """A number from the stats table, or None."""
    text = row.get(column, "NA")
    return None if text in ("NA", "") else float(text)


# ---------------------------------------------------------------------------
# Sections. Each returns HTML, or '' when it has nothing to show.
# ---------------------------------------------------------------------------

def check_section(genome, rows, plan):
    """What to look at first. The limits are rules of thumb, stated with each message."""
    messages, good = [], []
    target = float(plan["threshold"].lstrip("fpr"))
    by_name = {row["sample"]: row for row in rows}
    for row in rows:
        name = esc(row["sample"])
        usable = value(row, "breadth_min_cov")
        if usable is not None and usable < 0.8:
            messages.append(f"<b>{name}</b>: only {usable:.0%} of positions have {plan['min_cov']} "
                            f"reads on a strand. The rest have no reactivity.")
        for backend in plan["backends"]:
            mean = value(row, f"mod_mean_{backend}")
            label = f"{name} ({backend})" if len(plan["backends"]) > 1 else name
            if mean is None:
                messages.append(f"<b>{label}</b>: no modification rate at all. The sample is too "
                                f"shallow for its k-mer model or for the coverage cutoff.")
            elif "control" in row["role"] and mean > 2 * target:
                messages.append(f"<b>{label}</b>: {mean:.1%} of the control's bases are called "
                                f"modified, more than twice the {target:.0%} the threshold aims for.")
    for pair, (treated, control) in genome["pairs"].items():
        for backend in plan["backends"]:
            rates = {base: (value(by_name[treated], f"mod_mean_{base}_{backend}"),
                            value(by_name[control], f"mod_mean_{base}_{backend}")) for base in "ACGT"}
            rates = {base: r for base, r in rates.items() if None not in r}
            if not rates:
                continue
            base = max(rates, key=lambda b: rates[b][0] - rates[b][1])
            t, c = rates[base]
            text = (f"<b>{esc(pair)}</b>: the most affected base is {base}, called modified in {t:.1%} of "
                    f"treated and {c:.1%} of control reads ({backend}).")
            if t <= 1.5 * c:
                messages.append(text + " No base reaches 1.5 times its control, so there is little sign of "
                                       "a reaction.")
            else:
                good.append(text)
    items = "".join(f'<li class="warn"><span>&#9888; Check</span>{m}</li>' for m in messages)
    items += "".join(f'<li class="good"><span>&#10003; OK</span>{m}</li>' for m in good)
    return f'<ul class="checks">{items}</ul>' if items else ""


STAT_COLUMNS = (("sample", "Sample"), ("role", "Role"), ("reads", "Reads"),
                ("total_bases", "Bases"), ("read_length_n50", "N50 (nt)"),
                ("median_base_quality", "Median base quality"),
                ("alignment_error_rate", "Alignment error"), ("depth_mean", "Mean depth"),
                ("depth_cv", "Depth CV"), ("breadth_1x", "Breadth, 1x"),
                ("breadth_min_cov", "Usable for reactivity"))


def mapping_section(genome, rows, plan):
    names = [c for c, _ in STAT_COLUMNS]
    out = table([label for _, label in STAT_COLUMNS],
                [[row[c] if c in ("sample", "role") else number(row[c]) for c in names] for row in rows],
                f"“Usable for reactivity” is the share of positions with at least "
                f"{plan['min_cov']} reads on a strand. Counts are of reads in the BAM; unmapped reads "
                f"were removed before this pipeline.")
    out += details("All columns of the mapping stats table",
                   table(list(rows[0]), [[row[c] if not row[c].replace(".", "").replace("-", "")
                                          .replace("e", "").isdigit() else number(row[c], 4)
                                          for c in row] for row in rows]))

    data = {}
    for name, path in genome["samples"].items():
        with open(path) as fh:
            data[name] = json.load(fh)
    pairs = genome["pairs"]

    def per_pair(x, y, caption, draw, columns=3, **axes):
        fig = Figure(list(pairs), columns, x, y)
        for i, (treated, control) in enumerate(pairs.values()):
            draw(fig, i, data[control], "Control", CONTROL)
            draw(fig, i, data[treated], "Treated", TREATED)
        fig.fig.update_xaxes(**axes)
        return fig.html(caption)

    def lengths(kind):
        def draw(fig, i, d, name, colour):
            y = np.array(d["read_length"][kind], dtype=float)
            fig.line(i, d["read_length"]["centre"], y / max(1, y.sum()), name, colour,
                     "%{x:,.0f} nt: %{y:.2%}")
        return draw

    def quality(fig, i, d, name, colour):
        y = np.array(d["base_quality"], dtype=float)
        fig.line(i, np.arange(y.size), y / max(1, y.sum()), name, colour, "Q%{x}: %{y:.2%}")

    def depth(fig, i, d, name, colour):
        fig.line(i, d["depth_at_least"]["depth"], d["depth_at_least"]["fraction"], name, colour,
                 "%{y:.1%} of the genome has %{x}x or more")

    out += "<h4>Read length</h4>"
    out += per_pair("Read length (nt)", "Share of bases", "Weighted by bases: how much sequence is in "
                    "reads of each length.", lengths("bases"), type="log")
    out += details("The same, counting reads", per_pair(
        "Read length (nt)", "Share of reads", "Weighted by reads: short reads count as much as long "
        "ones.", lengths("reads"), type="log"))
    out += "<h4>Base quality</h4>"
    out += per_pair("Phred quality", "Share of bases", "A treated sample shifted left has bases the "
                    "basecaller was less sure of.", quality)
    out += "<h4>Coverage</h4>"
    out += per_pair("Depth, both strands", "Share of genome", "Share of the genome covered at least "
                    "this deeply. A steep drop means even coverage.", depth)
    out += depth_along(pairs, data)
    return out


def depth_along(pairs, data):
    """Mean depth per bin along the contigs, end to end in genome order."""
    layout = next(iter(data.values()))["depth_along"]
    shown = sorted(range(len(layout["contigs"])), key=lambda k: -layout["contigs"][k]["length"])[:40]
    shown.sort()
    step = layout["bin_size"]
    x, label, borders, at = [], [], [], 0
    for k in shown:
        contig = layout["contigs"][k]
        for b in range(len(contig["depth"])):
            x.append(at + b * step + step / 2)
            label.append(f"{esc(contig['name'])}:{b * step + 1:,}")
        at += contig["length"]
        borders.append(at)
    fig = Figure(list(pairs), 1, "Position along the contigs, end to end (nt)", "Mean depth", height=170)
    for i, (treated, control) in enumerate(pairs.values()):
        for sample, name, colour in ((control, "Control", CONTROL), (treated, "Treated", TREATED)):
            contigs = data[sample]["depth_along"]["contigs"]
            y = [d for k in shown for d in contigs[k]["depth"]]
            fig.line(i, x, y, name, colour, "%{text}<br>%{y:.1f}x")
            fig.fig.data[-1].text = label
        for border in borders[:-1]:
            fig.fig.add_vline(border, line=dict(color="#bdbdbd", width=1), **fig.place(i))
    left_out = len(layout["contigs"]) - len(shown)
    return fig.html(f"Mean depth in windows of {step:,} nt. Vertical lines separate contigs."
                    + (f" The {left_out} shortest contigs are not shown." if left_out else ""))


def error_section(genome, plan, samples):
    out = ""
    for error_type, by_pair in genome["errors"].items():
        if not by_pair:
            continue
        arrays = [samples.values(p) for paths in by_pair.values() for p in paths]
        low, high = limits(arrays)
        titles = [f"{pair}: {base}" for pair in by_pair for base in "ACGT"]
        fig = Figure(titles, 4, unit_of(error_type).capitalize(), "Share", height=190)
        means_table = []
        for i, (pair, (treated, control)) in enumerate(by_pair.items()):
            row = [pair]
            for j, base in enumerate("ACGT"):
                for path, name, colour in ((control, "Control", CONTROL), (treated, "Treated", TREATED)):
                    x = samples.values(path, base)
                    row.append(number(x.mean()) if x.size else "NA")
                    if x.size:
                        fig.line(4 * i + j, *histogram(x, low, high), name, colour,
                                 "%{x:.3g}: %{customdata:.2%} of positions", step=True)
            means_table.append(row)
        if mostly_zero(error_type):
            log_shares(fig)
        title = title_of(error_type, plan["backends"])
        out += f"<h4>{title}</h4>" + fig.html(
            "Positions by the base on the strand that was read. The outermost bins include everything "
            "beyond the axis." + (" Shares are on a log scale; anything under 0.01% is on the baseline." if mostly_zero(error_type) else ""))
        out += details(f"{title}: mean values", table(
            ["Pair"] + [f"{base}, {who}" for base in "ACGT" for who in ("control", "treated")], means_table))
    return out


def reactivity_section(genome, plan, samples):
    out = ""
    for error_type, by_pair in genome["reactivity"].items():
        if not by_pair:
            continue
        title = title_of(error_type, plan["backends"])
        low, high = limits([samples.values(p) for p in by_pair.values()])
        fig = Figure(list(by_pair), 3, f"Treated − control, {unit_of(error_type)}", "Share")
        for i, (pair, path) in enumerate(by_pair.items()):
            for base in "ACGT":
                x = samples.values(path, base)
                if x.size:
                    fig.line(i, *histogram(x, low, high), base, BASE_COLOURS[base],
                             "%{x:.3g}: %{customdata:.2%} of positions", step=True)
            fig.fig.add_vline(0, line=dict(color=MUTED, width=1.5, dash="6px,4px"), **fig.place(i))
        if mostly_zero(error_type):
            log_shares(fig)
        out += f"<h4>{title}</h4>" + fig.html(
            "Positions by the base on the strand that was read. A base the reagent reacts with sits apart "
            "from the rest. The dashed line is zero: no difference from the control. The "
            "outermost bins include everything beyond the axis."
            + (" Shares are on a log scale; anything under 0.01% is on the baseline." if mostly_zero(error_type) else ""))
        if len(by_pair) > 1:
            out += heatmap({pair: samples.get(path)[0] for pair, path in by_pair.items()},
                           f"{title}: agreement between pairs")
    return out


def heatmap(tracks, title):
    names = list(tracks)
    n = len(names)
    spearman, text, hover = np.full((n, n), np.nan), [[""] * n for _ in names], [[""] * n for _ in names]
    for i in range(n):
        for j in range(i + 1):
            s, p, positions = correlation(tracks[names[i]], tracks[names[j]])
            for a, b in ((i, j), (j, i)):
                spearman[a, b] = s
                text[a][b] = "NA" if np.isnan(s) else f"{s:.2f}"
                hover[a][b] = f"Pearson {p:.3f}, {positions:,} positions"
    size = min(760, 210 + 58 * n)
    fig = go.Figure(go.Heatmap(
        z=spearman, x=[esc(x) for x in names], y=[esc(x) for x in names], text=text, customdata=hover,
        texttemplate="%{text}" if n <= 14 else None, zmin=-1, zmax=1, colorscale=DIVERGING, xgap=2, ygap=2,
        hovertemplate="%{y} and %{x}<br>Spearman %{z:.3f}<br>%{customdata}<extra></extra>",
        colorbar=dict(title="Spearman", thickness=12, outlinewidth=0)))
    fig.update_layout(height=size, width=size + 90, margin=dict(l=10, r=10, t=10, b=10),
                      paper_bgcolor="#ffffff", plot_bgcolor="#ffffff", font=dict(size=12, color=INK))
    fig.update_xaxes(automargin=True, showgrid=False)
    fig.update_yaxes(automargin=True, showgrid=False, autorange="reversed")
    body = fig.to_html(full_html=False, include_plotlyjs=False, config={"displaylogo": False})
    return (f"<h5>{esc(title)}</h5><figure>{body}<figcaption>Spearman correlation of reactivity over the "
            f"same random positions in every pair. Pearson is in the tooltip.</figcaption></figure>")


def specificity_section(genome, plan, samples):
    """Mean reactivity and bias at each base, for every pair and error type."""
    out = ""
    order = sorted(genome["reactivity"], key=lambda t: not t.startswith("modification"))
    for error_type in order:
        by_pair = genome["reactivity"][error_type]
        if not by_pair:
            continue
        # Current can shift either way, so its means do not add up to a total to share out.
        signed = error_type.startswith("current_error")
        fig = Figure(list(by_pair), 4, "", "Mean reactivity", height=210)
        rows, unclear = [], False
        for i, (pair, path) in enumerate(by_pair.items()):
            means, errors = {}, {}
            for base in "ACGT":
                x = samples.values(path, base)
                if x.size > 1:
                    means[base], errors[base] = x.mean(), x.std(ddof=1) / np.sqrt(x.size)
                    fig.fig.add_trace(go.Scatter(
                        x=[base], y=[means[base]], mode="markers", showlegend=False,
                        error_y=dict(type="data", array=[1.96 * errors[base]], color=MUTED, thickness=1.5, width=5),
                        marker=dict(size=11, color=BASE_COLOURS[base], line=dict(color="#ffffff", width=2)),
                        hovertemplate=f"{base}: %{{y:.4g}} &plusmn; {1.96 * errors[base]:.2g}<br>"
                                      f"{x.size:,} positions<extra></extra>"), **fig.place(i))
            fig.fig.add_hline(0, line=dict(color=MUTED, width=1.5, dash="6px,4px"), **fig.place(i))
            row = [pair] + [number(means.get(b)) for b in "ACGT"]
            if not signed:
                average = np.mean(list(means.values())) if len(means) == 4 else 0.0
                noise = np.sqrt(sum(e ** 2 for e in errors.values())) / 4
                clear = len(means) == 4 and average > 3 * noise
                unclear |= not clear
                row += [f"{means[b] / average:.2f}x" if clear else "–" for b in "ACGT"]
            rows.append(row)
        fig.fig.update_xaxes(categoryorder="array", categoryarray=list("ACGT"), range=[-0.5, 3.5])
        fig.fig.update_yaxes(rangemode="normal")
        fig.fig.update_layout(margin_t=30, height=fig.fig.layout.height - 34)     # no legend
        headers = ["Pair"] + [f"{b}, mean" for b in "ACGT"] + ([] if signed else [f"{b}, bias" for b in "ACGT"])
        out += (f"<h4>{title_of(error_type, plan['backends'])}</h4>"
                + fig.html(f"Mean treated − control ({unit_of(error_type)}) by the base on the strand that was "
                           f"read. Bars are 95% intervals that count positions as independent.")
                + table(headers, rows,
                        "Bias is not given for current, which can shift up or down." if signed else
                        "“–” means the pair has no clear reactivity over the four bases together, so a bias "
                        "would only describe noise." if unclear else ""))
    if not out:
        return ""
    return ("<p>Bias is a base's mean reactivity divided by the average of the four bases. 1x is no "
            "preference, 4x is a reagent that reacts with that base alone, and how common a base is in the genome "
            "does not matter. One modified base also shifts the signal of its neighbours, so the true "
            "preference may be sharper than these numbers.</p>" + out)


def calling_section(rows, plan):
    """Modified fraction of every sample, against the target."""
    target = float(plan["threshold"].lstrip("fpr"))
    kind = ("false-positive rate" if plan["threshold"].startswith("fpr") else "p-value cutoff")
    fig = Figure([f"{b}" for b in plan["backends"]], 1, "Fraction of reads called modified", "",
                 height=70 + 30 * len(rows))
    top = target
    for i, backend in enumerate(plan["backends"]):
        for name, colour in (("Control", CONTROL), ("Treated", TREATED)):
            shown = [row for row in rows if ("control" in row["role"]) == (name == "Control")]
            x = [value(row, f"mod_mean_{backend}") for row in shown]
            top = max([top] + [v for v in x if v is not None])
            fig.fig.add_trace(go.Scatter(
                x=x, y=[esc(row["sample"]) for row in shown], mode="markers", name=name,
                legendgroup=name, showlegend=name not in fig.named,
                marker=dict(size=11, color=colour, line=dict(color="#ffffff", width=2)),
                hovertemplate="%{y}: %{x:.2%}<extra>" + name + "</extra>"), **fig.place(i))
            fig.named.add(name)
        fig.fig.add_vline(target, line=dict(color=MUTED, width=1.5, dash="6px,4px"),
                          annotation=dict(text=f"Target {100 * target:.3g}%", font=dict(size=11, color=MUTED),
                                          xanchor="center", yanchor="bottom"),
                          annotation_position="top", **fig.place(i))
    fig.fig.update_xaxes(range=[0, 1.12 * top], tickformat=".0%")
    fig.fig.update_yaxes(automargin=True, showgrid=True, categoryorder="array", autorange="reversed",
                         categoryarray=[esc(row["sample"]) for row in rows])
    if len(plan["backends"]) == 1:
        fig.fig.layout.annotations[0].text = ""
    return fig.html(f"Mean over positions. A control should sit at the dashed line, the {kind} the "
                    f"threshold was set for. A treated sample should sit to its right.")


def annotation_section(genome, plan):
    out = ""
    for item in genome["annotation"]:
        error_type = item["error_type"]
        profiles = {}
        for pair, path in item["files"].items():
            groups = profiles[pair] = {}
            with gzip.open(path, "rt") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    group = groups.setdefault((row["Sample"], row["Strand"]), ([], [], [], []))
                    group[0].append(int(row["Distance"]))
                    group[1].append(float(row["Error"]))
                    group[2].append(float(row["Reactivity"]) if row["Reactivity"] else None)
                    group[3].append(int(row["N_features"]))
        if not any(profiles.values()):
            continue
        most = max(max(g[3]) for groups in profiles.values() for g in groups.values())
        title = title_of(error_type, plan["backends"])
        distance = "Distance from the feature (nt)"

        fig = Figure(list(profiles), 3, distance, "Reactivity")
        for i, groups in enumerate(profiles.values()):
            for strand, name in (("+", "Coding strand"), ("-", "Template strand")):
                if ("Treatment", strand) in groups:
                    x, _, y, _ = groups["Treatment", strand]
                    fig.line(i, x, y, name, STRAND_COLOURS[strand], "%{x} nt: %{y:.4g}")
            fig.fig.add_vline(0, line=dict(color=MUTED, width=1.5, dash="6px,4px"), **fig.place(i))
        fig.fig.update_yaxes(rangemode="normal")
        out += (f"<h4>{esc(item['feature'])}: {title}</h4>" + fig.html(
            f"Mean reactivity (treated − control, {unit_of(error_type)}) over up to {most:,} features. The coding strand is the feature's own strand. "
            f"The dashed line is the feature's first base."))

        both = Figure([f"{pair}: {name}" for pair in profiles for name in ("coding", "template")], 2,
                      distance, unit_of(error_type).capitalize(), height=200)
        for i, groups in enumerate(profiles.values()):
            for j, strand in enumerate("+-"):
                for sample, name, colour in (("Control", "Control", CONTROL),
                                             ("Treatment", "Treated", TREATED)):
                    if (sample, strand) in groups:
                        x, y, _, _ = groups[sample, strand]
                        both.line(2 * i + j, x, y, name, colour, "%{x} nt: %{y:.4g}")
        both.fig.update_yaxes(rangemode="normal")
        out += details(f"{item['feature']}: treated and control separately", both.html())
    return out


def natural_section(genome):
    out, rows, charts = "", [], []
    for sample, item in genome["natural"].items():
        with open(item["file"]) as fh:
            stats = json.load(fh)
        for code, s in sorted(stats.items(), key=lambda kv: item["codes"].get(kv[0], kv[0])):
            name = item["codes"].get(code, code)
            rows.append([sample, name, number(s["sites"]), f"{s['mean']:.2%}", number(s["half"]),
                         f"{s['half'] / s['sites']:.2%}"])
            charts.append((f"{sample}: {name}", s))
    if not rows:
        return ""
    fig = Figure([title for title, _ in charts], 3, "Fraction of reads modified", "Sites (log scale)")
    for i, (_, s) in enumerate(charts):
        fig.fig.add_trace(go.Bar(
            x=np.arange(20) / 20 + 0.025, y=[c or None for c in s["histogram"]], showlegend=False,
            marker=dict(color=CONTROL, line=dict(color="#ffffff", width=2)), width=0.05,
            hovertemplate="%{y:,} sites near %{x:.0%}<extra></extra>"), **fig.place(i))
    fig.fig.update_xaxes(range=[0, 1], tickformat=".0%")
    fig.fig.update_yaxes(type="log", dtick=1, rangemode="normal")
    return (table(["Control", "Modification", "Sites", "Mean rate", "Sites at 50% or more", "Share of sites"], rows)
            + fig.html("Sites by how often they are modified. A methylated motif shows as a separate peak on "
                       "the right; low rates everywhere are mostly calling errors."))


def variant_section(genome):
    rows = []
    for sample, path in genome["variants"].items():
        kinds = {"snv": 0, "ins": 0, "del": 0, "other": 0}
        high = 0
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                ref, alt, fraction = f[6], f[7], f[11]
                kind = ("other" if "," in alt else "snv" if len(ref) == len(alt) == 1 else
                        "ins" if len(alt) > len(ref) else "del" if len(alt) < len(ref) else "other")
                kinds[kind] += 1
                high += "," not in fraction and fraction != "." and float(fraction) >= 0.8
        rows.append([sample, number(sum(kinds.values()))] + [number(kinds[k]) for k in kinds] + [number(high)])
    if not rows:
        return ""
    return table(["Control", "Variants", "SNV", "Insertion", "Deletion", "Other", "In 80% of reads or more"], rows,
                 "Variants that passed clair3's filters. In a haploid sample, one that is real should be in "
                 "nearly every read.")


FILES = (
    ("mapping_stats_table.csv", "One row per BAM: reads, alignment, coverage, modification rate."),
    ("error/basecall_error/", "Chromosome, position (1-based), reference base, coverage, mean error "
     "probability from base qualities; then the 0.25, 0.75, 0.025 and 0.975 quantiles over reads."),
    ("error/dtw_error/", "The same columns for the deviation from the pore model, plus column 10, the mean "
     "squared deviation, which reactivity compares."),
    ("error/current_error/{backend}/", "The same ten columns for the current itself."),
    ("error/modification/{backend}/", "Chromosome, position, base, reads scored, fraction modified; then reads "
     "modified, mean z, mean |z|. A control is scored on the half of its reads not used for the model."),
    ("reactivity/", "Chromosome, position, base, treated − control. 999999 marks a position missing in the "
     "control and -999999 one missing in the treated sample. The .bigwig files leave those out."),
    ("annotation/", "Profiles around features. _average is the mean over features, _single_feature has one row "
     "per feature. Strand is relative to the feature: + coding, - template."),
    ("single_molecule/", "One row per read, feature and position. read_id links files of the same sample."),
    ("natural_modification/", "modkit bedMethyl (percent), and bigWigs (fraction 0-1) by modification and "
     "strand. Controls only."),
    ("variants/", "clair3's VCF with every call; the BED and bigBed have only calls that passed. Controls only."),
)


CSS = """
:root { color-scheme: light; }
body { margin: 0; background: #ffffff; color: #191919; line-height: 1.5;
       font-family: system-ui, -apple-system, "Segoe UI", sans-serif; font-size: 15px; }
main { max-width: 1120px; margin: 0 auto; padding: 32px 24px 80px; }
h1 { font-size: 28px; margin: 0; } h2 { font-size: 23px; margin: 56px 0 8px; }
h3 { font-size: 18px; margin: 40px 0 8px; padding-top: 16px; border-top: 1px solid #e6e6e6; }
h4 { font-size: 15px; margin: 28px 0 4px; } h5 { font-size: 14px; margin: 20px 0 4px; }
p.note, figcaption, .sub { color: #666666; font-size: 13px; }
p { max-width: 75ch; } figcaption { max-width: 85ch; }
nav { position: sticky; top: 0; z-index: 5; background: #ffffff; border-bottom: 1px solid #e6e6e6;
      padding: 8px 24px; font-size: 13px; overflow-x: auto; white-space: nowrap; }
nav a { color: #1b64be; text-decoration: none; margin-right: 18px; } nav a:hover { text-decoration: underline; }
figure { margin: 8px 0 16px; overflow-x: auto; }
.scroll { overflow-x: auto; margin: 8px 0; }
table { border-collapse: collapse; font-size: 13px; font-variant-numeric: tabular-nums; }
th, td { padding: 5px 14px 5px 0; text-align: right; border-bottom: 1px solid #e6e6e6; white-space: nowrap; }
th { color: #666666; font-weight: 600; vertical-align: bottom; } th:first-child, td:first-child { text-align: left; }
table.wrap td { text-align: left; white-space: normal; vertical-align: top; } table.wrap th { text-align: left; }
details { margin: 8px 0 16px; } summary { cursor: pointer; color: #1b64be; font-size: 13px; }
code { font-family: ui-monospace, Menlo, Consolas, monospace; font-size: 12.5px; }
ul.checks { list-style: none; padding: 0; margin: 12px 0; } ul.checks li { margin: 6px 0; padding-left: 84px; }
ul.checks span { display: inline-block; width: 78px; margin-left: -84px; margin-right: 6px; font-weight: 600; font-size: 13px; }
ul.checks .warn span { color: #8a5a00; } ul.checks .good span { color: #006c10; }
@media print { nav { display: none; } details { display: block; } }
"""


def wrapped_table(headers, rows):
    head = "".join(f"<th>{esc(h)}</th>" for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>" for row in rows)
    return f'<div class="scroll"><table class="wrap"><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def run_section(plan):
    pairs = [[esc(pair), esc(treated), esc(control), esc(g["name"])]
             for g in plan["genomes"] for pair, (treated, control) in g["pairs"].items()]
    out = wrapped_table(["Pair", "Treated", "Control", "Genome"], pairs)
    out += details("Settings", wrapped_table(
        ["Setting", "Value"], [[esc(k), esc(str(v))] for k, v in plan["settings"].items()]))
    if os.path.exists("manifest.txt"):          # written by 'nanoprint config'
        with open("manifest.txt") as fh:
            out += details("Code version, command and tools", f"<pre>{esc(fh.read())}</pre>")
    return out


def main():
    p = argparse.ArgumentParser(description="The run's HTML report",
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("-p", "--plan", required=True)
    p.add_argument("-o", "--output", required=True)
    args = p.parse_args()
    with open(args.plan) as fh:
        plan = json.load(fh)

    links, body = ['<a href="#run">Run</a>'], ""
    for g, genome in enumerate(plan["genomes"]):
        rows, samples = read_csv(genome["table"]), Samples()
        prefix = f"{genome['name']}: " if len(plan["genomes"]) > 1 else ""
        body += f"<h2>{esc(genome['name'])}</h2>" + check_section(genome, rows, plan)
        for key, title, content in (
                ("mapping", "Mapping and coverage", mapping_section(genome, rows, plan)),
                ("calling", "Did modification calling work?", calling_section(rows, plan)),
                ("bases", "Base specificity", specificity_section(genome, plan, samples)),
                ("reactivity", "Reactivity", reactivity_section(genome, plan, samples)),
                ("annotation", "Around features", annotation_section(genome, plan)),
                ("error", "Error, treated and control", error_section(genome, plan, samples)),
                ("natural", "Natural modification", natural_section(genome)),
                ("variants", "Variants", variant_section(genome))):
            if content:
                body += f'<h3 id="{key}{g}">{esc(title)}</h3>{content}'
                links.append(f'<a href="#{key}{g}">{esc(prefix + title)}</a>')
    links.append('<a href="#files">Files</a>')
    files = wrapped_table(["In results/{genome}/", "Content"],
                          [[f"<code>{esc(name)}</code>", esc(text)] for name, text in FILES])

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>NanoPrint report</title><style>{CSS}</style><script>{get_plotlyjs()}</script></head>
<body><nav>{"".join(links)}</nav><main>
<h1>NanoPrint report</h1><p class="sub">{datetime.now():%Y-%m-%d %H:%M} &middot; <code>{esc(os.getcwd())}</code></p>
<h3 id="run" style="border:0;padding:0;margin-top:24px">Run</h3>{run_section(plan)}
{body}
<h2 id="files">What each file is</h2>{files}
</main></body></html>
"""
    with open(args.output, "w") as out:
        out.write(page)
    print(f"Report: {args.output} ({os.path.getsize(args.output) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
