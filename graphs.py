"""Prism-style histograms and box plots for peptide_calc results.

Pure matplotlib (no window code), so it can be tested on its own. The app's Graph tab builds a
GraphSettings from its controls and calls make_graph(rows, settings), which returns a Figure.
"""
import logging
import math
from dataclasses import dataclass, replace

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # quiet "font not found" notes

NUMERIC_FIELDS = ["length", "mono_mass", "charge_pH7", "gravy", "pI", "psm_count", "best_score",
                  "reported_mass", "mass_diff"]

LABELS = {
    "length": "Length (residues)", "mono_mass": "Monoisotopic mass (Da)", "charge_pH7": "Net charge at pH 7",
    "gravy": "GRAVY hydrophobicity", "pI": "Isoelectric point (pI)", "psm_count": "PSM count",
    "best_score": "PEAKS score (-10lgP)", "reported_mass": "Reported mass (Da)", "mass_diff": "Mass difference (Da)",
}

PALETTES = {
    "Prism": ["#3B6FB6", "#D9534F", "#4FA46B", "#F0A030", "#8E5BB5", "#2FB4C4", "#8C6D46", "#777777"],
    "Colorblind-safe": ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#F0E442", "#000000"],
    "Grayscale": ["#444444", "#999999", "#CCCCCC", "#222222", "#777777", "#BBBBBB", "#DDDDDD", "#666666"],
}

MAX_GROUPS = 12
WHISKERS = {"tukey": ("Tukey (1.5 x IQR)", 1.5), "minmax": ("Min to max", (0, 100)), "p10_90": ("10th to 90th percentile", (10, 90))}


@dataclass
class GraphSettings:
    kind: str = "histogram"            # "histogram" or "box"
    value: str = "length"              # column to plot
    group: str = ""                    # column to split by ("" = one group)
    title: str = ""
    xlabel: str = ""                   # "" = automatic
    ylabel: str = ""
    bins: int = None                   # blank = automatic (one bar per whole number, else 15 bins)
    bin_width: float = None            # overrides bins when set
    y_mode: str = "count"              # histogram: "count" or "percent" (of each group)
    whiskers: str = "tukey"            # box plot: "tukey", "minmax" or "p10_90"
    show_points: bool = True           # box plot: individual points over the boxes
    show_mean: bool = False            # box plot: "+" at the mean
    log_x: bool = False
    log_y: bool = False
    xmin: float = None
    xmax: float = None
    ymin: float = None
    ymax: float = None
    style: str = "prism"               # "prism" (open axes, outward ticks) or "default"
    palette: str = "Prism"
    alpha: float = 0.8                 # fill opacity
    grid: bool = False
    font_family: str = "Arial"
    font_size: float = 12
    line_width: float = 1.5
    point_size: float = 14
    width: float = 5.0                 # figure size in inches
    height: float = 4.0


def pretty(name: str) -> str:
    """Readable axis text for a column name: charge_states -> Charge states."""
    return LABELS.get(name) or name.replace("_", " ").strip().capitalize()


# ---------- what can be plotted ----------
def _number(v):
    if v is None or v == "":
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def numeric_columns(rows):
    """Plottable columns present in these rows, in a sensible order."""
    return [c for c in NUMERIC_FIELDS if any(_number(r.get(c)) is not None for r in rows)]


def group_columns(rows):
    """Columns that make sense to split by: a few distinct values (2 to MAX_GROUPS)."""
    skip = set(NUMERIC_FIELDS) | {"sequence"}
    cols = []
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    for c in keys:
        if c in skip:
            continue
        distinct = {str(r.get(c, "")) for r in rows}
        if 2 <= len(distinct) <= MAX_GROUPS:
            cols.append(c)
    return cols


def collect(rows, s: GraphSettings):
    """{group label: [values]} for the chosen column, dropping missing values."""
    if s.value not in NUMERIC_FIELDS or not any(_number(r.get(s.value)) is not None for r in rows):
        raise ValueError(f"There are no numbers to plot for '{s.value}' in these results.")
    groups = {}
    for r in rows:
        v = _number(r.get(s.value))
        if v is None:
            continue
        label = str(r.get(s.group, "")).strip() if s.group else ""
        if s.group and label == "":
            label = "(blank)"
        groups.setdefault(label, []).append(v)
    if len(groups) > MAX_GROUPS:
        raise ValueError(f"'{s.group}' has {len(groups)} different values; choose a column with at most {MAX_GROUPS}.")
    ordered = sorted(groups, key=lambda k: (k == "(blank)", k))
    return {k: groups[k] for k in ordered}


def validate(s: GraphSettings):
    if s.kind not in ("histogram", "box"):
        raise ValueError(f"Unknown graph type '{s.kind}'.")
    if s.palette not in PALETTES:
        raise ValueError(f"Unknown palette '{s.palette}'.")
    if s.whiskers not in WHISKERS:
        raise ValueError(f"Unknown whisker setting '{s.whiskers}'.")
    if s.bins is not None and s.bins < 1:
        raise ValueError("Number of bins must be at least 1.")
    if s.bin_width is not None and s.bin_width <= 0:
        raise ValueError("Bin width must be greater than 0.")
    if not 0 < s.alpha <= 1:
        raise ValueError("Opacity must be between 0 and 1.")
    if s.width <= 0 or s.height <= 0 or s.font_size <= 0 or s.line_width <= 0:
        raise ValueError("Figure size, font size and line width must be greater than 0.")
    for lo, hi, name in ((s.xmin, s.xmax, "X"), (s.ymin, s.ymax, "Y")):
        if lo is not None and hi is not None and lo >= hi:
            raise ValueError(f"{name} axis minimum must be less than the maximum.")


# ---------- drawing ----------
def _rc(s: GraphSettings):
    rc = {"font.family": [s.font_family, "DejaVu Sans"], "font.size": s.font_size,
          "axes.titlesize": s.font_size + 2, "axes.labelsize": s.font_size,
          "xtick.labelsize": s.font_size - 1, "ytick.labelsize": s.font_size - 1,
          "axes.linewidth": s.line_width, "figure.facecolor": "white", "axes.facecolor": "white",
          "svg.fonttype": "none", "pdf.fonttype": 42}
    if s.style == "prism":
        rc.update({"xtick.direction": "out", "ytick.direction": "out",
                   "xtick.major.size": 5, "ytick.major.size": 5,
                   "xtick.major.width": s.line_width, "ytick.major.width": s.line_width})
    return rc


def _bin_edges(groups, s: GraphSettings):
    import numpy as np
    allv = [v for vals in groups.values() for v in vals]
    lo, hi = min(allv), max(allv)
    if lo == hi:
        return np.array([lo - 0.5, lo + 0.5])
    if s.bin_width:
        start = math.floor(lo / s.bin_width) * s.bin_width
        n = max(1, int(math.ceil(round((hi - start) / s.bin_width, 9))))     # last bin is closed on the right
        return start + s.bin_width * np.arange(n + 1)
    if s.bins:                                                            # an explicit bin count always wins
        return np.linspace(lo, hi, s.bins + 1)
    if all(float(v).is_integer() for v in allv) and (hi - lo) <= 60:      # e.g. peptide length: one bar per value
        return np.arange(lo - 0.5, hi + 1.5)
    return np.linspace(lo, hi, 16)


def _histogram(ax, groups, s, colors):
    import numpy as np
    edges = _bin_edges(groups, s)
    multi = len(groups) > 1
    for i, (name, vals) in enumerate(groups.items()):
        weights = np.full(len(vals), 100.0 / len(vals)) if s.y_mode == "percent" else None
        color = colors[i % len(colors)]
        ax.hist(vals, bins=edges, weights=weights, color=color, alpha=s.alpha,
                edgecolor="black" if not multi else color, linewidth=s.line_width * 0.6,
                histtype="stepfilled" if multi else "bar", label=name)
        if multi:   # solid outline over the translucent fill
            ax.hist(vals, bins=edges, weights=weights, histtype="step", color=color, linewidth=s.line_width)
    ax.set_ylabel(s.ylabel or ("Percent of peptides (%)" if s.y_mode == "percent" else "Number of peptides"))
    ax.set_xlabel(s.xlabel or pretty(s.value))
    if multi:
        ax.legend(frameon=False, title=pretty(s.group), fontsize=s.font_size - 1, loc="best")
    if s.log_x:
        if min(v for vals in groups.values() for v in vals) <= 0:
            raise ValueError("A log X axis needs all values to be greater than 0.")
        ax.set_xscale("log")
    if s.log_y:
        ax.set_yscale("log")


def _box(ax, groups, s, colors):
    import random
    names = list(groups)
    data = [groups[n] for n in names]
    pos = list(range(1, len(names) + 1))
    whis = WHISKERS[s.whiskers][1]
    bp = ax.boxplot(data, positions=pos, widths=0.55, whis=whis, patch_artist=True,
                    showfliers=(s.whiskers == "tukey" and not s.show_points),
                    flierprops={"marker": "o", "markersize": 3, "markerfacecolor": "none"},
                    medianprops={"color": "black", "linewidth": s.line_width},
                    boxprops={"linewidth": s.line_width}, whiskerprops={"linewidth": s.line_width},
                    capprops={"linewidth": s.line_width})
    for i, patch in enumerate(bp["boxes"]):
        patch.set_facecolor(colors[i % len(colors)])
        patch.set_alpha(s.alpha)
        patch.set_edgecolor("black")
    rng = random.Random(0)      # fixed seed: the jitter is the same every time the graph is drawn
    if s.show_points:
        for p, vals in zip(pos, data):
            ax.scatter([p + rng.uniform(-0.17, 0.17) for _ in vals], vals, s=s.point_size, color="black",
                       alpha=0.55, linewidths=0, zorder=3)
    if s.show_mean:
        for p, vals in zip(pos, data):
            ax.scatter([p], [sum(vals) / len(vals)], marker="+", s=s.point_size * 6, color="black",
                       linewidths=s.line_width, zorder=4)
    ax.set_xticks(pos)
    ax.set_xticklabels([f"{n}\n(n={len(v)})" if n else f"(n={len(v)})" for n, v in zip(names, data)])
    ax.set_xlim(0.4, len(names) + 0.6)
    ax.set_ylabel(s.ylabel or pretty(s.value))
    ax.set_xlabel(s.xlabel or (pretty(s.group) if s.group else ""))
    if s.log_y:
        if min(v for vals in data for v in vals) <= 0:
            raise ValueError("A log Y axis needs all values to be greater than 0.")
        ax.set_yscale("log")


def make_graph(rows, s: GraphSettings = None):
    """Draw a histogram or box plot of the chosen column and return a matplotlib Figure."""
    import matplotlib
    from matplotlib.figure import Figure

    s = s or GraphSettings()
    validate(s)
    groups = collect(rows, s)
    colors = PALETTES[s.palette]
    with matplotlib.rc_context(_rc(s)):
        fig = Figure(figsize=(s.width, s.height))
        ax = fig.add_subplot(111)
        (_histogram if s.kind == "histogram" else _box)(ax, groups, s, colors)
        if s.title:
            ax.set_title(s.title)
        if s.style == "prism":
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
        if s.grid:
            ax.grid(True, color="#DDDDDD", linewidth=0.8)
        else:
            ax.grid(False)
        ax.set_axisbelow(True)
        if s.kind == "histogram":
            ax.set_xlim(left=s.xmin, right=s.xmax)
        ax.set_ylim(bottom=s.ymin, top=s.ymax)
        if s.kind == "histogram" and s.ymin is None and not s.log_y:
            ax.set_ylim(bottom=0)
        try:
            fig.tight_layout()
        except Exception:
            pass
    return fig


def save_graph(fig, path, dpi=300):
    """Save as PNG, SVG, PDF or TIFF (chosen by the file extension)."""
    ext = path.rsplit(".", 1)[-1].lower() if "." in path else ""
    if ext not in ("png", "svg", "pdf", "tif", "tiff", "jpg", "jpeg"):
        raise ValueError("Use a .png, .svg, .pdf, .tif or .jpg file name.")
    import matplotlib
    # Text stays editable text in SVG/PDF (so it can be restyled in Illustrator/Inkscape), and the
    # file has exactly the width x height the settings ask for (no automatic cropping).
    with matplotlib.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42}):
        fig.savefig(path, dpi=dpi)


def with_changes(s: GraphSettings, **kw) -> GraphSettings:
    return replace(s, **kw)
