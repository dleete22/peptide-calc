"""Tests for graphs.py (Prism-style histogram and box plot). Run through test_peptide_calc.py or alone."""
import os, struct, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import graphs as gr


class Skip(Exception):
    pass


def need_matplotlib():
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        raise Skip("matplotlib not installed")


def rows_of(lengths, **extra):
    return [dict(length=n, mono_mass=100.0 * n, gravy=0.1 * n, pI=5.0, **{k: v[i] for k, v in extra.items()})
            for i, n in enumerate(lengths)]


def ax_of(fig):
    return fig.axes[0]


def bar_heights(fig):
    return [p.get_height() for p in ax_of(fig).patches]


def png_size(path):
    with open(path, "rb") as fh:
        head = fh.read(24)
    assert head[:8] == b"\x89PNG\r\n\x1a\n"
    return struct.unpack(">II", head[16:24])


# ---------- what can be plotted ----------
def test_column_discovery():
    rows = rows_of([8, 9, 10], best_score=[10, "", 30], ct_antigen_match=["yes", "no", "no"], proteins=["a", "b", "c"])
    assert gr.numeric_columns(rows) == ["length", "mono_mass", "gravy", "pI", "best_score"]
    assert "ct_antigen_match" in gr.group_columns(rows)
    assert "sequence" not in gr.group_columns(rows) and "length" not in gr.group_columns(rows)
    assert "pI" in gr.numeric_columns(rows)          # constant columns are still plottable, just boring

def test_missing_values_dropped_and_blank_group_labelled():
    need_matplotlib()
    rows = rows_of([8, 9, 10, 11], best_score=[10, "", 30, None], tag=["a", "a", "", "b"])
    groups = gr.collect(rows, gr.GraphSettings(value="best_score", group="tag"))
    assert groups == {"a": [10.0], "(blank)": [30.0]}        # "" and None scores dropped; blank group named last

# ---------- histogram ----------
def test_histogram_counts_and_percent():
    need_matplotlib()
    rows = rows_of([8, 9, 9, 10])
    assert bar_heights(gr.make_graph(rows, gr.GraphSettings(value="length"))) == [1, 2, 1]      # one bar per integer length
    pct = bar_heights(gr.make_graph(rows, gr.GraphSettings(value="length", y_mode="percent")))
    assert pct == [25.0, 50.0, 25.0]

def test_explicit_bins_apply_to_whole_number_data():
    rows = [{"length": n} for n in range(8, 20) for _ in range(3)]
    auto = bar_heights(gr.make_graph(rows, gr.GraphSettings(value="length")))
    four = bar_heights(gr.make_graph(rows, gr.GraphSettings(value="length", bins=4)))
    assert len(auto) == 12 and len(four) == 4 and sum(four) == 36

def test_histogram_bin_width_and_bins():
    need_matplotlib()
    rows = rows_of(range(1, 11))
    h = bar_heights(gr.make_graph(rows, gr.GraphSettings(value="mono_mass", bin_width=500)))
    assert h == [4, 6]                                        # 100-400 | 500-1000: the maximum joins the last bin
    h = bar_heights(gr.make_graph(rows, gr.GraphSettings(value="mono_mass", bins=4)))
    assert sum(h) == 10 and len(h) == 4

def test_histogram_groups_overlay_with_legend():
    need_matplotlib()
    rows = rows_of([8, 9, 9, 10], g=["a", "b", "a", "b"])
    fig = gr.make_graph(rows, gr.GraphSettings(value="length", group="g"))
    legend = ax_of(fig).get_legend()
    assert legend is not None and [t.get_text() for t in legend.get_texts()] == ["a", "b"]

def test_histogram_single_value_does_not_crash():
    need_matplotlib()
    fig = gr.make_graph(rows_of([9, 9, 9]), gr.GraphSettings(value="length"))
    assert bar_heights(fig) == [3]

# ---------- box plot ----------
def lines_ydata(fig):
    return [tuple(l.get_ydata()) for l in ax_of(fig).lines]

def test_box_median_and_whisker_modes():
    need_matplotlib()
    rows = rows_of([1, 2, 3, 4, 5, 100])
    s = gr.GraphSettings(kind="box", value="length", show_points=False, whiskers="minmax")
    ys = [y for pair in lines_ydata(gr.make_graph(rows, s)) for y in pair]
    assert max(ys) == 100 and min(ys) == 1                    # whiskers reach the extremes
    tukey = gr.make_graph(rows, gr.GraphSettings(kind="box", value="length", show_points=False, whiskers="tukey"))
    whisker_tops = [max(pair) for pair in lines_ydata(tukey) if len(set(pair)) > 1]
    assert 100 not in whisker_tops                            # 100 is an outlier, drawn as a flier not a whisker
    assert any(pair == (3.5, 3.5) for pair in lines_ydata(tukey))        # median of 1..5,100 is 3.5

def test_box_points_mean_and_group_labels():
    need_matplotlib()
    rows = rows_of([8, 9, 10, 11], g=["no", "no", "yes", "yes"])
    fig = gr.make_graph(rows, gr.GraphSettings(kind="box", value="length", group="g", show_points=True, show_mean=True))
    ax = ax_of(fig)
    assert [t.get_text() for t in ax.get_xticklabels()] == ["no\n(n=2)", "yes\n(n=2)"]
    assert len(ax.patches) == 2                               # two boxes
    sizes = sorted(len(c.get_offsets()) for c in ax.collections)
    assert sizes == [1, 1, 2, 2]                              # per group: 2 points, plus 1 mean marker
    off = gr.make_graph(rows, gr.GraphSettings(kind="box", value="length", group="g", show_points=False))
    assert len(ax_of(off).collections) == 0

def test_box_jitter_is_reproducible():
    need_matplotlib()
    rows = rows_of(range(5, 25))
    a = [c.get_offsets().tolist() for c in ax_of(gr.make_graph(rows, gr.GraphSettings(kind="box", value="length"))).collections]
    b = [c.get_offsets().tolist() for c in ax_of(gr.make_graph(rows, gr.GraphSettings(kind="box", value="length"))).collections]
    assert a == b

# ---------- appearance, labels, axes ----------
def test_prism_vs_default_style():
    need_matplotlib()
    rows = rows_of([8, 9, 10])
    p = ax_of(gr.make_graph(rows, gr.GraphSettings(style="prism")))
    d = ax_of(gr.make_graph(rows, gr.GraphSettings(style="default")))
    assert not p.spines["top"].get_visible() and not p.spines["right"].get_visible()
    assert d.spines["top"].get_visible() and d.spines["right"].get_visible()
    assert p.spines["left"].get_linewidth() == 1.5
    assert not any(l.get_visible() for l in p.xaxis.get_gridlines()) and p.xaxis.get_gridlines()
    g = ax_of(gr.make_graph(rows, gr.GraphSettings(grid=True)))
    assert any(l.get_visible() for l in g.yaxis.get_gridlines())

def test_labels_automatic_and_custom():
    need_matplotlib()
    rows = rows_of([8, 9, 10], charge_states=["2", "3", "2"])
    ax = ax_of(gr.make_graph(rows, gr.GraphSettings(value="mono_mass")))
    assert ax.get_xlabel() == "Monoisotopic mass (Da)" and ax.get_ylabel() == "Number of peptides"
    assert ax_of(gr.make_graph(rows, gr.GraphSettings(y_mode="percent"))).get_ylabel() == "Percent of peptides (%)"
    box = ax_of(gr.make_graph(rows, gr.GraphSettings(kind="box", value="gravy", group="charge_states")))
    assert box.get_xlabel() == "Charge states" and box.get_ylabel() == "GRAVY hydrophobicity"
    ax = ax_of(gr.make_graph(rows, gr.GraphSettings(title="My title", xlabel="X!", ylabel="Y!")))
    assert (ax.get_title(), ax.get_xlabel(), ax.get_ylabel()) == ("My title", "X!", "Y!")

def test_axis_limits_and_log_scales():
    need_matplotlib()
    rows = rows_of([8, 9, 10, 11])
    ax = ax_of(gr.make_graph(rows, gr.GraphSettings(xmin=5, xmax=15, ymin=0, ymax=10)))
    assert ax.get_xlim() == (5, 15) and ax.get_ylim() == (0, 10)
    assert ax_of(gr.make_graph(rows, gr.GraphSettings(value="mono_mass", log_x=True, log_y=True))).get_xscale() == "log"
    assert ax_of(gr.make_graph(rows, gr.GraphSettings(kind="box", value="mono_mass", log_y=True))).get_yscale() == "log"
    neg = rows_of([8, 9]) ; neg[0]["gravy"] = -1.0
    for kind in ("histogram", "box"):
        try:
            gr.make_graph(neg, gr.GraphSettings(kind=kind, value="gravy", log_x=True, log_y=True))
        except ValueError as e:
            assert "greater than 0" in str(e)
        else:
            raise AssertionError("log of negative values accepted")

def test_palettes_and_opacity():
    need_matplotlib()
    rows = rows_of([8, 9, 9, 10], g=["a", "b", "a", "b"])
    for name in gr.PALETTES:
        fig = gr.make_graph(rows, gr.GraphSettings(kind="box", value="length", group="g", palette=name, alpha=0.5))
        patches = ax_of(fig).patches
        assert len(patches) == 2 and all(abs(p.get_alpha() - 0.5) < 1e-9 for p in patches)
    f0 = gr.make_graph(rows, gr.GraphSettings(kind="box", value="length", group="g", palette="Colorblind-safe"))
    colors = [p.get_facecolor()[:3] for p in ax_of(f0).patches]
    assert colors[0] != colors[1]

def test_figure_size_and_fonts():
    need_matplotlib()
    fig = gr.make_graph(rows_of([8, 9]), gr.GraphSettings(width=6, height=3, font_size=16, title="T"))
    assert tuple(fig.get_size_inches()) == (6.0, 3.0)
    assert ax_of(fig).title.get_fontsize() == 18 and ax_of(fig).xaxis.label.get_fontsize() == 16

# ---------- validation ----------
def test_validation_messages():
    need_matplotlib()
    rows = rows_of([8, 9, 10])
    bad = [(dict(bins=0), "bins"), (dict(bin_width=-1), "Bin width"), (dict(alpha=2), "Opacity"),
           (dict(palette="nope"), "palette"), (dict(kind="pie"), "graph type"), (dict(whiskers="x"), "whisker"),
           (dict(xmin=5, xmax=1), "X axis"), (dict(ymin=3, ymax=3), "Y axis"), (dict(width=0), "greater than 0"),
           (dict(value="best_score"), "no numbers")]
    for kw, word in bad:
        try:
            gr.make_graph(rows, gr.GraphSettings(**kw))
        except ValueError as e:
            assert word.lower() in str(e).lower(), (kw, str(e))
        else:
            raise AssertionError(f"accepted {kw}")
    many = [dict(length=8, mono_mass=1.0, tag=str(i)) for i in range(20)]
    try:
        gr.make_graph(many, gr.GraphSettings(group="tag"))
    except ValueError as e:
        assert "at most" in str(e)
    else:
        raise AssertionError("20 groups accepted")

# ---------- export ----------
def test_export_formats_size_and_editable_text():
    need_matplotlib()
    d = tempfile.mkdtemp()
    fig = gr.make_graph(rows_of([8, 9, 10]), gr.GraphSettings(width=6, height=3, title="Hello", font_size=14))
    png = os.path.join(d, "g.png")
    gr.save_graph(fig, png, dpi=100)
    assert png_size(png) == (600, 300)                        # exactly width x height x dpi: no cropping
    gr.save_graph(fig, png, dpi=200)
    assert png_size(png) == (1200, 600)
    svg = os.path.join(d, "g.svg"); pdf = os.path.join(d, "g.pdf")
    gr.save_graph(fig, svg); gr.save_graph(fig, pdf)
    text = open(svg).read()
    assert "<text" in text and "Hello" in text                # text stays editable text, not outlines
    assert open(pdf, "rb").read(4) == b"%PDF"
    try:
        gr.save_graph(fig, os.path.join(d, "g.bmp"))
    except ValueError as e:
        assert ".png" in str(e)
    else:
        raise AssertionError("unsupported extension accepted")


if __name__ == "__main__":
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            try:
                fn(); print("PASS", name)
            except Skip as e:
                print("SKIP", name, "->", e)
            except Exception as e:
                fails += 1; print("FAIL", name, "->", type(e).__name__, e)
    sys.exit(1 if fails else 0)
