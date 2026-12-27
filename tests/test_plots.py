"""Figure plumbing for the research notebooks."""
import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pytest

import unwrap.plots as plots


def test_set_style_two_resolution_tiers():
    rc = plots.set_style("/tmp/figures_test/x", extra_rc={"font.size": 8})
    # inline embed vs written file: low vs publication
    assert rc["figure.dpi"] == plots.DEFAULT_DISPLAY_DPI == 100
    assert rc["savefig.dpi"] == plots.PUBLICATION_DPI == 300
    # vector PDFs stay crisp at any zoom
    assert rc["pdf.fonttype"] == 42
    plt.rcdefaults()


def test_save_figure_writes_vector_pdf(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0.0, 1.0], [0.0, 1.0])
    out = plots.save_figure(fig, str(tmp_path / "figures" / "study"), "f", pdf=True)
    assert len(out) == 1
    assert out[0].name == "f.pdf"
    assert out[0].exists() and out[0].stat().st_size > 200


def test_save_figure_pdfs_and_svg_together(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0.0, 1.0], [0.0, 1.0])
    out = plots.save_figure(fig, str(tmp_path / "figures" / "study"), "f",
                            pdf=True, svg=True)
    assert [p.name for p in out] == ["f.pdf", "f.svg"]
    assert all(p.exists() and p.stat().st_size > 200 for p in out)


def test_repo_rel_for_files_and_dirs():
    import os

    base = os.path.realpath("/tmp")
    d = os.path.join(base, "figures", "bats")
    os.makedirs(d, exist_ok=True)
    assert plots.repo_rel(d) == "figures/bats"
    f = os.path.join(d, "kappa_hat.pdf")
    assert plots.repo_rel(f) == "figures/bats/kappa_hat.pdf"


def test_save_by_path_routes_by_suffix(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    fig_dir = str(tmp_path / "figures" / "study")
    out_pdf = plots.save_by_path(fig, fig_dir, "figures/study/x.pdf")
    out_svg = plots.save_by_path(fig, fig_dir, "figures/study/y.svg")
    plt.close(fig)
    pdf = tmp_path / "figures" / "study" / "x.pdf"
    svg = tmp_path / "figures" / "study" / "y.svg"
    assert [str(p) for p in out_pdf] == [str(pdf)]
    assert [str(p) for p in out_svg] == [str(svg)]
    assert pdf.exists() and pdf.read_bytes()[:5] == b"%PDF-"
    assert svg.exists() and svg.read_text()[:5] == "<?xml"
    # nothing else in the study dir
    assert sorted(p.name for p in (tmp_path / "figures" / "study").iterdir()) == ["x.pdf", "y.svg"]


def test_wrap_into_window():
    import numpy as np
    out = plots.wrap_into([190.0, -190.0, 0.0, 180.0], lower=-180)
    assert np.allclose(out, [-170.0, 170.0, 0.0, -180.0])
    assert np.allclose(plots.wrap_into([300.0], lower=-90), [-60.0])


def test_plot_wrapped_band_draws_shifted_copies_without_jumps():
    import numpy as np
    fig, ax = plt.subplots()
    x = np.linspace(0, 1, 50)
    center = np.deg2rad(150 + 80 * x)        # runs from 150 to 230 degrees
    line, band = plots.plot_wrapped_band(ax, x, center, center - 0.2, center + 0.2,
                                         lower=-180, label="fit", band_label="90% HDI")
    assert ax.get_ylim() == (-180.0, 180.0)
    ys = [l.get_ydata() for l in ax.get_lines()]
    # two copies: the original (exits the top) and one shifted down a turn
    assert len(ys) == 2
    for y in ys:
        assert np.max(np.abs(np.diff(y))) < 5   # each copy is continuous
    labels = [h.get_label() for h in ax.get_legend_handles_labels()[0]]
    assert labels == ["90% HDI", "fit"] or sorted(labels) == ["90% HDI", "fit"]
    plt.close(fig)


def test_inline_figure_is_svg_for_ordinary_figures():
    pytest.importorskip("IPython")
    fig, ax = plt.subplots(figsize=(3, 2))
    ax.plot([0.0, 1.0], [0.0, 1.0])
    with plt.rc_context(plots.DEFAULT_RC):
        mime, data, metadata = plots.inline_figure(fig)
        again = plots.inline_figure(fig)[1]
    assert mime == "image/svg+xml" and data.lstrip().startswith("<?xml")
    assert metadata == {}
    # fixed id salt and no date: a rerun writes the same bytes
    assert data == again
    plt.close(fig)


def test_inline_figure_falls_back_to_sharp_raster():
    pytest.importorskip("IPython")
    fig, ax = plt.subplots(figsize=(3, 2), dpi=100)
    ax.plot([0.0, 1.0], [0.0, 1.0])
    # too large for an SVG: a 2x PNG shown at its 1x size
    mime, data, metadata = plots.inline_figure(fig, max_svg_bytes=10)
    assert mime == "image/png" and data[:4] == b"\x89PNG"
    width, height = plots._pixel_size(data)
    assert (metadata["width"], metadata["height"]) == (round(width / 2), round(height / 2))
    # a figure can ask for a JPEG (a map over an aerial photograph)
    fig.unwrap_raster = "jpeg"
    mime, data, metadata = plots.inline_figure(fig)
    assert mime == "image/jpeg" and data[:2] == b"\xff\xd8"
    plt.close(fig)


def test_vector_display_stores_each_figure_once():
    pytest.importorskip("IPython")
    from IPython.core.formatters import DisplayFormatter

    class Shell:
        display_formatter = DisplayFormatter()

    shell = Shell()
    shell.display_formatter.active_types = list(shell.display_formatter.formatters)
    import IPython

    original = IPython.get_ipython
    IPython.get_ipython = lambda: shell
    try:
        assert plots.use_vector_display()
    finally:
        IPython.get_ipython = original
    fig, ax = plt.subplots(figsize=(3, 2))
    ax.plot([0.0, 1.0], [0.0, 1.0])
    data, _ = shell.display_formatter.format(fig)
    assert set(data) == {"text/plain", "image/svg+xml"}
    fig.unwrap_raster = True
    data, metadata = shell.display_formatter.format(fig)
    assert set(data) == {"text/plain", "image/png"}
    assert "width" in metadata["image/png"]
    plt.close(fig)


def test_study_style_and_save(tmp_path, capsys):
    out = tmp_path / "figures" / "study"
    set_style, save = plots.study_style(out, {"font.size": 5})
    with mpl.rc_context():
        set_style()
        assert mpl.rcParams["font.size"] == 5
    fig = plt.figure(figsize=(1, 1))
    save(fig, False, "figures/study/a.pdf")
    assert not (out / "a.pdf").exists()
    save(fig, True, "figures/study/a.pdf")
    save(fig, True, "figures/study/b.svg", transparent=True)
    plt.close(fig)
    assert sorted(p.name for p in out.iterdir()) == ["a.pdf", "b.svg"]


def test_bare_polar_and_despine():
    fig = plt.figure(figsize=(2, 1))
    ax = fig.add_subplot(121, projection="polar")
    plots.bare_polar(ax, rings=[(1.0, "0.75", 0.8), (2.0, "0.85", 0.8)], ray=(1.0, 2.0, "0.8", 0.9))
    assert not ax.spines["polar"].get_visible()
    assert len(ax.get_xticks()) == len(ax.get_yticks()) == 0
    assert [p.get_radius() for p in ax.patches[-2:]] == [1.0, 2.0]
    (ray,) = ax.lines
    assert list(ray.get_ydata()) == [1.0, 2.0] and ray.get_zorder() == 0
    ax = fig.add_subplot(122)
    plots.despine(ax)
    assert [s for s in ax.spines if ax.spines[s].get_visible()] == ["left", "bottom"]
    plt.close(fig)


def test_ring_plot():
    ax = plots.ring_axes()
    assert ax.get_theta_direction() == -1 and ax.get_theta_offset() == pytest.approx(np.pi / 2)
    theta = np.linspace(-np.pi, np.pi, 90, endpoint=False)
    density = np.exp(np.cos(theta)) / 8
    line = plots.ring_density(ax, theta, density, density / 2, density * 2, scale=0.5, label="a")
    angle, radius = line.get_data()
    # the circle closes, and the radius is one plus the scaled density
    assert angle[-1] - angle[0] == pytest.approx(2 * np.pi) and radius[0] == radius[-1]
    np.testing.assert_allclose(radius[:-1], 1 + 0.5 * density)
    closed = plots.ring_density(ax, angle, np.append(density, density[0]), fill=False)
    assert closed.get_xdata().size == angle.size

    dots = plots.ring_points(ax, [[0.1, 0.2], [0.3, 4.0]])
    np.testing.assert_allclose(dots.get_offsets(), [[a, 2.0] for a in (0.1, 0.2, 0.3, 4.0)])
    n = len(ax.lines)
    plots.ring_interval(ax, 3.0, -3.0, radius=1.8)       # across the seam, the short way
    arc = ax.lines[n].get_xdata()
    assert arc[0] == 3.0 and arc[-1] == pytest.approx(2 * np.pi - 3.0) and len(ax.lines) == n + 3
    ax.figure.canvas.draw()
    plt.close(ax.figure)


def test_ring_axes_on_a_given_axis():
    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    assert plots.ring_axes(ax, zero="E", clockwise=False, labels=None, cross_color="0.9") is ax
    assert ax.get_theta_direction() == 1 and ax.get_theta_offset() == 0 and not ax.texts
    plt.close(fig)


def test_ring_plot_uses_the_rings_of_its_axis():
    ax = plots.ring_axes(base=0.5, rim=3.0)
    theta = np.linspace(-np.pi, np.pi, 90)
    line = plots.ring_density(ax, theta, np.zeros(90))
    assert np.allclose(line.get_ydata(), 0.5)
    assert plots.ring_points(ax, [0.1]).get_offsets()[0, 1] == 3.0
    before = ax.get_ylim()[1]
    plots.ring_density(ax, theta, np.full(90, 2.0))
    assert ax.get_ylim()[1] == before                 # it fits
    plots.ring_density(ax, theta, np.full(90, 9.0))
    assert ax.get_ylim()[1] > 9.5                     # a tall density is not cut off
    plt.close("all")


def test_page_places_axes_and_text_in_points_from_the_top_left():
    page = plots.Page(200, 100, left=100, top=50)
    assert page.fig.get_size_inches() == pytest.approx((200 / 72, 100 / 72))
    assert page.point(100, 50) == (0, 1) and page.point(300, 150) == (1, 0)
    # the top left quarter of the window
    ax = page.axes(100, 50, 100, 50, projection="polar")
    assert ax.get_position(original=True).bounds == pytest.approx((0, 0.5, 0.5, 0.5)) and ax.name == "polar"
    assert page.text(200, 100, "a").get_position() == pytest.approx((0.5, 0.5))
    assert page.text(200, 100, "a", va="top").get_va() == "top"
    canvas = page.canvas(zorder=3)
    corner = canvas.transData.transform((300, 50))
    assert corner == pytest.approx(page.fig.transFigure.transform((1, 1)))
    plt.close(page.fig)


def test_page_uses_a_given_figure_without_pyplot():
    from matplotlib.figure import Figure

    before = plt.get_fignums()
    fig = Figure(figsize=(200 / 72, 100 / 72))
    page = plots.Page(200, 100, fig=fig)
    ax = page.axes(0, 0, 10, 10)
    ax.set_position(page.bounds(100, 50, 100, 50))
    assert page.fig is fig and plt.get_fignums() == before
    assert ax.get_position(original=True).bounds == pytest.approx((0.5, 0, 0.5, 0.5))


@pytest.mark.parametrize("vertical", [False, True])
def test_plot_interval_allows_an_estimate_outside_its_interval(vertical):
    _, ax = plt.subplots()
    marker = plots.plot_interval(ax, 2, 5.0, 1.0, 4.0, vertical=vertical, color="k", capsize=3,
                                 mfc="white", clip_on=False)
    point, ends = [2, 5.0], [[2, 1.0], [2, 4.0]]
    if not vertical:
        point, ends = point[::-1], [end[::-1] for end in ends]
    np.testing.assert_allclose(marker.get_xydata(), [point])
    assert marker.get_markerfacecolor() == "white"
    (bar,) = ax.collections
    np.testing.assert_allclose(bar.get_segments()[0], ends)
    caps = [line for line in ax.lines if line is not marker]
    assert len(caps) == 2 and not any(artist.get_clip_on() for artist in (bar, marker, *caps))
    assert marker.get_zorder() > bar.get_zorder()
    plt.close(ax.figure)
