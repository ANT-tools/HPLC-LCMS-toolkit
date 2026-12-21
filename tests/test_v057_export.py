"""Regression checks for PNG/SVG Qt display export and publication styling."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from lcms_toolkit.plotting.qt_export import (display_export_dimensions, normalized_save_path, default_export_backend)
from lcms_toolkit.plotting.mpl_renderer import apply_publication_axes, publication_font_size
from lcms_toolkit.plotting.settings import PlotSettings


def test_current_display_png_dimensions_scale_to_publication_resolution():
    assert display_export_dimensions(900, 600, 9, 300) == (2700, 1800)
    assert display_export_dimensions(600, 900, 6, 300) == (1800, 2700)
    assert display_export_dimensions(100, 100, 9, 300) == (2700, 2700)
    assert display_export_dimensions(700, 350, 9, 600) == (5400, 2700)


def test_export_dimensions_avoid_unsafe_allocations_and_invalid_ranges():
    w, h = display_export_dimensions(9000, 900, 40, 2400)
    assert w <= 14000 and h <= 14000 and w * h <= 55_000_000
    with pytest.raises(ValueError, match="zero size"):
        display_export_dimensions(0, 500)
    with pytest.raises(ValueError, match="DPI"):
        display_export_dimensions(900, 600, 9, 0)
    with pytest.raises(ValueError, match="inches"):
        display_export_dimensions(900, 600, float('nan'), 300)


def test_publication_styles_not_undone_by_default_toolkit_settings(tmp_path):
    # Mimics settings established by an actual Matplotlib/SciencePlots style.
    with plt.rc_context({"axes.grid": True, "axes.linewidth": 2.5,
                         "font.size": 16, "axes.facecolor": "#eeeeee"}):
        fig, ax = plt.subplots()
        apply_publication_axes(ax, PlotSettings(), style_enabled=True)
        assert ax.spines['bottom'].get_linewidth() == 2.5
        assert ax.xaxis.get_gridlines()[0].get_visible()
        assert publication_font_size(PlotSettings(), 'font_size', True) is None
        assert matplotlib.colors.to_hex(ax.get_facecolor()) == '#eeeeee'
        fig.savefig(tmp_path / 'styled.svg')
        plt.close(fig)
    assert (tmp_path / 'styled.svg').stat().st_size > 400


def test_custom_axis_and_grid_overrides_win_over_science_style():
    ps = PlotSettings(show_grid=True, x_tick_mode='Integers',
                      x_limits=(2.8, 5.2), spine_width=2.0, font_size=15)
    with plt.rc_context({"axes.grid": False, "axes.linewidth": 3.0}):
        fig, ax = plt.subplots()
        ax.plot([2.8, 3.5, 5.2], [0, 1, 2])
        apply_publication_axes(ax, ps, style_enabled=True)
        assert list(ax.get_xticks()) == [3.0, 4.0, 5.0]
        assert ax.xaxis.get_gridlines()[0].get_visible()
        assert ax.spines['bottom'].get_linewidth() == 2.0
        assert publication_font_size(ps, 'font_size', True) == 15
        plt.close(fig)


def test_gui_routes_visible_and_publication_export_separately():
    root = Path(__file__).resolve().parents[1]
    code = (root / 'src/lcms_toolkit/gui/main_window.py').read_text()
    assert 'self.export_qt_btn.clicked.connect(self._export_default_plot)' in code
    assert 'self.export_plot_btn.clicked.connect(self._export_alternate_plot)' in code
    assert 'default_export_backend(self.data_mode, self.overlay_active)' in code
    assert 'export_visible_qt_plot(' in code
    assert 'viewport().installEventFilter(self)' in code
    assert 'view = self.plot_stack.currentWidget()' in code


def test_file_dialog_filter_controls_output_format():
    assert normalized_save_path('graph.png', 'Vector SVG (*.svg)', ('.png', '.svg')).name == 'graph.svg'
    assert normalized_save_path('graph', 'High-resolution PNG (*.png)', ('.png', '.svg')).name == 'graph.png'
    assert normalized_save_path('graph.svg', 'PDF (*.pdf)', ('.png', '.pdf', '.svg')).name == 'graph.pdf'
    with pytest.raises(ValueError):
        normalized_save_path('graph.exe', 'PNG (*.png)', ('.png', '.svg'))


def test_single_ms_defaults_to_qt_and_other_plot_types_keep_matplotlib():
    assert default_export_backend("MS") == "qt"
    assert default_export_backend("MS", overlay_active=True) == "matplotlib"
    for mode in ("HPLC", "GENERAL", "OTHER"):
        assert default_export_backend(mode) == "matplotlib"


def test_qt_png_has_independent_600_dpi_default_and_style_persistence(tmp_path):
    ps = PlotSettings()
    assert ps.qt_export_dpi == 600
    assert ps.export_dpi == 300
    assert display_export_dimensions(900, 600, 9, ps.qt_export_dpi) == (5400, 3600)
    filename = tmp_path / "preset.json"
    ps.save(filename)
    loaded = PlotSettings.load(filename)
    assert loaded.qt_export_dpi == 600
    # Older style presets remain loadable and should acquire the new default.
    legacy = ps.to_dict(); legacy.pop("qt_export_dpi")
    assert PlotSettings.from_dict(legacy).qt_export_dpi == 600
    assert loaded.export_dpi == 300


def test_qt_png_rasterized_from_vector_commands_not_screenshot_upscale():
    source = (Path(__file__).resolve().parents[1] / 'src/lcms_toolkit/plotting/qt_export.py').read_text()
    assert '_paint_visible_view_as_svg(view, svg_path, background)' in source
    assert 'renderer = QSvgRenderer(str(svg_path))' in source
    assert 'renderer.render(painter, QtCore.QRectF(0.0, 0.0, width, height))' in source
    assert 'generator.setResolution(screen_dpi)' in source
    assert 'image.setDotsPerMeterX(round(dpi / 0.0254))' in source
