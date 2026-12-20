"""Regression checks for PNG/SVG Qt display export and publication styling."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from lcms_toolkit.plotting.qt_export import display_export_dimensions, normalized_save_path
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
    assert 'self.export_qt_btn.clicked.connect(self._export_current_view)' in code
    assert 'self.export_plot_btn.clicked.connect(self._export_plot)' in code
    assert 'export_visible_qt_plot(' in code
    assert 'viewport().installEventFilter(self)' in code
    assert 'view = self.plot_stack.currentWidget()' in code


def test_file_dialog_filter_controls_output_format():
    assert normalized_save_path('graph.png', 'Vector SVG (*.svg)', ('.png', '.svg')).name == 'graph.svg'
    assert normalized_save_path('graph', 'High-resolution PNG (*.png)', ('.png', '.svg')).name == 'graph.png'
    assert normalized_save_path('graph.svg', 'PDF (*.pdf)', ('.png', '.pdf', '.svg')).name == 'graph.pdf'
    with pytest.raises(ValueError):
        normalized_save_path('graph.exe', 'PNG (*.png)', ('.png', '.svg'))
