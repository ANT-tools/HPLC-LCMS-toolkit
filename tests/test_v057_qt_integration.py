"""Real Qt export smoke test (runs when PySide6 and pyqtgraph are installed)."""
import os
from pathlib import Path
import math
import re
from xml.etree import ElementTree as ET


def _largest_axis_font_fraction(svg_path):
    """Effective size of numeric tick labels relative to SVG width.

    Regression for the original bad SVG: on a 2700-unit canvas, Qt drew
    42-unit ticks inside a 5.9x transform, so the 100/200/300 numbers were
    roughly 9% of the *entire* figure width.  Screen-scale ticks stay ~1%.
    """
    root = ET.parse(svg_path).getroot()
    viewbox = [float(n) for n in root.attrib['viewBox'].split()]
    width = viewbox[2]
    largest = 0.0
    for node in root.iter():
        if not node.tag.endswith('text') or not re.fullmatch(r'\d+(?:\.\d+)?', ''.join(node.itertext()).strip()):
            continue
        font = node.get('font-size')
        if not font:
            continue
        parent = next((p for p in root.iter() if node in p), None)
        transform = parent.get('transform', '') if parent is not None else ''
        match = re.match(r'matrix\(([-+\d.eE]+)[, ]+([-+\d.eE]+)', transform)
        scale = math.hypot(float(match.group(1)), float(match.group(2))) if match else 1.0
        largest = max(largest, float(font) * scale / width)
    assert largest > 0, 'No SVG numeric tick labels were rendered'
    return largest

import pytest



def test_svg_axis_label_scale_regression_rejects_300_dpi_transforms(tmp_path):
    """Synthetic reproduction of the reported corrupt 300-DPI Qt SVG ticks."""
    bad = tmp_path / 'bad.svg'
    bad.write_text('<svg viewBox="0 0 2700 963" xmlns="http://www.w3.org/2000/svg">'
                   '<g transform="matrix(5.90035,0,0,5.90035,136,58)">'
                   '<text font-size="41.6667">100</text></g></svg>')
    assert _largest_axis_font_fraction(bad) > .08


def test_svg_axis_label_scale_regression_accepts_screen_units(tmp_path):
    good = tmp_path / 'good.svg'
    good.write_text('<svg viewBox="0 0 1430 510" xmlns="http://www.w3.org/2000/svg">'
                    '<g transform="matrix(1,0,0,1,70,30)">'
                    '<text font-size="13">100</text></g></svg>')
    assert _largest_axis_font_fraction(good) < .02

def test_real_qt_png_and_svg_current_view(tmp_path):
    # This is an integration check, not a replacement for Windows interaction.
    # Work headlessly when supported, or in the user's regular Qt desktop session.
    if os.name != 'nt' and not os.environ.get('DISPLAY'):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
    qt = pytest.importorskip('PySide6')
    pg = pytest.importorskip('pyqtgraph')
    from PySide6 import QtWidgets, QtGui
    from lcms_toolkit.plotting.qt_export import export_visible_qt_plot

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    widget = pg.PlotWidget(background='w')
    try:
        widget.resize(680, 420)
        widget.plot([1, 2, 3], [5, 8, 4], pen='b', symbol='o')
        widget.setLabel('bottom', 'Cycle')
        widget.setLabel('left', 'Relative intensity')
        widget.setXRange(1.5, 2.5)
        widget.show()
        app.processEvents()
        original_range = widget.getViewBox().viewRange()
        png = export_visible_qt_plot(widget, tmp_path/'visible.png', width_inches=7, dpi=600)
        svg = export_visible_qt_plot(widget, tmp_path/'visible.svg', width_inches=7, dpi=600)
        assert widget.getViewBox().viewRange() == original_range
        size = QtGui.QImageReader(str(png)).size()
        assert size.width() == 4200
        assert size.height() > 800
        assert abs(QtGui.QImageReader(str(png)).read().dotsPerMeterX() - round(600 / 0.0254)) <= 2
        assert '<svg' in svg.read_text(encoding='utf-8')[:4000]
        assert svg.stat().st_size > 500
        root = ET.parse(svg).getroot()
        assert float(root.attrib['viewBox'].split()[2]) == widget.viewport().width()
        assert _largest_axis_font_fraction(svg) < .045, 'SVG axis tick labels are abnormally large'
    finally:
        widget.close()
