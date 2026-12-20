"""Real Qt export smoke test (runs when PySide6 and pyqtgraph are installed)."""
import os
from pathlib import Path

import pytest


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
        png = export_visible_qt_plot(widget, tmp_path/'visible.png', width_inches=7, dpi=300)
        svg = export_visible_qt_plot(widget, tmp_path/'visible.svg', width_inches=7, dpi=300)
        size = QtGui.QImageReader(str(png)).size()
        assert size.width() == 2100
        assert size.height() > 800
        assert '<svg' in svg.read_text(encoding='utf-8')[:4000]
        assert svg.stat().st_size > 500
    finally:
        widget.close()
