"""Manual smoke test for Qt PNG/SVG exporting in a live toolkit environment.

From the toolkit directory, in its Conda environment:
    python tools/check_qt_export_windows.py

Output is written to a temporary folder (no lab data required).
"""
from pathlib import Path
import tempfile
import sys
import numpy as np
from PySide6 import QtWidgets, QtGui
import pyqtgraph as pg
from lcms_toolkit.plotting.qt_export import export_visible_qt_plot

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
view = pg.PlotWidget(background='w')
view.resize(900, 570)
x = np.linspace(0, 10, 1001)
view.plot(x, np.sin(x), pen=pg.mkPen('#285aa0', width=2))
view.setLabel('bottom', 'Test X')
view.setLabel('left', 'Test signal')
view.setTitle('Synthetic Qt export smoke test')
view.setXRange(2, 5, padding=0)
view.show()
app.processEvents()
with tempfile.TemporaryDirectory(prefix='lcms_qt_export_') as folder:
    folder = Path(folder)
    png = export_visible_qt_plot(view, folder / 'qt_view.png', width_inches=9, dpi=300)
    svg = export_visible_qt_plot(view, folder / 'qt_view.svg', width_inches=9, dpi=300)
    size = QtGui.QImageReader(str(png)).size()
    assert size.width() == 2700, f'Unexpected PNG width {size.width()}'
    assert '<svg' in svg.read_text(encoding='utf-8')[:4000]
    print('PASS: high-DPI Qt PNG', size.width(), 'x', size.height())
    print('PASS: Qt vector SVG', svg.stat().st_size, 'bytes')
view.close()
