"""Offscreen Windows QA: verify Qt + Matplotlib annotated MS exports.

Run from the source checkout, in the SAME analysis_engines environment as Spyder:
    python tools/check_v612_ms_labels_windows.py

Outputs are synthetic data under release/v612_annotation_smoke/.
No instrument data or chemistry-specific conclusions are embedded.
"""
from __future__ import annotations

import os
from pathlib import Path
import sys

# Offscreen mode lets the test run without physically showing a window.
# Remove this default to inspect Qt's interactive renderer on Windows.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
from PySide6 import QtCore, QtWidgets

from lcms_toolkit.gui.main_window import MainWindow
from lcms_toolkit.core.models import PeakAnnotation
from lcms_toolkit.processing.aggregate import AggregatedSpectrum
from lcms_toolkit.plotting.qt_export import export_visible_qt_plot


def main() -> int:
    out = ROOT / "release" / "v612_annotation_smoke"
    out.mkdir(parents=True, exist_ok=True)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    win = MainWindow()
    win.resize(1600, 900)
    win.show()
    app.processEvents()
    x = np.linspace(65, 675, 6000)
    spectrum = np.zeros_like(x)
    for mass, amplitude, width in [(86.2, 102000, .38), (102.2, 68000, .35),
                                   (115.2, 30000, .43), (127.2, 46000, .4),
                                   (143.1, 9000, .43), (161.1, 18000, .49),
                                   (173.1, 13000, .55), (202.2, 10000, .54),
                                   (231.1, 9000, .6), (302.2, 6000, .6)]:
        spectrum += amplitude * np.exp(-.5 * ((x-mass)/width)**2)
    win.data_mode = "MS"
    win.spectrum = AggregatedSpectrum(x, spectrum, "synthetic", 1, (0.0, 0.0))
    win.annotations = [
        PeakAnnotation(143.1, 9000, label="Test", marker="circle", source_key=""),
        PeakAnnotation(161.1, 18000, label="Test 2", marker="circle", source_key=""),
    ]
    win.auto_peak_labels_check.setChecked(True)
    win.auto_peak_count_spin.setValue(10)
    win._draw_spectrum(reset_view=False)
    win.view_box.setRange(xRange=(65, 670), yRange=(-3000, 130000), padding=0)
    app.processEvents()
    win._redraw_auto_peak_labels()
    app.processEvents()

    # A primary cause of the 6.1.1 bug was moving label X during layout.
    for ann in win.annotations:
        ring, text = win._annotation_graphics[ann.annotation_id]
        assert ring is not None and text is not None
        assert abs(text.pos().x() - ann.mz) < 1e-6, (text.pos().x(), ann.mz)
        assert abs(ring.data['pos'][0].x() - ann.mz) < 1e-6
        tip = win.view_box.mapViewToScene(QtCore.QPointF(ann.mz, ann.intensity))
        marker = win.view_box.mapViewToScene(ring.data['pos'][0])
        assert marker.y() < tip.y() - 8, (ann.mz, marker.y(), tip.y())

    for extension in ("svg", "png"):
        path = out / f"synthetic_qt_ms.{extension}"
        export_visible_qt_plot(win.plot, path, ms_trace=win._spectrum_curve,
                               width_inches=9, dpi=300)
        assert path.is_file() and path.stat().st_size > 4000, path
        print("Saved Qt", path)

    # Test the actual GUI Matplotlib path without requiring a dialog click.
    mpl = out / "synthetic_matplotlib_ms.png"
    original_dialog = QtWidgets.QFileDialog.getSaveFileName
    QtWidgets.QFileDialog.getSaveFileName = lambda *a, **k: (str(mpl), "PNG (*.png)")
    try:
        win._export_plot()
    finally:
        QtWidgets.QFileDialog.getSaveFileName = original_dialog
    assert mpl.is_file() and mpl.stat().st_size > 4000
    print("Saved Matplotlib", mpl)
    win.close()
    print("PASS: all three exports created; inspect label geometry visually.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
