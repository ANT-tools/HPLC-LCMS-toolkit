"""Run in your existing Analysis Engines Conda Python (no new environment).

Windows/Spyder smoke test: python tools/check_v615_annotation_workspace_windows.py
Loads a Qt GUI without opening any confidential instrument files.
"""
from pathlib import Path
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtCore, QtWidgets, QtGui
from lcms_toolkit.gui.main_window import MainWindow, ScrollSafeComboBox
from lcms_toolkit.core.models import Injection, MSChannel, MassScan, PeakAnnotation
from lcms_toolkit.plotting.annotation_presentation import oligomer_display_label
import numpy as np

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
window = MainWindow()
window.show()
app.processEvents()
try:
    assert window.ms_annotation_sections.count() == 3
    assert [window.ms_annotation_sections.tabText(i) for i in range(3)] == [
        "Manual annotations", "Automatic m/z labels", "Defined peaks"]

    # No data are loaded; check panel toggle without modifying scientific data.
    window.lower_panel_btn.setChecked(False)
    assert window.tabs.isHidden()
    window.lower_panel_btn.setChecked(True)
    assert window.tabs.isVisible()

    assert oligomer_display_label("Alanine", 6) == "Ala₆"
    assert isinstance(window.polarity_combo, ScrollSafeComboBox)
    before = window.polarity_combo.currentIndex()
    wheel = QtGui.QWheelEvent(QtCore.QPointF(5, 5), QtCore.QPointF(5, 5),
                              QtCore.QPoint(0, 0), QtCore.QPoint(0, 120),
                              QtCore.Qt.MouseButton.NoButton,
                              QtCore.Qt.KeyboardModifier.NoModifier,
                              QtCore.Qt.ScrollPhase.ScrollUpdate, False)
    window.polarity_combo.wheelEvent(wheel)
    assert not wheel.isAccepted() and window.polarity_combo.currentIndex() == before

    # Build two annotations in a synthetic run; no mass computation or file imports.
    mz = np.array([80.0, 86.2, 100.0, 161.1, 240.0])
    intensity = np.array([0.0, 12000.0, 100.0, 3000.0, 0.0])
    window.data_mode = "MS"
    window.injection = Injection("A1", "A1", Path("C:/synthetic/A1.D"))
    window.channel = MSChannel("MS", "positive", (MassScan(0.0, mz, intensity),), Path("C:/synthetic/A1.D"))
    source = window._current_annotation_source()
    window.annotations = [PeakAnnotation(86.2, 12000, label="Ala₂", source_key=source),
                          PeakAnnotation(161.1, 3000, label="Ala₃", source_key=source),
                          PeakAnnotation(86.2, 9000, label="Other", source_key="another run")]
    window._refresh_annotation_table()
    style_index = window.ms_marker_style_combo.findData("circle")
    window.ms_marker_style_combo.setCurrentIndex(style_index)
    window._apply_ms_marker_style(selected_only=False)
    assert [a.marker for a in window.annotations] == ["circle", "circle", "line"]

    # Repeatedly switch the compact subpanels to test signal wiring/layout.
    for i in (2, 1, 0):
        window.ms_annotation_sections.setCurrentIndex(i)
        app.processEvents()
        assert window.ms_annotation_sections.currentIndex() == i
    print("PASS: Qt UI, collapse, combo wheel, amino-acid labels, bulk styles, tab switching")
    print("Manual follow-up: check left sidebar scroll movement in Spyder on Windows.")
finally:
    window.annotations.clear()
    window.injection = None
    window.channel = None
    window._session_dirty = False
    window.close()
