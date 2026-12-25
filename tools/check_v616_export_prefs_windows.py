"""Windows/Spyder smoke test for v6.1.6, no instrument datasets required.

Run in existing Analysis Engines environment:
    python tools/check_v616_export_prefs_windows.py
"""
from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtCore, QtGui, QtWidgets
from lcms_toolkit.gui.main_window import MainWindow, ScrollSafeSpinBox, ScrollSafeDoubleSpinBox
from lcms_toolkit.plotting.export_workflow import source_title_for_injection
from lcms_toolkit.core.models import Injection

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
window = MainWindow()
try:
    for name, cls in (("nmin_spin", ScrollSafeSpinBox), ("nmax_spin", ScrollSafeSpinBox),
                      ("charge_spin", ScrollSafeSpinBox), ("mass_spin", ScrollSafeDoubleSpinBox),
                      ("tolerance_spin", ScrollSafeDoubleSpinBox)):
        spin = getattr(window, name)
        assert isinstance(spin, cls), name
        before = spin.value()
        wheel = QtGui.QWheelEvent(QtCore.QPointF(3, 3), QtCore.QPointF(3, 3),
                                  QtCore.QPoint(0, 0), QtCore.QPoint(0, 120),
                                  QtCore.Qt.MouseButton.NoButton,
                                  QtCore.Qt.KeyboardModifier.NoModifier,
                                  QtCore.Qt.ScrollPhase.ScrollUpdate, False)
        spin.wheelEvent(wheel)
        assert not wheel.isAccepted() and spin.value() == before, name
    print("PASS: all scientific numeric spinboxes ignore hover wheel changes")

    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        window._save_prefs = QtCore.QSettings(str(folder / "preferences.ini"), QtCore.QSettings.Format.IniFormat)
        fake_run = Injection("A10.D", "Alanine T2", folder / "A10.D")
        assert source_title_for_injection(fake_run) == "A10"
        window.injection = fake_run
        window._assign_source_plot_title(source_title_for_injection(fake_run))
        assert window.plot_settings.title == "A10"
        assert window._plot_export_basename(result=True) == "A10_OligoHunter"
        assert window._plot_export_basename() == "A10_MS"  # no channel selected
        first = folder / "Export A"; first.mkdir()
        window._remember_export_directory(first / "A10_MS_positive.svg")
        assert Path(window._export_default_file("A10_OligoHunter", ".xlsx")).parent == first
        # Reload same saved preferences via a separate QSettings object.
        window._save_prefs = QtCore.QSettings(str(folder / "preferences.ini"), QtCore.QSettings.Format.IniFormat)
        assert Path(window._export_default_file("A10_MS_positive", ".png")).parent == first
        print("PASS: data source title, OligoHunter naming, persistent last export folder")
finally:
    window.injection = None
    window._session_dirty = False
    window.close()

print("All v6.1.6 smoke checks passed. Manually confirm panel scroll and native Windows save dialogs.")
