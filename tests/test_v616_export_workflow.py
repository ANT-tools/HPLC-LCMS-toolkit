"""Regression coverage for v6.1.6: safe wheel controls and remembered exports."""
from __future__ import annotations

import ast
from pathlib import Path
from types import SimpleNamespace

import pytest

from lcms_toolkit.plotting.export_workflow import (
    export_base_name, filename_stem, preferred_export_directory,
    source_title_for_injection, suggested_export_path, updated_title,
)
from lcms_toolkit.plotting.qt_export import normalized_save_path


@pytest.mark.parametrize("raw, expected", [
    ("A10.D", "A10.D"),
    ("Ala₂: reaction / T2", "Ala2_ reaction _ T2"),
    ("GLY\\ALA*5?", "GLY_ALA_5"),
    ("CON", "_CON"),
    (" Gly sample. ", "Gly sample"),
    ("", "untitled"),
])
def test_safe_windows_filename_stems(raw, expected):
    assert filename_stem(raw) == expected
    assert all(c not in filename_stem(raw) for c in '<>:"/\\|?*')


def test_autotitle_uses_D_folder_name_not_temporary_zip_unpack_path():
    inj = SimpleNamespace(
        name="B8.D", sample_name="beta alanine", path=Path("C:/Temp/unpacked/run/B8.D"))
    assert source_title_for_injection(inj) == "B8"
    csv = SimpleNamespace(name="A10_POS", sample_name="A10_POS", path=Path("D:/spectra"))
    assert source_title_for_injection(csv) == "A10_POS"
    assert source_title_for_injection(None) == "Mass spectrum"


def test_auto_title_tracks_different_injections_without_overriding_custom_plot_titles():
    assert updated_title("Mass spectrum", None, "A1") == "A1"
    assert updated_title("A1", "A1", "A2") == "A2"
    assert updated_title("Custom kinetic study", "A1", "A2") == "Custom kinetic study"
    assert updated_title("General plot", "A2", "Raman 01") == "Raman 01"


def test_plot_and_oligohunter_exports_get_source_based_default_names():
    assert export_base_name("A10", "MS", "positive") == "A10_MS_positive"
    assert export_base_name("A10", "OligoHunter") == "A10_OligoHunter"
    assert export_base_name("T2 experiment", "HPLC") == "T2 experiment_HPLC"
    assert export_base_name("Raman", "GENERAL") == "Raman_plot"
    assert export_base_name("A10", "MS", overlay=True) == "A10_overlay"


def test_export_directory_prefers_last_successful_folder_not_code_working_directory(tmp_path):
    export_folder = tmp_path / "ms output"
    export_folder.mkdir()
    home = tmp_path / "home"
    home.mkdir()
    (home / "Documents").mkdir()
    assert preferred_export_directory(str(export_folder), home=home) == export_folder
    assert preferred_export_directory(str(tmp_path / "deleted"), home=home) == home / "Documents"
    assert preferred_export_directory("", home=home) == home / "Documents"
    assert suggested_export_path(export_folder, "A10/MS positive", "png") == export_folder / "A10_MS positive.png"


def test_selected_save_dialog_filter_is_authoritative_even_for_oligohunter_csv():
    assert normalized_save_path("A10_OligoHunter.xlsx", "CSV + legend sidecar (*.csv)",
                                (".xlsx", ".csv")).suffix == ".csv"
    assert normalized_save_path("A10_MS_positive.png", "Qt vector SVG (*.svg)",
                                (".png", ".svg")).suffix == ".svg"


def test_source_uses_safe_numeric_widgets_and_persistent_settings():
    root = Path(__file__).resolve().parents[1] / "src" / "lcms_toolkit"
    src = (root / "gui" / "main_window.py").read_text(encoding="utf-8")
    comp = (root / "gui" / "composition_dialog.py").read_text(encoding="utf-8")
    ast.parse(src)
    ast.parse(comp)
    for widget in ("mass_spin", "nmin_spin", "nmax_spin", "tolerance_spin", "charge_spin"):
        assert widget in src
    assert "class ScrollSafeSpinBox" in src
    assert "class ScrollSafeDoubleSpinBox" in src
    assert "Ctrl+wheel" in src
    assert "QtWidgets.QSpinBox()" not in src
    assert "QtWidgets.QDoubleSpinBox()" not in src
    assert "QtWidgets.QSpinBox()" not in comp
    assert "_remember_export_directory" in src
    assert '"exports/last_directory"' in src
    assert "_plot_export_basename(result=True)" in src
    assert "_assign_source_plot_title(source_title_for_injection(self.injection))" in src


def test_real_qt_spinboxes_ignore_hover_wheel_and_persist_export_directory(tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtCore, QtGui, QtWidgets
    from lcms_toolkit.gui.main_window import MainWindow, ScrollSafeSpinBox, ScrollSafeDoubleSpinBox
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    try:
        assert isinstance(w.nmin_spin, ScrollSafeSpinBox)
        assert isinstance(w.nmax_spin, ScrollSafeSpinBox)
        assert isinstance(w.mass_spin, ScrollSafeDoubleSpinBox)
        spin = w.mass_spin
        old = spin.value()
        ev = QtGui.QWheelEvent(QtCore.QPointF(3, 3), QtCore.QPointF(3, 3),
                    QtCore.QPoint(0, 0), QtCore.QPoint(0, 120),
                    QtCore.Qt.MouseButton.NoButton, QtCore.Qt.KeyboardModifier.NoModifier,
                    QtCore.Qt.ScrollPhase.ScrollUpdate, False)
        spin.wheelEvent(ev)
        assert not ev.isAccepted()
        assert spin.value() == old
        settings_path = str(tmp_path / "settings.ini")
        w._save_prefs = QtCore.QSettings(settings_path, QtCore.QSettings.Format.IniFormat)
        w._remember_export_directory(tmp_path / "A10_MS_positive.png")
        assert w._export_directory() == tmp_path
        assert Path(w._export_default_file("A10_OligoHunter", ".xlsx")).parent == tmp_path
    finally:
        w.close()
