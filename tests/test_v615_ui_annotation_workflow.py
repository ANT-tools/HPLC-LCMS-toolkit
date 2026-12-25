"""Regressions for display-only amino-acid labels, run-scoped styles, UI layout."""
from pathlib import Path
import ast

import pytest

from lcms_toolkit.core.models import PeakAnnotation
from lcms_toolkit.plotting.annotation_presentation import (
    MARKER_STYLES, apply_marker_style, oligomer_display_label,
)
from lcms_toolkit.analysis.oligohunter import run_oligohunter
from lcms_toolkit.processing.aggregate import AggregatedSpectrum
from lcms_toolkit.core.models import MassScan, MSChannel
from lcms_toolkit.session.project import load_project, save_project
import numpy as np


def test_canonical_amino_acid_annotations_have_true_subscript_not_multiplication():
    assert oligomer_display_label("Alanine", 2) == "Ala₂"
    assert oligomer_display_label("Alanine", 6) == "Ala₆"
    assert oligomer_display_label("Glycine", 20) == "Gly₂₀"
    assert oligomer_display_label("Aspartic acid", 4) == "Asp₄"
    assert oligomer_display_label("Valine", 10) == "Val₁₀"
    assert oligomer_display_label("Glu", 3) == "Glu₃"
    assert oligomer_display_label("Alanine", 1) == "Ala₁"


def test_non_amino_acid_targets_retain_chemically_unambiguous_names():
    assert oligomer_display_label("Mixed AA composition", 3,
                                  fallback="Gly₂-Ala₁") == "Gly₂-Ala₁"
    assert oligomer_display_label("Synthetic molecule", 4,
                                  fallback="Synthetic molecule × 4") == "Synthetic molecule × 4"
    with pytest.raises(ValueError):
        oligomer_display_label("Alanine", 0)


def test_run_scoped_common_marker_style_preserves_all_peak_values_and_positions():
    a1 = PeakAnnotation(161.1, 3000, label="Ala₂", source_key="RunA|positive",
                        marker="line", label_x=220, label_y=4400)
    a2 = PeakAnnotation(232.1, 1000, label="Ala₃", source_key="RunA|positive",
                        marker="none", label_x=245, label_y=1500)
    b = PeakAnnotation(161.1, 9000, label="Ala₂", source_key="RunB|negative",
                       marker="line")
    group = [a1, a2, b]
    assert set(MARKER_STYLES) == {"line", "circle", "none"}
    changed = apply_marker_style(group, "RunA|positive", "circle")
    assert changed == 2
    assert (a1.marker, a2.marker, b.marker) == ("circle", "circle", "line")
    assert (a1.mz, a1.intensity, a1.label_x, a1.label_y) == (161.1, 3000, 220, 4400)
    assert a2.label_x == 245 and a2.label_y == 1500
    assert apply_marker_style(group, "RunA|positive", "circle") == 0
    assert apply_marker_style(group, "RunA|positive", "none", {a1.annotation_id}) == 1
    assert (a1.marker, a2.marker, b.marker) == ("none", "circle", "line")
    with pytest.raises(ValueError):
        apply_marker_style(group, "RunA|positive", "triangle")


def test_marker_changes_round_trip_through_existing_sessions(tmp_path):
    ann = PeakAnnotation(86.2, 12000, label="test", source_key="A1|positive",
                         marker="line", label_x=122.0, label_y=25000)
    apply_marker_style([ann], "A1|positive", "circle")
    filename = tmp_path / "new_ui.hplcms"
    save_project(filename, annotations=[ann], ui_state={
        "ms_marker_default": "circle", "ms_annotation_subtab": 1,
        "lower_panel_visible": False,
    })
    proj = load_project(filename)
    try:
        assert proj.annotations[0].marker == "circle"
        assert proj.annotations[0].mz == 86.2
        assert proj.annotations[0].label_x == 122.0
        assert proj.ui_state["ms_marker_default"] == "circle"
        assert proj.ui_state["ms_annotation_subtab"] == 1
        assert proj.ui_state["lower_panel_visible"] is False
    finally:
        proj.cleanup()


def test_dialog_layout_uses_separate_tabs_and_wheel_safe_combos():
    source = (Path(__file__).resolve().parents[1] / "src/lcms_toolkit/gui/main_window.py").read_text()
    ast.parse(source)
    assert 'self.ms_annotation_sections.addTab(ann_page, "Manual annotations")' in source
    assert 'self.ms_annotation_sections.addTab(auto_page, "Automatic m/z labels")' in source
    assert 'self.ms_annotation_sections.addTab(defined_page, "Defined peaks")' in source
    assert "def _set_lower_panel_visible(self, visible):" in source
    assert "def wheelEvent(self, event):" in source
    assert "event.ignore()" in source
    assert "self.ms_marker_all_btn" in source


def test_actual_oligohunter_search_targets_remain_unchanged():
    # Label formatting is a UI view transformation, not a mass/target rewrite.
    spectrum = AggregatedSpectrum(
        mz=np.array([50.0, 100.0, 161.092, 250.0]),
        intensity=np.array([0, 100, 12000, 50]),
        method="mean", scan_count=1, time_range=(0, 1))
    channel = MSChannel("test", "positive",
                        (MassScan(0, np.array([50.0, 161.092]), np.array([10.0, 12000])),),
                        Path("/synthetic/A1.D"))
    result = run_oligohunter(spectrum, channel, monomer_mass=89.047678,
                             monomer_name="Alanine", n_min=2, n_max=2,
                             tolerance=0.3, polarity="positive")
    assert result.hits[0].target == "Alanine × 2"
    assert oligomer_display_label(result.monomer_name, result.hits[0].n,
                                 fallback=result.hits[0].target) == "Ala₂"


def test_qt_workspace_and_wheel_smoke():
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets, QtGui, QtCore
    from lcms_toolkit.gui.main_window import MainWindow, ScrollSafeComboBox

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    window = MainWindow()
    try:
        assert window.ms_annotation_sections.tabText(0) == "Manual annotations"
        assert window.ms_annotation_sections.tabText(1) == "Automatic m/z labels"
        assert window.ms_annotation_sections.tabText(2) == "Defined peaks"
        assert window.ms_marker_style_combo.currentData() == "line"
        window.lower_panel_btn.setChecked(False)
        assert not window.tabs.isVisible()  # hidden regardless of parent visibility
        window.lower_panel_btn.setChecked(True)
        assert window.lower_panel_btn.text() == "Hide details"
        combo = window.polarity_combo
        assert isinstance(combo, ScrollSafeComboBox)
        initial = combo.currentIndex()
        event = QtGui.QWheelEvent(QtCore.QPointF(5, 5), QtCore.QPointF(5, 5),
                    QtCore.QPoint(0,0), QtCore.QPoint(0,120),
                    QtCore.Qt.MouseButton.NoButton, QtCore.Qt.KeyboardModifier.NoModifier,
                    QtCore.Qt.ScrollPhase.ScrollUpdate, False)
        combo.wheelEvent(event)
        assert not event.isAccepted()
        assert combo.currentIndex() == initial
    finally:
        window.close()
