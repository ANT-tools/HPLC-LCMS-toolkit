from __future__ import annotations

from pathlib import Path
import types
import numpy as np

from lcms_toolkit.core.models import DefinedPeak, MassScan, MSChannel, OverlayTrace
from lcms_toolkit.io import unified
from lcms_toolkit.plotting.overlay import overlay_display_traces
from lcms_toolkit.plotting.settings import PlotSettings, scienceplot_styles
from lcms_toolkit.diagnostics import system_diagnostics


def test_plot_settings_roundtrip(tmp_path):
    p = tmp_path / "style.json"
    original = PlotSettings(line_width=2.4, line_style="Dash", science_style="Nature", use_no_latex=True)
    original.save(p)
    loaded = PlotSettings.load(p)
    assert loaded.line_width == 2.4
    assert loaded.line_style == "Dash"
    assert loaded.science_style == "Nature"
    assert scienceplot_styles("Nature", True) == ["science", "nature", "no-latex"]


def test_overlay_individual_offset_combines_with_stack_offset():
    a = OverlayTrace("a", "MS", np.array([1, 2]), np.array([0.0, 1.0]), "m/z", "Intensity", vertical_offset=3.0)
    b = OverlayTrace("b", "MS", np.array([1, 2]), np.array([0.0, 1.0]), "m/z", "Intensity", vertical_offset=-2.0)
    out = overlay_display_traces([a, b], vertical_offset=10.0)
    np.testing.assert_allclose(out[0].y, [3.0, 4.0])
    np.testing.assert_allclose(out[1].y, [8.0, 9.0])
    np.testing.assert_allclose(a.y, [0.0, 1.0])


def test_defined_peak_is_independent_of_annotation_state():
    p = DefinedPeak(123.45, 80.0, source_key="run|positive")
    assert p.selected is True
    p.selected = False
    assert p.mz == 123.45
    assert p.visible is True


def test_unified_agilent_loader_combines_ms_and_chromatogram(tmp_path, monkeypatch):
    d = tmp_path / "001-0101.D"
    d.mkdir()
    (d / "MSD1.MS").write_bytes(b"placeholder")

    monkeypatch.setattr(unified, "_detect_ms_polarities", lambda path: ["positive"])
    fake_scan = MassScan(0.1, np.array([100.0, 101.0]), np.array([10.0, 4.0]))
    monkeypatch.setattr(
        unified,
        "read_ms_file",
        lambda path, polarity, name: MSChannel(name, polarity, (fake_scan,), Path(path)),
    )

    class FakeDataFile:
        name = "DAD1A.ch"
        detector = "UV"
        xlabels = np.array([0.0, 0.5, 1.0])
        ylabels = np.array([254.0])
        data = np.array([[0.0], [8.0], [2.0]])
        metadata = {"unit": "mAU"}

    class FakeDirectory:
        datafiles = [FakeDataFile()]
        metadata = {"sample": "MIXED RUN", "acq_method": "TEST.M"}

    monkeypatch.setattr(unified, "_rainbow_reader_optional", lambda: (lambda path: FakeDirectory(), ""))
    seq = unified.load_agilent_run(d)
    inj = seq.injections[0]
    assert "positive" in inj.channels
    assert "DAD1A.ch" in inj.chromatograms
    assert inj.sample_name == "MIXED RUN"


def test_unified_loader_keeps_ms_when_rainbow_unavailable(tmp_path, monkeypatch):
    d = tmp_path / "001-0101.D"
    d.mkdir()
    (d / "MSD1.MS").write_bytes(b"placeholder")
    monkeypatch.setattr(unified, "_detect_ms_polarities", lambda path: ["negative"])
    scan = MassScan(0.1, np.array([50.0]), np.array([2.0]))
    monkeypatch.setattr(unified, "read_ms_file", lambda path, polarity, name: MSChannel(name, polarity, (scan,), Path(path)))
    monkeypatch.setattr(unified, "_rainbow_reader_optional", lambda: (None, "rainbow unavailable"))
    seq = unified.load_agilent_run(d)
    assert "negative" in seq.injections[0].channels
    assert seq.injections[0].metadata["chromatography_load_warning"] == "rainbow unavailable"


def test_system_diagnostics_has_key_capabilities():
    text = system_diagnostics()
    assert "SciencePlots" in text
    assert "rainbow-api" in text
    assert "Agilent native MS" in text
