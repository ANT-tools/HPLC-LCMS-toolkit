from pathlib import Path
import numpy as np

from lcms_toolkit.analysis.annotations import strongest_local_peaks
from lcms_toolkit.core.models import MassScan, MSChannel, Injection, DefinedChromatogramPeak, ChromatogramAnnotation
from lcms_toolkit.io import unified
from lcms_toolkit.processing.display import minmax_decimate


def test_lazy_chromatography_discovery_does_not_parse_rainbow(tmp_path, monkeypatch):
    d = tmp_path / "001-0101.D"
    d.mkdir()
    (d / "MSD1.MS").write_bytes(b"placeholder")
    (d / "DAD1A.ch").write_bytes(b"placeholder")
    monkeypatch.setattr(unified, "_detect_ms_polarities", lambda path: ["positive"])
    scan = MassScan(0.1, np.array([100.0]), np.array([10.0]))
    monkeypatch.setattr(unified, "read_ms_file", lambda path, polarity, name: MSChannel(name, polarity, (scan,), Path(path)))
    seq = unified.load_agilent_run(d)
    inj = seq.injections[0]
    assert inj.chromatography_available is True
    assert inj.chromatography_loaded is False
    assert inj.chromatograms == {}
    assert "positive" in inj.channels


def test_lazy_chromatography_can_be_materialized(monkeypatch, tmp_path):
    d = tmp_path / "001-0101.D"; d.mkdir()
    inj = Injection("001-0101.D", "SAMPLE", d, chromatography_available=True, chromatography_loaded=False)

    class FakeDataFile:
        name = "DAD1A.ch"; detector = "UV"
        xlabels = np.array([0.0, 0.5, 1.0]); ylabels = np.array([254.0])
        data = np.array([[0.0], [5.0], [1.0]]); metadata = {"unit": "mAU"}
    class FakeDirectory:
        datafiles = [FakeDataFile()]; metadata = {"sample": "SAMPLE", "acq_method": "M.M"}

    monkeypatch.setattr(unified, "_load_rainbow_reader", lambda: (lambda path: FakeDirectory()))
    result = unified.load_agilent_chromatography_for_injection(inj)
    assert "DAD1A.ch" in result["chromatograms"]
    assert result["chromatograms"]["DAD1A.ch"].channel_labels == ("254.0",)


def test_strongest_local_peaks_prioritizes_intense_separated_peaks():
    x = np.arange(0.0, 10.0, 0.1)
    y = np.zeros_like(x)
    y[20] = 10; y[50] = 100; y[80] = 30
    peaks = strongest_local_peaks(x, y, top_n=2, min_relative_pct=5.0, min_spacing=0.2)
    assert [round(p[0], 1) for p in peaks] == [5.0, 8.0]


def test_fast_decimator_preserves_narrow_spike_and_bounds_output():
    x = np.linspace(0, 100, 100_000)
    y = np.sin(x); y[54321] = 1000.0
    xd, yd = minmax_decimate(x, y, max_points=2000)
    assert len(xd) <= 2000
    assert np.max(yd) == 1000.0


def test_lc_peak_and_annotation_models_are_channel_aware():
    p = DefinedChromatogramPeak(3.21, 44.0, source_key="run|DAD|0", channel_label="254 nm")
    a = ChromatogramAnnotation(3.21, 44.0, label="Product", source_key=p.source_key, channel_label=p.channel_label)
    assert p.rt_min == a.rt_min
    assert a.channel_label == "254 nm"
