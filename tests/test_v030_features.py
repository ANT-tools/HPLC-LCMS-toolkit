from __future__ import annotations

import sys
import types
from pathlib import Path

import numpy as np

from lcms_toolkit.core.models import ChromatogramDataset, OverlayTrace
from lcms_toolkit.plotting.overlay import overlay_display_traces
from lcms_toolkit.analysis.annotations import nearest_peak
from lcms_toolkit.io.agilent_hplc import load_agilent_hplc


def test_chromatogram_dataset_extracts_trace(tmp_path):
    ds = ChromatogramDataset(
        name="DAD1A.ch",
        detector="UV",
        time_min=np.array([0.0, 0.5, 1.0]),
        channel_labels=("254.0", "280.0"),
        data=np.array([[1.0, 2.0], [3.0, 4.0], [2.0, 8.0]]),
        unit="mAU",
        source_path=tmp_path / "DAD1A.ch",
    )
    tr = ds.trace(1)
    assert tr.channel_label == "280.0"
    assert tr.detector == "UV"
    assert tr.unit == "mAU"
    np.testing.assert_allclose(tr.signal, [2.0, 4.0, 8.0])


def test_overlay_normalization_and_offset_are_display_only():
    a = OverlayTrace("a", "MS", np.array([1, 2]), np.array([2.0, 4.0]), "m/z", "Intensity")
    b = OverlayTrace("b", "MS", np.array([1, 2]), np.array([5.0, 10.0]), "m/z", "Intensity")
    out = overlay_display_traces([a, b], normalize="maximum", vertical_offset=25.0)
    np.testing.assert_allclose(out[0].y, [50.0, 100.0])
    np.testing.assert_allclose(out[1].y, [75.0, 125.0])
    np.testing.assert_allclose(a.y, [2.0, 4.0])
    np.testing.assert_allclose(b.y, [5.0, 10.0])


def test_nearest_peak_prefers_local_maximum():
    mz = np.array([99.9, 100.0, 100.1, 100.2])
    inten = np.array([1.0, 4.0, 12.0, 3.0])
    x, y = nearest_peak(mz, inten, 100.04, half_window=0.12)
    assert x == 100.1
    assert y == 12.0


def test_agilent_hplc_backend_maps_rainbow_to_common_model(tmp_path, monkeypatch):
    d = tmp_path / "001-0101.D"
    d.mkdir()

    class FakeDataFile:
        name = "DAD1B.ch"
        detector = "UV"
        xlabels = np.array([0.0, 0.5, 1.0])
        ylabels = np.array([254.0])
        data = np.array([[0.0], [12.0], [3.0]])
        metadata = {"unit": "mAU", "signal": "DAD1B, Sig=254.0,4.0 Ref=off", "wavelength": 254.0}

    class FakeDirectory:
        datafiles = [FakeDataFile()]
        metadata = {"sample": "HPLC TEST", "vialpos": "3", "acq_method": "TEST.M"}

    fake = types.SimpleNamespace(read=lambda path: FakeDirectory())
    monkeypatch.setitem(sys.modules, "rainbow", fake)

    seq = load_agilent_hplc(d)
    assert len(seq.injections) == 1
    inj = seq.injections[0]
    assert inj.sample_name == "HPLC TEST"
    assert "DAD1B.ch" in inj.chromatograms
    trace = inj.chromatograms["DAD1B.ch"].trace(0)
    np.testing.assert_allclose(trace.time_min, [0.0, 0.5, 1.0])
    np.testing.assert_allclose(trace.signal, [0.0, 12.0, 3.0])
    assert trace.unit == "mAU"


def test_export_can_limit_results_to_visible_columns(tmp_path):
    from pathlib import Path as _Path
    from openpyxl import load_workbook
    from lcms_toolkit.core.models import MassScan, MSChannel
    from lcms_toolkit.processing.aggregate import AggregatedSpectrum
    from lcms_toolkit.analysis.oligohunter import run_oligohunter
    from lcms_toolkit.analysis.export import export_oligohunter

    mz = np.array([100.0, 150.0, 182.0, 183.0])
    intensity = np.array([1.0, 2.0, 100.0, 10.0])
    scan = MassScan(0.0, mz, intensity)
    channel = MSChannel("test", "positive", (scan,), _Path("test.MS"))
    spec = AggregatedSpectrum(mz, intensity, "mean", 1, (0.0, 0.0))
    result = run_oligohunter(spec, channel, monomer_mass=100.0, n_min=2, n_max=2, tolerance=1.0)
    out = tmp_path / "visible.xlsx"
    export_oligohunter(result, out, columns=["target", "expected_mz", "status"])
    ws = load_workbook(out, read_only=True)["Results"]
    headers = [c.value for c in next(ws.iter_rows(max_row=1))]
    assert headers == ["target", "expected_mz", "status"]


def test_raw_hplc_overlay_rejects_mixed_units_but_normalized_allows():
    import pytest
    a = OverlayTrace("uv", "HPLC", np.array([0, 1]), np.array([1.0, 2.0]), "Retention time (min)", "mAU")
    b = OverlayTrace("rid", "HPLC", np.array([0, 1]), np.array([2.0, 3.0]), "Retention time (min)", "nRIU")
    with pytest.raises(ValueError):
        overlay_display_traces([a, b], normalize="none")
    assert len(overlay_display_traces([a, b], normalize="maximum")) == 2
