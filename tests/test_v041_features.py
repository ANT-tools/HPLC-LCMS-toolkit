from __future__ import annotations

from pathlib import Path
import numpy as np

from lcms_toolkit.core.models import MassScan, MSChannel
from lcms_toolkit.processing.aggregate import (
    aggregate_channel,
    aggregation_cache_info,
    clear_aggregation_cache,
)
from lcms_toolkit.processing.display import minmax_decimate


def _channel():
    scans = (
        MassScan(0.0, np.array([100.00, 101.00]), np.array([10.0, 2.0])),
        MassScan(0.5, np.array([100.00, 102.00]), np.array([20.0, 6.0])),
        MassScan(1.0, np.array([101.00, 102.00]), np.array([8.0, 12.0])),
    )
    return MSChannel("MSD1", "positive", scans, Path("test.MS"))


def test_cached_aggregation_reuses_prepared_channel_and_rt_window():
    clear_aggregation_cache()
    ch = _channel()
    full = aggregate_channel(ch, "mean")
    np.testing.assert_allclose(full.mz, [100.0, 101.0, 102.0])
    np.testing.assert_allclose(full.intensity, [10.0, 10.0 / 3.0, 6.0])
    after_first = aggregation_cache_info()
    assert after_first["misses"] == 1

    window = aggregate_channel(ch, "sum", time_min=0.5, time_max=1.0)
    np.testing.assert_allclose(window.intensity, [20.0, 8.0, 18.0])
    assert window.scan_count == 2
    assert window.time_range == (0.5, 1.0)
    after_second = aggregation_cache_info()
    assert after_second["hits"] >= 1
    assert after_second["misses"] == 1


def test_cached_median_and_max_match_direct_expectation():
    clear_aggregation_cache()
    ch = _channel()
    med = aggregate_channel(ch, "median")
    mx = aggregate_channel(ch, "max")
    np.testing.assert_allclose(med.intensity, [10.0, 2.0, 6.0])
    np.testing.assert_allclose(mx.intensity, [20.0, 8.0, 12.0])


def test_display_decimation_is_peak_preserving_and_non_destructive():
    x = np.linspace(0, 100, 50000)
    y = np.sin(x) * 2.0
    y[12345] = 50.0
    y[23456] = -30.0
    x_copy = x.copy(); y_copy = y.copy()
    xd, yd = minmax_decimate(x, y, max_points=2000)
    assert xd.size <= 2000
    assert float(np.max(yd)) == 50.0
    assert float(np.min(yd)) == -30.0
    np.testing.assert_array_equal(x, x_copy)
    np.testing.assert_array_equal(y, y_copy)
