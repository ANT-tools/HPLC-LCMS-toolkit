"""Focused scientific and cross-backend regression tests for the v0.5.4 audit.

All inputs are synthetic. No user instrument data is part of the release.
"""
from pathlib import Path
import numpy as np
import pytest

from lcms_toolkit.plotting.markers import MARKERS, resolve_marker
from lcms_toolkit.plotting.settings import PlotSettings
from lcms_toolkit.plotting.zoom import zoom_range
from lcms_toolkit.plotting.ticks import tick_values
from lcms_toolkit.processing.general_plot import GeneralTrace, normalize_trace, subtract_trace, smooth_trace
from lcms_toolkit.processing.display import minmax_decimate
from lcms_toolkit.core.models import MassScan, MSChannel
from lcms_toolkit.processing.aggregate import aggregate_channel
from lcms_toolkit.analysis.oligohunter import (
    SearchTarget, search_targets, STATUS_NO_SIGNAL, ion_mz,
    neutral_oligomer_mass, run_oligohunter,
)
from lcms_toolkit.chemistry.formula import formula_masses, oligomer_formula


def _trace(**changes):
    base = dict(name='Synthetic', x=np.array([1., 2., 3.]),
                y=np.array([1., 2., 3.]), x_label='cycle', y_label='area')
    base.update(changes)
    return GeneralTrace(**base)


@pytest.mark.parametrize('shape', list(MARKERS))
def test_marker_symbol_mapping_has_both_backends(shape):
    pyqtgraph_symbol, mpl_symbol = MARKERS[shape]
    assert pyqtgraph_symbol and mpl_symbol


def test_marker_trace_override_and_global_inheritance():
    settings = PlotSettings(general_marker_shape='Square', general_marker_filled=False,
                            general_marker_edge_width=1.7, general_trace_mode='Points only')
    tr = _trace()
    base = resolve_marker(settings, tr, '#123456')
    assert base.shape == 'Square' and base.mode == 'Points only'
    assert base.edge_color == '#123456' and not base.filled
    tr.marker_shape = 'Triangle up'; tr.marker_filled = True
    tr.trace_mode = 'Lines + points'; tr.marker_edge_color = '#AABBCC'
    override = resolve_marker(settings, tr, '#123456')
    assert override.shape == 'Triangle up' and override.lines and override.points
    assert override.filled and override.edge_color == '#AABBCC'


def test_traces_keep_markers_through_non_destructive_processing():
    tr = _trace(marker_shape='Circle', marker_filled=False, trace_mode='Lines + points')
    smoother = smooth_trace(tr, 'Moving average', window=3)
    diff = subtract_trace(tr, _trace(name='Blank', y=np.array([0., 1., 2.])))
    for processed in (smoother, diff):
        assert processed.marker_shape == 'Circle'
        assert processed.marker_filled is False
        assert processed.trace_mode == 'Lines + points'
        assert processed.derived
    np.testing.assert_array_equal(tr.y, [1., 2., 3.])


def test_area_normalization_uses_x_spacing_not_sample_sum():
    x = np.array([0., 1., 3.])
    y = np.array([2., 2., 2.])
    normalized = normalize_trace(y, 'Area to 1', x=x)
    np.testing.assert_allclose(normalized, [1/3, 1/3, 1/3])
    np.testing.assert_allclose(y, [2., 2., 2.])
    with pytest.raises(ValueError, match='X coordinates'):
        normalize_trace(y, 'Area to 1')


def test_area_normalization_excludes_missing_intervals():
    x = np.array([0., 1., 10., 11.])
    y = np.array([1., 1., np.nan, 1.])
    result = normalize_trace(y, 'Area to 1', x=x)
    np.testing.assert_allclose(result[[0, 1, 3]], [1., 1., 1.])
    assert np.isnan(result[2])


def test_smoothing_preserves_constant_edges_and_nan_gaps():
    x = np.arange(13.)
    y = np.ones(13) * 5
    y[6] = np.nan
    trace = _trace(x=x, y=y)
    for mode in ('Moving average', 'Gaussian', 'Savitzky–Golay'):
        smoothed = smooth_trace(trace, mode, window=5)
        assert np.isnan(smoothed.y[6])
        np.testing.assert_allclose(smoothed.y[np.isfinite(y)], 5., rtol=0, atol=1e-9)


def test_subtraction_duplicate_reference_x_averages_and_outside_is_nan():
    sample = _trace(x=np.array([-1., 0., 1., 2.]), y=np.array([5., 5., 5., 5.]))
    reference = _trace(name='Blank', x=np.array([0., 1., 1., 2.]), y=np.array([1., 1., 3., 1.]))
    diff = subtract_trace(sample, reference)
    assert np.isnan(diff.y[0])
    np.testing.assert_allclose(diff.y[1:], [4., 3., 4.])


def test_long_trace_decimation_retains_a_missing_measurement_break():
    x = np.arange(30000.)
    y = np.sin(x / 100)
    y[14200:15500] = np.nan
    xd, yd = minmax_decimate(x, y, max_points=1500)
    assert xd.size <= 1500
    assert np.any(np.isnan(yd))
    assert np.max(xd[np.isfinite(yd) & (xd < 14200)]) < np.min(xd[np.isfinite(yd) & (xd >= 15500)])


def test_cursor_anchored_zoom_and_inverse():
    bounds = (3.0, 5.0)
    new = zoom_range(*bounds, 4.0, 0.8)
    np.testing.assert_allclose(new, [3.2, 4.8])
    np.testing.assert_allclose(zoom_range(*new, 4.0, 1.25), bounds)
    with pytest.raises(ValueError):
        zoom_range(5, 3, 4, .8)


def test_integer_tick_policy_exact_export_positions():
    assert tick_values(3., 5., 'Integers')[1] == [3., 4., 5.]
    assert tick_values(3.5, 5.1, 'Integers')[1] == [4., 5.]


def test_oligohunter_negative_signal_not_a_detection():
    mz = np.array([90., 100., 110.])
    scan = MassScan(0.0, mz, np.array([-5., -20., -3.]))
    ch = MSChannel('neg-baseline', 'positive', (scan,), Path('synthetic.MS'),
                   metadata={'persistence_available': 'false'})
    spec = aggregate_channel(ch, 'mean')
    expected = ion_mz(99., 'positive')
    result = search_targets(spec, ch, [SearchTarget('target', 99.)], tolerance=.2)
    hit = result.hits[0]
    assert hit.expected_mz == expected
    assert hit.observed_mz is None and hit.intensity == 0
    assert hit.status == STATUS_NO_SIGNAL


def test_oligohunter_validates_nonfinite_inputs():
    for mass in (float('nan'), float('inf'), -3, 0):
        with pytest.raises(ValueError):
            neutral_oligomer_mass(mass, 2)
    with pytest.raises(ValueError):
        ion_mz(100., 'positive', charge=0)
    with pytest.raises(ValueError):
        ion_mz(float('nan'), 'positive')


def test_glycine_oligomer_formula_matches_water_loss_mass():
    gly = formula_masses('C2H5NO2')[0]
    for n in (1, 2, 5):
        formula = oligomer_formula('C2H5NO2', n)
        np.testing.assert_allclose(formula_masses(formula)[0], neutral_oligomer_mass(gly, n), atol=5e-7)


def test_source_does_not_reintroduce_abandoned_reaction_modules():
    root = Path(__file__).resolve().parents[1]
    assert not (root/'src/lcms_toolkit/gui/reaction_window.py').exists()
    assert not (root/'src/lcms_toolkit/gui/phase2_window.py').exists()


def test_mpl_export_line_artist_uses_shared_symbol_and_open_face(tmp_path):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from matplotlib.ticker import FixedLocator
    from lcms_toolkit.plotting.mpl_renderer import general_mpl_kwargs
    tr = _trace(trace_mode='Points only', marker_shape='Triangle up',
                marker_size=9., marker_filled=False, marker_edge_width=2.)
    ps = PlotSettings(x_tick_mode='Integers', x_limits=(1., 3.))
    fig, ax = plt.subplots()
    (line,) = ax.plot(tr.x, tr.y, **general_mpl_kwargs(tr, ps, '#AA0000'))
    ticks = tick_values(*ps.x_limits, 'Integers')[1]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.set_xlim(*ps.x_limits)
    assert line.get_linestyle().lower() in ('none', '')
    assert line.get_marker() == '^'
    assert line.get_markerfacecolor() == 'none'
    assert line.get_markeredgewidth() == 2
    np.testing.assert_allclose(ax.get_xticks(), [1., 2., 3.])
    figure_path = tmp_path/'synthetic_export.svg'
    fig.savefig(figure_path)
    plt.close(fig)
    assert figure_path.is_file() and figure_path.stat().st_size > 100


def test_oligohunter_massscan_sorts_unsorted_mz_keeping_intensities():
    scan = MassScan(0.0, np.array([101., 100., 102.]), np.array([1., 50., 2.]))
    np.testing.assert_array_equal(scan.mz, [100., 101., 102.])
    np.testing.assert_array_equal(scan.intensity, [50., 1., 2.])
    assert not scan.mz.flags.writeable
    ch = MSChannel('synthetic', 'positive', (scan,), Path('test.MS'))
    spec = aggregate_channel(ch)
    result = search_targets(spec, ch, [SearchTarget('x', 100.-1.007276466621)], tolerance=.01)
    assert result.hits[0].intensity == 50.


def test_ms_aggregate_cache_reports_memory_usage():
    from lcms_toolkit.processing.aggregate import aggregation_cache_info, clear_aggregation_cache
    clear_aggregation_cache()
    ch = MSChannel('synthetic', 'positive', (
        MassScan(0.1, np.array([100., 200.]), np.array([2., 3.])),), Path('synthetic.MS'))
    aggregate_channel(ch)
    stats = aggregation_cache_info()
    assert stats['prepared_bytes'] > 0
    clear_aggregation_cache()
    assert aggregation_cache_info()['prepared_bytes'] == 0
