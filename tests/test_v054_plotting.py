"""General Plot v0.5.4 numerical and serialization regression checks."""
from pathlib import Path
from lcms_toolkit.plotting.settings import PlotSettings, scienceplot_styles
from lcms_toolkit.plotting.ticks import tick_label, tick_values


def test_integer_ticks_are_always_integers_even_if_limits_fractional():
    assert tick_values(2.8, 5.2, "Integers")[1] == [3.,4.,5.]
    assert tick_values(3.0, 5.0, "Integers")[1] == [3.,4.,5.]
    assert tick_values(3.51, 3.99, "Integers")[1] == []
    assert all(v.is_integer() for v in tick_values(-100.5,200.5,"Integers")[1])


def test_fixed_tick_spacing_and_fractional_labels():
    assert tick_values(3.0,5.0,"Fixed step",1)[1] == [3.,4.,5.]
    assert tick_values(0.0,1.0,"Fixed step",.25)[1] == [0.,.25,.5,.75,1.]
    assert tick_label(3.0) == "3"
    assert tick_label(4.5) == "4.5"
    assert tick_values(1,10,"Auto") is None


def test_extreme_large_ranges_bounded():
    assert len(tick_values(-1e9,1e9,"Integers")[1]) <= 240
    assert len(tick_values(-1e9,1e9,"Fixed step",0.00001)[1]) <= 240


def test_style_presets_keep_new_axes_and_markers(tmp_path):
    p=tmp_path/"style.json"
    ps=PlotSettings(title="Reaction progress",general_trace_mode="Lines + points",
                    x_tick_mode="Integers",x_limits=(3.0,5.0),
                    y_tick_mode="Fixed step",y_tick_step=.25,
                    general_marker_size=8.0,general_marker_filled=False,
                    science_style="Science")
    ps.save(p)
    got=PlotSettings.load(p)
    assert got == ps
    assert got.x_limits == (3.,5.)
    old=PlotSettings.from_dict({"title":"Old preset","unknown":42})
    assert old.general_trace_mode == "Points only"
    assert old.x_tick_mode == "Auto"
    assert scienceplot_styles("Science") == ["science","no-latex"]


def test_general_rendering_export_parity_static():
    root=Path(__file__).resolve().parents[1]
    code=(root/'src/lcms_toolkit/gui/main_window.py').read_text()
    assert 'self._general_plot_curve' in code
    assert 'self._general_mpl_kwargs(tr)' in code
    assert 'ControlledAxisItem' in code
    assert 'apply_publication_axes(ax, ps, style_enabled)' in code
    renderer=(root/'src/lcms_toolkit/plotting/mpl_renderer.py').read_text()
    assert 'FixedLocator(ticks[1])' in renderer
    assert 'self.view_box.xy_wheel_zoom=True' in code
    assert 'self.view_box.xy_wheel_zoom=False' in code
    assert 'with mpl.style.context(scienceplot_styles(' in code
