"""Regression tests for v6.1.1 publication and Qt-label geometry."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from lcms_toolkit.plotting.label_layout import Box, overlap_area, place_label
from lcms_toolkit.plotting.mpl_renderer import apply_ms_label_layout, apply_publication_axes
from lcms_toolkit.plotting.settings import PlotSettings


def test_opaque_default_and_session_round_trip():
    settings = PlotSettings()
    assert settings.qt_ms_export_emphasis is True
    assert PlotSettings.from_dict(settings.to_dict()).qt_ms_export_emphasis
    # Backward compatibility with v6.1.0 session/style files.
    old = settings.to_dict()
    del old["qt_ms_export_emphasis"]
    assert PlotSettings.from_dict(old).qt_ms_export_emphasis


def test_overlap_with_margin_and_no_overlap():
    assert overlap_area(Box(0,0,10,10),Box(20,0,10,10)) == 0
    assert overlap_area(Box(0,0,10,10),Box(8,0,10,10)) == 20
    assert overlap_area(Box(0,0,10,10),Box(13,0,10,10),margin=4)>0


def test_layout_avoids_adjacent_labels_and_stays_inside_axes():
    viewport=Box(0,0,400,280)
    occupied=[]
    for x in (150, 160, 167):
        r=place_label(x,155,72,22,viewport,occupied)
        assert 0<=r.left and r.right<=viewport.right
        assert 0<=r.top and r.bottom<=viewport.bottom
        for other in occupied:
            assert overlap_area(r,other)==0
        occupied.append(r)


def test_layout_avoids_strong_neighboring_peak_strokes():
    viewport=Box(0,0,500,200)
    obstacle=Box(110,30,9,170)
    candidate=place_label(105,120,85,22,viewport,[],[obstacle])
    assert overlap_area(candidate,obstacle)==0


def test_layout_rejects_nonfinite_dimensions():
    with pytest.raises(ValueError):
        place_label(float("nan"),20,30,10,Box(0,0,100,100))


def test_matplotlib_scienceplot_hidden_spines_also_hide_ticks():
    fig,ax=plt.subplots()
    try:
        ax.plot([0,1,2],[2,3,4])
        # Mimic SciencePlots' all-sided tick defaults.
        ax.tick_params(axis="both",which="both",top=True,right=True,labeltop=True,labelright=True)
        ps=PlotSettings(show_top_spine=False,show_right_spine=False,
                        show_bottom_spine=True,show_left_spine=True)
        apply_publication_axes(ax,ps,style_enabled=True)
        fig.canvas.draw()
        assert not ax.spines["top"].get_visible()
        assert not ax.spines["right"].get_visible()
        assert all(not t.tick2line.get_visible() for t in ax.xaxis.get_major_ticks())
        assert all(not t.tick2line.get_visible() for t in ax.yaxis.get_major_ticks())
        assert all(not t.label2.get_visible() for t in ax.xaxis.get_major_ticks())
        assert all(not t.label2.get_visible() for t in ax.yaxis.get_major_ticks())
        assert any(t.tick1line.get_visible() for t in ax.xaxis.get_major_ticks())
    finally:
        plt.close(fig)


def test_matplotlib_labels_reposition_without_overlap_and_manual_position_fixed():
    fig,ax=plt.subplots(figsize=(6,3.5),dpi=130)
    try:
        x=np.linspace(90,140,1000)
        y=np.exp(-((x-114)/.2)**2)*180000+np.exp(-((x-115)/.2)**2)*160000
        ax.plot(x,y)
        ax.set_xlim(90,140)
        ax.set_ylim(0,250000)
        left=ax.annotate("Val-NH2\n114.2000",xy=(114,180000),xytext=(0,8),
                         textcoords="offset pixels",ha="center",va="bottom")
        right=ax.annotate("Adjacent peak 115.2",xy=(115,160000),xytext=(0,8),
                          textcoords="offset pixels",ha="center",va="bottom")
        fixed=ax.text(106,210000,"Manually positioned",ha="center",va="bottom")
        initial=fixed.get_position()
        ax._lcms_peak_obstacles=[(114,180000),(115,160000)]
        fig.tight_layout()
        apply_ms_label_layout(ax,[(fixed,106,210000,True),
                                  (left,114,180000,False),(right,115,160000,False)])
        fig.canvas.draw()
        renderer=fig.canvas.get_renderer()
        a=left.get_window_extent(renderer)
        b=right.get_window_extent(renderer)
        assert not a.overlaps(b)
        assert fixed.get_position()==initial
    finally:
        plt.close(fig)


def test_qt_native_export_smoke_if_available(tmp_path: Path):
    qt=pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    import os
    os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
    from PySide6 import QtWidgets,QtGui
    import pyqtgraph as pg
    from lcms_toolkit.plotting.qt_export import export_visible_qt_plot

    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    plot=pg.PlotWidget()
    plot.resize(720,400)
    plot.show()
    app.processEvents()
    x=np.linspace(50,400,500)
    curve=plot.plot(x, 150000*np.exp(-.5*((x-117)/.9)**2),pen=pg.mkPen("#3978A8",width=1))
    marker=pg.ScatterPlotItem([117],[150000],pen=pg.mkPen("#dd3322",width=1.8),
                              brush=pg.mkBrush(255,255,255,255),size=12)
    plot.addItem(marker)
    live_opacity=curve.opacity()
    svg=tmp_path/"test.svg"
    png=tmp_path/"test.png"
    export_visible_qt_plot(plot,svg,ms_trace=curve)
    export_visible_qt_plot(plot,png,ms_trace=curve,width_inches=5,dpi=300)
    assert png.exists() and svg.exists()
    assert QtGui.QImage(str(png)).width()>=1400
    assert curve.opacity()==live_opacity
    assert plot.plotItem is not None
    plot.close()


def test_qt_export_trace_boost_restores_pen_and_opacity_without_qt(monkeypatch):
    """Exercise the transactional styling logic with a small QtGui stub."""
    import sys
    from types import SimpleNamespace
    from lcms_toolkit.plotting.qt_export import _temporary_strong_ms_trace

    class FakeColor:
        def __init__(self, source):
            self.alpha = source.alpha if isinstance(source, FakeColor) else 120
        def setAlpha(self, value):
            self.alpha = value
    class FakePen:
        def __init__(self, other=None):
            self._color = FakeColor(other._color if isinstance(other, FakePen) else "blue")
            self._width = other._width if isinstance(other, FakePen) else 0.65
        def color(self):return self._color
        def setColor(self,c):self._color = c
        def widthF(self):return self._width
        def setWidthF(self,w):self._width = w
    class FakeCurve:
        def __init__(self):
            self.curve=SimpleNamespace(opts={"pen":FakePen()})
            self._opacity=.35
        def opacity(self):return self._opacity
        def setOpacity(self,v):self._opacity=v
        def setPen(self,p):self.curve.opts["pen"]=p

    monkeypatch.setitem(sys.modules,"PySide6",SimpleNamespace(QtGui=SimpleNamespace(QPen=FakePen,QColor=FakeColor)))
    curve=FakeCurve()
    assert curve.curve.opts["pen"].widthF()==.65
    with pytest.raises(RuntimeError):
        with _temporary_strong_ms_trace(curve):
            assert curve.opacity()==1
            assert curve.curve.opts["pen"].widthF()>=1.6
            assert curve.curve.opts["pen"].color().alpha==255
            raise RuntimeError("failed render")
    assert curve.opacity()==.35
    assert curve.curve.opts["pen"].widthF()==.65
