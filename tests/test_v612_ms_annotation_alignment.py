"""Regression checks for the 6.1.1 MS annotation misalignment report."""
from __future__ import annotations
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox
import numpy as np
import pytest

from lcms_toolkit.plotting.label_layout import Box, overlap_area, place_vertical_label
from lcms_toolkit.plotting.mpl_renderer import (
    apply_ms_label_layout, ms_peak_callout, ms_qt_view_limits,
)
from lcms_toolkit.plotting.settings import PlotSettings


def test_vertical_label_never_reassigns_a_mass_to_neighbor():
    bounds=Box(0,0,800,300)
    first=place_vertical_label(120,200,65,18,bounds,gap=10)
    second=place_vertical_label(131,200,65,18,bounds,[first],gap=10)
    assert first is not None and second is not None
    assert first.left+first.width/2 == pytest.approx(120)
    assert second.left+second.width/2 == pytest.approx(131)
    assert second.top < first.top
    assert overlap_area(first,second)==0


def test_vertical_label_yields_when_only_horizontal_shift_could_fit():
    bounds=Box(0,0,200,70)
    blocked=Box(60,0,80,70)
    assert place_vertical_label(100,65,55,20,bounds,[blocked],max_levels=20) is None
    assert place_vertical_label(5,65,55,20,bounds) is None


def test_vertical_label_avoids_visible_stronger_adjacent_peak():
    bounds=Box(0,0,500,220)
    peak=Box(128,30,3,190)
    label=place_vertical_label(129,160,60,18,bounds,peak_obstacles=[peak],gap=8)
    assert label is not None
    assert overlap_area(label,peak)==0
    assert label.left+label.width/2==pytest.approx(129)


def test_view_limits_match_qt_zoom_with_optional_log_y():
    class FakeView:
        def __init__(self,lim):self.lim=lim
        def viewRange(self):return self.lim
    assert ms_qt_view_limits(FakeView([[65,665],[-1000,125000]]))==((65.,665.),(-1000.,125000.))
    assert ms_qt_view_limits(FakeView([[65,665],[2,4]]),log_y=True)==((65.,665.),(100.,10000.))
    assert ms_qt_view_limits(FakeView([[65,65],[0,2]])) is None


def test_match_zoom_setting_defaults_on_but_can_opt_out_and_roundtrip():
    ps=PlotSettings()
    assert ps.mpl_ms_match_qt_view is True
    assert PlotSettings.from_dict(ps.to_dict()).mpl_ms_match_qt_view
    d=ps.to_dict();d["mpl_ms_match_qt_view"]=False
    assert not PlotSettings.from_dict(d).mpl_ms_match_qt_view
    # Older JSON settings files must still load.
    del d["mpl_ms_match_qt_view"]
    assert PlotSettings.from_dict(d).mpl_ms_match_qt_view


def test_mpl_ring_is_offset_above_measured_apex_and_not_filled():
    fig,ax=plt.subplots(figsize=(7,4),dpi=180)
    try:
        ax.plot([120,143,161,180],[0,9000,18000,0])
        callout=ms_peak_callout(ax,161,18000,"#D23C35")
        assert isinstance(callout,AnnotationBbox)
        assert callout.xy==(161,18000)
        circle=callout.offsetbox.get_children()[0]
        assert not circle.get_fill()
        fig.canvas.draw()
        r=callout.get_window_extent(fig.canvas.get_renderer())
        apex_y=ax.transData.transform((161,18000))[1]
        # Ring's center lies above the peak tip, not covering the highest pixel.
        assert r.y0 > apex_y
    finally:
        plt.close(fig)


def test_mpl_labels_keep_mz_horizontal_alignment_at_300dpi(tmp_path):
    fig,ax=plt.subplots(figsize=(9,5.5),dpi=300)
    try:
        mz=np.linspace(70,680,4200)
        spectrum=sum(ampl*np.exp(-.5*((mz-x)/w)**2) for x,ampl,w in
                     [(86.2,100000,.35),(102.2,68000,.33),(115.2,30000,.4),
                      (127.2,44000,.4),(143.1,12000,.55),(161.1,18000,.44),
                      (173.1,11000,.50),(202.2,11500,.5),(231.1,9000,.6),
                      (302.2,6500,.6)])
        ax.plot(mz,spectrum,lw=1.2,color="#4C78A8")
        ax.set_xlim(65,670);ax.set_ylim(-2000,130000)
        ring=ms_peak_callout(ax,161.1,18000,"#DD3333")
        ax._lcms_marker_obstacles=[ring]
        annotations=[]
        for xx,yy,text,is_manual in (
            (143.1,12000,"Test\n143.1000",True),
            (161.1,18000,"Test 2\n161.1000",True),
            (86.2,100000,"86.2000",False),
            (102.2,68000,"102.2000",False),
            (115.2,30000,"115.2000",False),
            (127.2,44000,"127.2000",False),
            (173.1,11000,"173.1000",False),
            (202.2,11500,"202.2000",False),
        ):
            artist=ax.annotate(text,xy=(xx,yy),xytext=(0,8),
                    textcoords="offset pixels",ha="center",va="bottom",
                    color="#DD3333" if is_manual else "#444444",fontsize=9)
            artist._lcms_has_circle=is_manual
            annotations.append((artist,xx,yy,False,is_manual))
        ax._lcms_peak_obstacles=[(86.2,100000),(102.2,68000),(115.2,30000),
                                (127.2,44000),(143.1,12000),(161.1,18000)]
        fig.tight_layout()
        apply_ms_label_layout(ax,annotations)
        fig.savefig(tmp_path/"ms_300dpi.png",dpi=300)
        fig.canvas.draw()
        rnd=fig.canvas.get_renderer()
        for artist,xx,yy,_,_ in annotations:
            if not artist.get_visible():continue
            rect=artist.get_window_extent(rnd)
            peak_px=ax.transData.transform((xx,yy))[0]
            assert (rect.x0+rect.x1)/2 == pytest.approx(peak_px,abs=1.5), text
        assert ring.xy[0]==161.1
        ring_box=ring.get_window_extent(rnd)
        for artist,xx,yy,_,_ in annotations:
            if artist.get_visible():
                box=artist.get_window_extent(rnd)
                assert not box.overlaps(ring_box), f"{artist.get_text()} blocks the 161.1 annotation ring"
        assert (tmp_path/"ms_300dpi.png").stat().st_size>20_000
    finally:
        plt.close(fig)
