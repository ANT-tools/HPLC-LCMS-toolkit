"""v6.1.4: per-spectrum manual label visibility and session regression."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest

from lcms_toolkit.plotting.ms_label_state import (
    mz_token, is_hidden, set_hidden, as_json, from_json
)
from lcms_toolkit.core.models import PeakAnnotation
from lcms_toolkit.session.project import save_project, load_project


def test_hidden_auto_label_keys_are_instrument_precise_and_per_run():
    state = {}
    set_hidden(state, "runA|positive", 143.2, True)
    assert mz_token(143.2) == "143.2000"
    assert is_hidden(state,"runA|positive",143.20004)
    assert not is_hidden(state,"runB|positive",143.2)
    assert not is_hidden(state,"runA|negative",143.2)
    assert not is_hidden(state,"runA|positive",161.1)
    set_hidden(state,"runA|positive",143.20000,False)
    assert not state


def test_hidden_auto_label_json_is_safe_and_sorted():
    state={}
    for v in [161.1, 86.2, 143.2]:set_hidden(state,"ms-source",v,True)
    snap=as_json(state)
    assert snap == {"ms-source": ["143.2000","161.1000","86.2000"]}
    loaded=from_json(snap)
    assert loaded==state
    loaded["ms-source"].add("102.2000")
    assert "102.2000" not in state["ms-source"]
    assert from_json({"A": ["bad", 86.2, float("nan"), "102.2000"]}) == {
        "A": {"86.2000","102.2000"}}
    assert from_json(None)=={}


def test_nonfinite_peak_tokens_rejected():
    for value in [float('nan'),float('inf'),-float('inf')]:
        with pytest.raises(ValueError):mz_token(value)


def test_session_roundtrip_saves_user_dragged_label_and_hidden_auto_peaks(tmp_path):
    original=PeakAnnotation(mz=143.1,intensity=12000,label="Test label",
                            source_key="D:/MS/A1.D|A1|positive",marker="circle",
                            label_x=184.3,label_y=30000)
    path=save_project(tmp_path/"manual_layers.hplcms",
             annotations=[original],ui_state={
                 "hidden_auto_mz":as_json({original.source_key:{mz_token(86.2),mz_token(143.2)}}),
                 "drag_ms_annotation_labels":True,
                 "auto_peaks":True})
    project=load_project(path)
    try:
        assert project.annotations[0].mz==143.1
        assert project.annotations[0].intensity==12000
        assert project.annotations[0].label_x==184.3
        assert project.annotations[0].label_y==30000
        assert is_hidden(from_json(project.ui_state['hidden_auto_mz']),original.source_key,86.2)
        assert project.ui_state['drag_ms_annotation_labels'] is True
    finally:
        if project.extraction_directory is not None:project.extraction_directory.cleanup()


def test_backward_compatible_old_sessions_have_no_hidden_labels(tmp_path):
    path=save_project(tmp_path/"old.hplcms",ui_state={"auto_peaks":True})
    project=load_project(path)
    try:assert from_json(project.ui_state.get("hidden_auto_mz"))=={}
    finally:
        if project.extraction_directory is not None:project.extraction_directory.cleanup()


def test_qt_drag_overlay_can_accept_scene_drag_without_modifying_scientific_peak():
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtCore,QtWidgets
    from lcms_toolkit.gui.ms_annotation_layer import DraggableMSLabel
    import pyqtgraph as pg
    import os
    os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    widget=pg.PlotWidget()
    widget.resize(800,500)
    widget.show()
    app.processEvents()
    vb=widget.getViewBox()
    vb.setRange(xRange=(80,200),yRange=(0,1000),padding=0)
    moved=[]
    item=DraggableMSLabel("143.1",view_box=vb,moved=lambda x,y,done:moved.append((x,y,done)),anchor=(.5,1))
    item.setPos(143.1,500)
    widget.addItem(item)
    app.processEvents()
    # Simulate pyqtgraph MouseDragEvent's scene-coordinate contract.
    initial=vb.mapViewToScene(QtCore.QPointF(143.1,500))
    end=vb.mapViewToScene(QtCore.QPointF(159.0,750))
    class Drag:
        def __init__(self,finish):self.finish=finish;self.accepted=False
        def button(self):return QtCore.Qt.MouseButton.LeftButton
        def isStart(self):return not self.finish
        def isFinish(self):return self.finish
        def buttonDownScenePos(self):return initial
        def scenePos(self):return end
        def accept(self):self.accepted=True
    for finish in (False,True):
        event=Drag(finish)
        item.mouseDragEvent(event)
        assert event.accepted
    assert abs(item.pos().x()-159.0)<.01
    assert abs(item.pos().y()-750.0)<.01
    assert moved[-1][2] is True
    widget.close()
