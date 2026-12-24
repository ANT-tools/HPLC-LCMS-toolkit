"""Windows/Spyder smoke check for manual MS annotation drag and SVG/PNG export.

Run in the SAME Analysis Engines Python interpreter that launches the toolkit:
    python tools/check_v614_annotation_layers_windows.py

Synthetic signal only. Outputs appear in release/v614_annotation_probe.
"""
from __future__ import annotations
import os
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from PySide6 import QtCore,QtWidgets
import pyqtgraph as pg
from lcms_toolkit.gui.ms_annotation_layer import DraggableMSLabel
from lcms_toolkit.plotting.qt_export import export_visible_qt_plot


def main():
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    p=pg.PlotWidget(background='w',title='SYNTHETIC MS annotation layer drag')
    p.resize(1100,550)
    x=np.linspace(70,250,5000)
    signal=35+np.exp(-((x-86.2)/.12)**2)*120000+np.exp(-((x-102.2)/.19)**2)*70000+np.exp(-((x-143.2)/.26)**2)*17000
    p.plot(x,signal,pen=pg.mkPen('#2768ad',width=1.2))
    p.setLabel('bottom','m/z');p.setLabel('left','Intensity')
    vb=p.getViewBox()
    p.show()
    app.processEvents()
    vb.setRange(xRange=(75,210),yRange=(0,140000),padding=0)
    app.processEvents()
    changes=[]
    label=DraggableMSLabel('Manual label\n143.2000',color='#d62728',anchor=(.5,1),
        view_box=vb,moved=lambda a,b,c:changes.append((a,b,c)))
    p.addItem(label,ignoreBounds=True)
    label.setPos(143.2,22000)
    app.processEvents()
    anchor=vb.mapViewToScene(QtCore.QPointF(143.2,22000))
    target=vb.mapViewToScene(QtCore.QPointF(179,54000))
    class FakeEvent:
        def __init__(self,finish):self.finish=finish
        def button(self):return QtCore.Qt.MouseButton.LeftButton
        def isStart(self):return not self.finish
        def isFinish(self):return self.finish
        def buttonDownScenePos(self):return anchor
        def scenePos(self):return target
        def accept(self):pass
    label.mouseDragEvent(FakeEvent(False))
    label.mouseDragEvent(FakeEvent(True))
    app.processEvents()
    assert changes[-1][2] and abs(label.pos().x()-179)<.05 and abs(label.pos().y()-54000)<100
    out=ROOT/'release'/'v614_annotation_probe';out.mkdir(parents=True,exist_ok=True)
    svg=export_visible_qt_plot(p,out/'manual_drag.svg',width_inches=8,dpi=300,background='#ffffff')
    png=export_visible_qt_plot(p,out/'manual_drag.png',width_inches=8,dpi=300,background='#ffffff')
    assert svg.exists() and png.exists()
    print('PASS: Label moved to',label.pos(),'Qt exports:',svg,png)
    print('Now test actual left-drag in the running application and reload a saved .hplcms session.')
    p.close()


if __name__=='__main__':main()
