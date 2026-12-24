"""Windows/Spyder Qt smoke check for connected MS callouts, no instrument files.

Run from Anaconda Prompt with the existing Analysis Engines interpreter:
    python tools/check_v613_callouts_windows.py

Qt offscreen prevents a pop-up; PNG/SVG outputs are saved under
release/v613_annotation_smoke for direct visual comparison.
"""
from __future__ import annotations

import os
from pathlib import Path
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
from PySide6 import QtCore, QtWidgets

from lcms_toolkit.gui.main_window import MainWindow
from lcms_toolkit.core.models import PeakAnnotation
from lcms_toolkit.processing.aggregate import AggregatedSpectrum
from lcms_toolkit.plotting.qt_export import export_visible_qt_plot
from lcms_toolkit.plotting.annotation_callouts import ring_segment_offsets


def main():
    out=ROOT / "release" / "v613_annotation_smoke"
    out.mkdir(parents=True,exist_ok=True)
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w=MainWindow()
    w.resize(1450, 800)
    w.show()
    app.processEvents()
    x=np.linspace(65,670,22000)
    ys=np.zeros_like(x)
    peaks=[(86.2,101000,.25),(102.2,70000,.35),(115.2,32000,.4),
           (127.2,41000,.45),(143.1,11000,.4),(161.1,19000,.55),
           (173.1,9000,.4),(202.2,9000,.5),(231.1,9000,.6)]
    for m,a,sigma in peaks:
        ys+=a*np.exp(-.5*((x-m)/sigma)**2)
    w.data_mode="MS"
    w.spectrum=AggregatedSpectrum(x,ys,"synthetic",1,(0,0))
    w.annotations=[
      PeakAnnotation(86.2,101000,label="test2",marker="circle",source_key=""),
      PeakAnnotation(161.1,19000,label="test",marker="circle",source_key=""),
    ]
    w.auto_peak_labels_check.setChecked(True)
    w._draw_spectrum(reset_view=False)
    w.view_box.setRange(xRange=(65,670), yRange=(-1500,130000), padding=0)
    app.processEvents();w._redraw_auto_peak_labels();app.processEvents()

    def check():
        for a in w.annotations:
            ring,label=w._annotation_graphics[a.annotation_id]
            assert ring is not None and label is not None
            assert abs(label.pos().x()-a.mz)<1e-6, "Annotation X moved away from true m/z"
            assert a.annotation_id in w._annotation_callout_stems
            curve=w._annotation_callout_stems[a.annotation_id]
            xx,yy=curve.getData()
            assert len(xx)>=2 and np.allclose(xx[np.isfinite(xx)],a.mz)
            assert abs(yy[0]-a.intensity)<1e-4, "Stem does not start at measured peak tip"
            assert yy[1]>yy[0], "Stem is not pointing ABOVE the peak"
            # No leader is permitted to run through the hollow ring center.
            upper,lower=ring_segment_offsets()
            py=w.view_box.mapViewToScene(QtCore.QPointF(a.mz,a.intensity))
            end=w.view_box.mapViewToScene(QtCore.QPointF(a.mz,float(yy[1])))
            assert abs((py.y()-end.y())-lower)<3, "Stem gap incorrect"
        print("PASS connected markers and original mass X positions")

    check()
    for ext in ("png","svg"):
        path=out/f"connected_ms_callouts.{ext}"
        export_visible_qt_plot(w.plot,path,ms_trace=w._spectrum_curve,width_inches=9,dpi=300)
        assert path.exists() and path.stat().st_size>5000
        print("Exported",path)
    # Regression: Y zoom must not disconnect the annotation stems.
    w.view_box.setRange(yRange=(-2000,220000),padding=0)
    app.processEvents();w._redraw_auto_peak_labels();app.processEvents()
    check()
    w.close()
    print("PASS; visually check the PNG and SVG under",out)

if __name__ == "__main__":
    main()
