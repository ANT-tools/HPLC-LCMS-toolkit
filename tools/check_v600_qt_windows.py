"""Minimal interactive Windows Qt session/error-bar smoke test.

Run with the existing Analysis Engines environment from the extracted source
folder: python tools/check_v600_qt_windows.py
Creates only SYNTHETIC data; no confidential measurements.
"""
from pathlib import Path
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import numpy as np
from PySide6.QtWidgets import QApplication
from lcms_toolkit.gui.main_window import MainWindow
from lcms_toolkit.processing.general_plot import GeneralTrace
from lcms_toolkit.processing.uncertainty import from_replicates
from lcms_toolkit.session.project import save_project,load_project
from lcms_toolkit.plotting.qt_export import export_visible_qt_plot


def main():
    app=QApplication.instance() or QApplication([])
    w=MainWindow()
    x=np.linspace(0,10,50)
    w.general_traces=[GeneralTrace('Replicate A',x,np.sin(x), 'Time','Response'),
                      GeneralTrace('Replicate B',x,np.sin(x)+.15,'Time','Response')]
    mean=from_replicates(w.general_traces,statistic='SD',display='Bars')
    w.general_traces.append(mean)
    w.data_mode='GENERAL'
    w.ms_controls.setVisible(False);w.hplc_controls.setVisible(False);w.oligo_box.setVisible(False)
    w.general_controls.setVisible(True)
    w._refresh_general_trace_list()
    w.show();app.processEvents();w._draw_general(reset_view=True);app.processEvents()
    with tempfile.TemporaryDirectory() as folder:
        folder=Path(folder)
        project=save_project(folder/'test.hplcms',general_traces=w.general_traces,plot_settings=w.plot_settings,
                             ui_state=w._session_ui_state())
        loaded=load_project(project)
        try:
            assert len(loaded.general_traces)==3
            assert loaded.general_traces[-1].error_display=='Bars'
        finally:loaded.cleanup()
        svg=folder/'qt-bars.svg';png=folder/'qt-bars.png'
        export_visible_qt_plot(w.plot,svg,width_inches=9.0,dpi=600)
        export_visible_qt_plot(w.plot,png,width_inches=9.0,dpi=600)
        assert svg.stat().st_size>1000 and png.stat().st_size>1000
        print('PASS: GUI opened; synthetic error bars drawn; session reloaded; Qt PNG/SVG exported.')
        print('Try File → Save session and General Plot → Error bars / bands… with your own data.')
    w._session_dirty=False
    w.close()

if __name__=='__main__':main()
