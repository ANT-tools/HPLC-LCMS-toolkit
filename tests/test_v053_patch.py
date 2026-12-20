from pathlib import Path
import numpy as np

from lcms_toolkit.io.tabular import load_tabular_files
from lcms_toolkit.processing.general_plot import GeneralTrace, subtract_trace


def test_multiple_tabular_files_load_together(tmp_path):
    a=tmp_path/'a.dpt'; b=tmp_path/'b.dpt'
    a.write_text('0,5\n1,7\n2,9\n',encoding='utf-8')
    b.write_text('0,1\n2,3\n',encoding='utf-8')
    data=load_tabular_files([a,b])
    assert [d.name for d in data] == ['a','b']
    assert all(d.numeric_columns == ['Column 1','Column 2'] for d in data)


def test_cross_file_reference_subtraction_remains_supported():
    sample=GeneralTrace('sample',np.array([0.,1.,2.]),np.array([5.,7.,9.]),'x','signal',source='sample.csv')
    blank=GeneralTrace('blank',np.array([0.,2.]),np.array([1.,3.]),'x','signal',source='blank.csv')
    out=subtract_trace(sample,blank)
    assert np.allclose(out.y,[4.,5.,6.])
    assert out.derived


def test_spyder_launcher_does_not_raise_systemexit():
    root=Path(__file__).resolve().parents[1]
    launcher=(root/'run_gui.py').read_text(encoding='utf-8')
    app=(root/'src/lcms_toolkit/app.py').read_text(encoding='utf-8')
    assert 'raise SystemExit(' not in launcher
    assert 'QApplication.instance()' in app
    assert '_APP_REF' in app and '_WINDOW_REF' in app


def test_general_overlay_uses_plot_setting_axis_labels():
    root=Path(__file__).resolve().parents[1]
    source=(root/'src/lcms_toolkit/gui/main_window.py').read_text(encoding='utf-8')
    assert 'self.plot_settings.xlabel or traces[0][0].x_label' in source
    assert 'self.plot_settings.ylabel or traces[0][0].y_label' in source
    assert 'registry of every loaded dataset' in source
