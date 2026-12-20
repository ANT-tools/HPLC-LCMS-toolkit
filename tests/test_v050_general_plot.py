from pathlib import Path
import numpy as np

from lcms_toolkit.io.tabular import load_tabular_file
from lcms_toolkit.processing.general_plot import GeneralTrace, normalize_trace, subtract_trace, smooth_trace


def test_generic_csv_header_and_numeric_columns(tmp_path):
    p=tmp_path/'data.csv';p.write_text('time,a,b,label\n0,1,3,x\n1,2,5,y\n2,4,7,z\n',encoding='utf-8')
    ds=load_tabular_file(p)
    assert ds.numeric_columns == ['time','a','b']
    assert list(ds.frame['label']) == ['x','y','z']


def test_headerless_utf16_tab(tmp_path):
    p=tmp_path/'legacy.CSV';p.write_text('0\t1\n1\t2\n2\t3\n',encoding='utf-16')
    ds=load_tabular_file(p)
    assert ds.numeric_columns == ['Column 1','Column 2']
    assert len(ds.frame)==3


def test_reference_subtraction_interpolates():
    sample=GeneralTrace('sample',np.array([0.,1.,2.]),np.array([5.,7.,9.]),'x','y')
    ref=GeneralTrace('blank',np.array([0.,2.]),np.array([1.,3.]),'x','y')
    out=subtract_trace(sample,ref)
    assert np.allclose(out.y,[4.,5.,6.])
    assert out.derived and 'Subtract reference' in out.processing[-1]


def test_normalization_display_only():
    y=np.array([1.,2.,4.]);out=normalize_trace(y,'Maximum to 100%')
    assert np.allclose(out,[25.,50.,100.])
    assert np.allclose(y,[1.,2.,4.])


def test_moving_average_smoothing_is_derived():
    tr=GeneralTrace('raw',np.arange(9.),np.array([0,0,0,9,0,0,0,0,0],float),'x','y')
    out=smooth_trace(tr,'Moving average',window=3)
    assert out.derived
    assert out.y.max() < tr.y.max()
    assert np.allclose(tr.y,[0,0,0,9,0,0,0,0,0])
