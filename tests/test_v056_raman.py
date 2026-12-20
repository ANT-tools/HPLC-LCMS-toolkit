from pathlib import Path
import numpy as np
import pytest
from lcms_toolkit.processing.general_plot import GeneralTrace
from lcms_toolkit.processing.baseline import estimate_baseline, correct_baseline
from lcms_toolkit.io.tabular import load_tabular_file
from lcms_toolkit.io.renishaw_wdf import read_single_wdf


def test_baseline_x_descending_and_y_preservation():
    x = np.linspace(100, 1500, 1021)
    true = 15 + 0.007*x + 0.000002 * (x-700)**2
    peaks = 100*np.exp(-((x-440)/12)**2) + 65*np.exp(-((x-910)/25)**2)
    y = true + peaks
    before = y.copy()
    descending = estimate_baseline(x[::-1],y[::-1],lam=1e6,asymmetry=.001)
    assert np.isfinite(descending).all()
    assert np.array_equal(y,before)
    assert np.median(np.abs(descending[::-1]-true)) < 4.0
    raw = GeneralTrace(name='synthetic',x=x[::-1],y=y[::-1],x_label='shift',y_label='counts')
    base,corrected=correct_baseline(raw,lam=1e6,asymmetry=.001)
    assert np.allclose(raw.y,base.y+corrected.y)
    assert not base.visible and corrected.visible and raw.visible
    assert base.derived and corrected.derived
    assert 'lambda=' in corrected.processing[-1]


def test_baseline_irregular_x_and_nan():
    x=np.cumsum(np.linspace(0.8,1.3,150))
    y=2 + .02*x + 10*np.exp(-((x-70)/4)**2)
    y[20:22]=np.nan
    base=estimate_baseline(x,y,lam=1e5)
    assert np.isfinite(base).all()
    tr=GeneralTrace('gaps',x,y,'x','y')
    _,corrected=correct_baseline(tr)
    assert np.isnan(corrected.y[20:22]).all()


def test_invalid_duplicate_x():
    with pytest.raises(ValueError,match='duplicate'):
        estimate_baseline(np.array([1,2,3,4,4,5,6]),np.arange(7))


def test_rolling_baseline():
    x=np.arange(100,dtype=float)
    base=estimate_baseline(x,np.ones(100)*10,method='Rolling percentile',window=21)
    assert np.allclose(base,10)


def test_synthetic_wdf_txt_match(tmp_path):
    import struct
    n = 23
    x = np.linspace(1800, 300, n).astype('<f4')
    y = (8 + np.exp(-((x - 470) / 50)**2)*30).astype('<f4')
    header = bytearray(512)
    header[:4] = b'WDF1'
    struct.pack_into('<Q',header,8,512)
    struct.pack_into('<I',header,60,n)
    struct.pack_into('<Q',header,64,1)
    datablk=struct.pack('<4sIQ',b'DATA',0,16+4*n)+y.tobytes()
    xblk=struct.pack('<4sIQII',b'XLST',0,24+4*n,1,1)+x.tobytes()
    wdf=tmp_path/'synthetic.wdf';wdf.write_bytes(header+datablk+xblk)
    txt=tmp_path/'synthetic.txt'
    txt.write_text('#Wave\t\t#Intensity\n'+'\n'.join(f'{u:.6f}\t{v:.6f}' for u,v in zip(x,y))+'\n')
    a,b=read_single_wdf(wdf)
    assert np.allclose(a,x) and np.allclose(b,y)
    table=load_tabular_file(wdf)
    assert table.frame.shape == (n,2)
    tabtxt=load_tabular_file(txt)
    assert tabtxt.numeric_columns == ['Raman shift (cm^-1)', 'Intensity']
    assert np.max(abs(tabtxt.frame.iloc[:,0].to_numpy()-a)) < 1e-5
    assert np.max(abs(tabtxt.frame.iloc[:,1].to_numpy()-b)) < 1e-5


def test_missing_and_non_wdf(tmp_path):
    p=tmp_path/'fake.wdf';p.write_bytes(b'hello')
    with pytest.raises(ValueError,match='not a recognized'):
        load_tabular_file(p)
