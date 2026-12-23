"""v6.0 model/serializer regression tests; GUI integration needs Windows Qt."""
from __future__ import annotations

from pathlib import Path
import json
import zipfile

import numpy as np
import pandas as pd
import pytest
from matplotlib.figure import Figure

from lcms_toolkit.core.models import (Sequence, Injection, MSChannel, MassScan,
    ChromatogramDataset, OverlayTrace, PeakAnnotation)
from lcms_toolkit.io.tabular import TabularDataset
from lcms_toolkit.plotting.settings import PlotSettings
from lcms_toolkit.processing.general_plot import GeneralTrace, normalize_trace
from lcms_toolkit.processing.uncertainty import (with_errors, constant_errors,
    from_replicates, present_errors, draw_mpl_errors)
from lcms_toolkit.session.project import save_project, load_project
from lcms_toolkit.chemistry.formula import molecule_from_formula


def tr(y=(5., 9., 13.), name="trace"):
    return GeneralTrace(name=name,x=np.array([0.,1.,2.]),y=np.asarray(y),
                        x_label="Time",y_label="Signal")


def test_fixed_and_percent_symmetric_errors_leave_original_unchanged():
    raw=tr()
    a=constant_errors(raw,2.5)
    b=constant_errors(raw,5,kind="Percent")
    assert np.allclose(a.y_error_low,[2.5]*3)
    assert np.allclose(b.y_error_high,np.abs(raw.y)*.05)
    assert raw.y_error_low is None
    assert np.array_equal(a.y,raw.y)


def test_asymmetric_xy_errors_reject_negative_or_wrong_length():
    x=tr()
    y=with_errors(x,y_low=[1,2,3],y_high=[2,3,4],x_low=[.5,.1,.2],display="Bars")
    assert y.y_error_high[2]==4
    assert y.x_error_high[0]==.5
    with pytest.raises(ValueError,match="non-negative"):with_errors(x,y_low=[1,-2,3])
    with pytest.raises(ValueError,match="3 values"):with_errors(x,y_low=[1])
    with pytest.raises(ValueError,match="requires Y"):with_errors(x,x_low=[1,1,1],display="Band")


def test_replicates_sd_sem_ci_and_range():
    inp=[tr((4,9,9)),tr((6,11,13)),tr((8,10,17))]
    sd=from_replicates(inp,statistic="SD")
    sem=from_replicates(inp,statistic="SEM")
    ci=from_replicates(inp,statistic="95% CI")
    rng=from_replicates(inp,statistic="Range")
    np.testing.assert_allclose(sd.y,[6,10,13]);np.testing.assert_allclose(sd.y_error_low,[2,1,4])
    np.testing.assert_allclose(sem.y_error_high,sd.y_error_high/np.sqrt(3))
    assert np.all(ci.y_error_high > sem.y_error_high)
    np.testing.assert_allclose(rng.y_error_low,[2,1,4])
    assert all(x.y_error_low is None for x in inp)


def test_replicate_timepoints_not_implicitly_aligned():
    a=tr();b=tr();b.x=b.x+.25
    with pytest.raises(ValueError,match="timepoints"):from_replicates([a,b])
    with pytest.raises(ValueError,match="two"):from_replicates([a])


def test_uncertainty_scales_with_display_normalization_but_not_offset():
    raw=tr(y=(1.,2.,4.))
    t=with_errors(raw,y_low=[.1,.2,.4],y_high=[.2,.3,.5])
    normal=present_errors(t,"Maximum to 100%")
    assert np.allclose(normal['y_low'],[2.5,5,10])
    factor=present_errors(t,"Area to 1")['y_low'][0]/.1
    assert factor == pytest.approx(1/4.5)
    assert t.y_error_low[0]==.1


def test_matplotlib_bar_and_shaded_band(tmp_path):
    import matplotlib
    matplotlib.use('Agg')
    for display in ("Bars","Band"):
        a=with_errors(tr(),y_low=[1,2,1],y_high=[2,1,3],display=display)
        fig=Figure();ax=fig.subplots();ax.plot(a.x,a.y)
        draw_mpl_errors(ax,a,a.y,"None")
        fig.savefig(tmp_path/f"{display}.svg")
        text=(tmp_path/f"{display}.svg").read_text()
        assert len(text)>1000
    assert len(ax.collections)>0


def _sequence(raw_dir):
    raw_dir.mkdir();(raw_dir/"sample.ch").write_bytes(b"synthetic raw detector bytes")
    scan=MassScan(time_min=.2,mz=np.array([101.,50.,199.]),intensity=np.array([12.,1.,7.]),tic=20)
    ch=MSChannel(name="Positive ESI",polarity="positive",scans=(scan,),source_path=raw_dir/"sample.ch")
    chrom=ChromatogramDataset(name="DAD",detector="DAD",time_min=np.array([0,1]),
             channel_labels=("210 nm",),data=np.array([[.5],[.7]]),unit="mAU",source_path=raw_dir/"sample.ch")
    inj=Injection(name="A1",sample_name="A1",path=raw_dir,channels={"positive":ch},chromatograms={"dad":chrom},
                  chromatography_available=True,chromatography_loaded=True)
    return Sequence(name="test",source=raw_dir,injections=[inj])


def test_session_linked_roundtrip_and_numeric_snapshot_without_originals(tmp_path):
    raw=tmp_path/"A1.D"
    seq=_sequence(raw)
    tabpath=tmp_path/"data.csv";tabpath.write_text('t,y,dy\n0,5,0.5\n1,9,1\n2,13,2\n')
    ds=TabularDataset(name="dataset",source_path=tabpath,frame=pd.read_csv(tabpath),delimiter=",",encoding="utf-8")
    trace=with_errors(tr(),y_low=[.5,1,2],display="Band",origin="Instrument column")
    ann=PeakAnnotation(mz=101,intensity=12,label="target",source_key="A1")
    overlay=OverlayTrace(name="overlay",kind="MS",x=np.array([1,2]),y=np.array([3,4]),xlabel="m/z",ylabel="I")
    ps=PlotSettings(title="My plot",qt_export_dpi=600)
    saved=save_project(tmp_path/"analysis",general_traces=[trace],general_datasets=[ds],sequence=seq,
                       annotations=[ann],overlay_traces=[overlay],plot_settings=ps,
                       ui_state={"data_mode":"MS","selected_injection":0,"plot_range":[[20,200],[0,300]]},
                       results_df=pd.DataFrame({"n":[1,2],"status":["detected","possible"]}),
                       molecule=molecule_from_formula("C3H7NO2",name="Alanine"))
    assert saved.name.endswith('.hplcms')
    with zipfile.ZipFile(saved) as f:
        d=json.loads(f.read('session.json'))
        assert d['format_version']==1 and d['source_mode']=="linked"
        assert all(not x.endswith('.pkl') for x in f.namelist())
    # Snapshot must remain reopenable when original raw files are unavailable.
    (raw/"sample.ch").unlink();raw.rmdir();tabpath.unlink()
    state=load_project(saved)
    try:
        assert state.sequence.injections[0].channels['positive'].scans[0].mz.tolist()==[50,101,199]
        assert state.sequence.injections[0].chromatograms['dad'].data[1,0]==.7
        assert state.general_traces[0].error_display=="Band"
        np.testing.assert_allclose(state.general_traces[0].y_error_low,[.5,1,2])
        assert state.general_datasets[0].frame.shape==(3,3)
        assert state.annotations[0].label=="target"
        assert state.overlay_traces[0].y[0]==3
        assert state.plot_settings.title=="My plot"
        assert state.results_df.iloc[0].status=="detected"
        assert state.molecule.formula=="C3H7NO2"
    finally:state.cleanup()


def test_portable_embeds_raw_sources_and_cleans_up(tmp_path):
    raw=tmp_path/"A1.D";seq=_sequence(raw)
    saved=save_project(tmp_path/"full.hplcms",sequence=seq,include_originals=True)
    with zipfile.ZipFile(saved) as f:
        assert any(n.startswith('originals/') and n.endswith('sample.ch') for n in f.namelist())
    (raw/"sample.ch").unlink();raw.rmdir()
    loaded=load_project(saved)
    dest=loaded.sequence.injections[0].path
    assert dest.is_dir() and (dest/"sample.ch").exists()
    loaded.cleanup()
    assert not dest.exists()


def test_invalid_session_rejected_without_executing_code(tmp_path):
    p=tmp_path/"bad.hplcms"
    with zipfile.ZipFile(p,'w') as z:
        z.writestr('session.json',json.dumps({'format':'invalid','format_version':1}))
    with pytest.raises(ValueError,match="Incompatible"):load_project(p)


def test_multiscan_packed_buffers_roundtrip(tmp_path):
    source=tmp_path/'multi.D';source.mkdir()
    scans=(MassScan(0.0,np.array([100,101.]),np.array([10,11.])),
           MassScan(0.5,np.array([50.]),np.array([20.])),
           MassScan(1.0,np.array([75.,90.,120.]),np.array([3.,4.,5.])))
    channel=MSChannel('MS positive','positive',scans,source)
    seq=Sequence(name='Multi',source=source,injections=[Injection('M1','M1',source,channels={'positive':channel})])
    saved=save_project(tmp_path/'packed.hplcms',sequence=seq)
    with zipfile.ZipFile(saved) as f:
        meta=json.loads(f.read('session.json'))
        ch=meta['sequence']['injections'][0]['channels']['positive']
        assert ch['scan_lengths']==[2,1,3]
        assert ch['scan_mz'] in f.namelist()
    restored=load_project(saved)
    try:
        ch=restored.sequence.injections[0].channels['positive']
        assert [s.time_min for s in ch.scans]==[0.,.5,1.]
        assert [len(s.mz) for s in ch.scans]==[2,1,3]
        assert ch.scans[-1].mz.tolist()==[75.,90.,120.]
    finally:restored.cleanup()


def test_oligohunter_result_metadata_restored(tmp_path):
    from lcms_toolkit.analysis.oligohunter import OligoHunterResult
    obj=OligoHunterResult(hits=[],monomer_mass=71.0371,n_min=2,n_max=20,polarity='positive',
                          tolerance=.3,tolerance_unit='Da',monomer_name='Alanine',isotope_matching=False)
    f=save_project(tmp_path/'oligohunter.hplcms',oligo_result=obj)
    loaded=load_project(f)
    try:
        assert loaded.oligo_result.n_max==20
        assert loaded.oligo_result.monomer_name=='Alanine'
        assert loaded.oligo_result.tolerance==.3
    finally:loaded.cleanup()
