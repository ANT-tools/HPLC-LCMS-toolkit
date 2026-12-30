"""v6.1.7 regressions: incremental lossless saves, recovery, and IDE lifecycle."""
from __future__ import annotations

import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
import pytest

from lcms_toolkit.core.models import MassScan, MSChannel, Injection, Sequence
from lcms_toolkit.io.tabular import TabularDataset
from lcms_toolkit.processing.general_plot import GeneralTrace
from lcms_toolkit.session.project import save_project, load_project


def _science_data(tmp_path, n=6000):
    source=tmp_path/'Gly1.D'
    source.mkdir(exist_ok=True)
    # Nontrivial signal to check lossless binary fidelity, including small
    # intensities. Arrays must not be demoted to float32.
    mz=np.linspace(75.01, 1700.99, n, dtype=np.float64)
    intensity=1.19e6*np.exp(-((mz-180.3)/14.0)**2)+np.sin(mz)*.07
    scans=(MassScan(0.,mz,intensity), MassScan(0.1,mz+.01,intensity*1.021))
    channel=MSChannel('MS','positive',scans,source)
    seq=Sequence('Glycine',source,[Injection('Gly1','Gly1',source,channels={'positive':channel})])
    xy=GeneralTrace(name='Conversion',x=np.array([0,1,2,3],float),y=np.array([0,12.3,35.7,62.5],float),
                    x_label='Cycle',y_label='Conversion (%)')
    table=TabularDataset('Glycine NMR',tmp_path/'results.csv',frame=pd.DataFrame({'Cycle':[0,1,2,3],
                  'R1':[0.,12.,34.,60.],'R2':[0.,15.,36.,63.],'R3':[0.,10.,37.,64.]}),
                         delimiter=',',encoding='utf-8')
    return seq,xy,table


def test_incremental_manifest_small_and_lossless_without_sources(tmp_path):
    seq,tr,table=_science_data(tmp_path)
    saved=save_project(tmp_path/'experiment.hplcms',sequence=seq,general_traces=[tr],
          general_datasets=[table],storage='incremental',ui_state={'plot_range':[[75,1000],[0,1e6]]})
    assert saved.stat().st_size < 10000
    assets=tmp_path/'experiment.assets'
    assert assets.is_dir() and len(list(assets.iterdir())) >= 5
    with zipfile.ZipFile(saved) as z:
        manifest=json.loads(z.read('session.json'))
        assert manifest['format_version']==2
        assert manifest['asset_directory']=='experiment.assets'
        assert not any(name.startswith('arrays/') for name in z.namelist())
    seq.source.rmdir()
    restored=load_project(saved)
    try:
        a=restored.sequence.injections[0].channels['positive'].scans
        for i in range(2):
            np.testing.assert_array_equal(a[i].mz,seq.injections[0].channels['positive'].scans[i].mz)
            np.testing.assert_array_equal(a[i].intensity,seq.injections[0].channels['positive'].scans[i].intensity)
        assert restored.general_traces[0].y.tolist()==[0,12.3,35.7,62.5]
        assert restored.general_datasets[0].frame['R3'].tolist()==[0,10,37,64]
        assert restored.storage_mode=='incremental'
    finally:restored.cleanup()


def test_incremental_autosave_reuses_unchanged_data_and_cache(tmp_path,monkeypatch):
    seq,tr,table=_science_data(tmp_path)
    target=tmp_path/'Glycine.hplcms'
    asset_root=tmp_path/'Glycine.assets'
    save_project(target,sequence=seq,general_traces=[tr],general_datasets=[table],
                 storage='incremental',asset_root=asset_root,ui_state={'n':1})
    before={p.name:(p.stat().st_size,p.stat().st_mtime_ns) for p in asset_root.iterdir()}
    assert len(before)>2
    # If the channel cache is working, a subsequent autosave never needs to
    # concatenate unchanged mass scans, even for a source with many scans.
    original=np.concatenate
    def forbidden(*args,**kwargs):
        raise AssertionError('repacked unchanged MassScan arrays during autosave')
    monkeypatch.setattr(np,'concatenate',forbidden)
    autosave=tmp_path/'Glycine.autosave.hplcms'
    save_project(autosave,sequence=seq,general_traces=[tr],general_datasets=[table],
                 storage='incremental',asset_root=asset_root,ui_state={'n':2})
    monkeypatch.setattr(np,'concatenate',original)
    after={p.name:(p.stat().st_size,p.stat().st_mtime_ns) for p in asset_root.iterdir()}
    assert before==after
    with zipfile.ZipFile(autosave) as z:
        assert json.loads(z.read('session.json'))['asset_directory']=='Glycine.assets'
    loaded=load_project(autosave)
    try: assert loaded.ui_state['n']==2
    finally:loaded.cleanup()


def test_incremental_remembers_assets_after_reload(tmp_path,monkeypatch):
    seq,tr,table=_science_data(tmp_path)
    main=tmp_path/'resume.hplcms'
    save_project(main,sequence=seq,storage='incremental')
    project=load_project(main)
    try:
        monkeypatch.setattr(np,'concatenate',lambda *a,**kw: (_ for _ in ()).throw(AssertionError('repacked loaded session')))
        save_project(main,sequence=project.sequence,storage='incremental',ui_state={'changed':'only labels'})
        assert load_project(main).ui_state['changed']=='only labels'
    finally:project.cleanup()


def test_incremental_does_not_allow_wrong_external_assets(tmp_path):
    seq,_,_=_science_data(tmp_path)
    target=save_project(tmp_path/'job.hplcms',sequence=seq,storage='incremental')
    directory=tmp_path/'job.assets'
    victim=next(x for x in directory.iterdir() if x.suffix=='.z')
    victim.write_bytes(b'corrupt')
    with pytest.raises((ValueError,Exception)):
        load_project(target)
    assert target.exists()


def test_missing_companion_files_produce_actionable_error(tmp_path):
    seq,_,_=_science_data(tmp_path)
    target=save_project(tmp_path/'job.hplcms',sequence=seq,storage='incremental')
    for asset in (tmp_path/'job.assets').iterdir():asset.unlink()
    with pytest.raises(FileNotFoundError,match='Keep the session'):
        load_project(target)


def test_malicious_incremental_directory_is_rejected(tmp_path):
    p=tmp_path/'unsafe.hplcms'
    with zipfile.ZipFile(p,'w') as z:
        z.writestr('session.json',json.dumps({'format':'HPLC-LCMS-Toolkit session',
             'format_version':2,'asset_directory':'../../secrets.assets'}))
    with pytest.raises(ValueError,match='Invalid incremental'):
        load_project(p)


def test_embedded_v1_mode_still_loads_without_sidecar(tmp_path):
    seq,_,_=_science_data(tmp_path)
    target=save_project(tmp_path/'independent.hplcms',sequence=seq)
    with zipfile.ZipFile(target) as z:
        assert json.loads(z.read('session.json'))['format_version']==1
    assert not (tmp_path/'independent.assets').exists()
    loaded=load_project(target)
    try:
        assert loaded.sequence.injections[0].channels['positive'].scan_count==2
        assert loaded.storage_mode=='embedded'
    finally:loaded.cleanup()


def test_invalid_storage_and_portability_interlock(tmp_path):
    with pytest.raises(ValueError,match='Unsupported'):
        save_project(tmp_path/'s.hplcms',storage='nonsense')
    with pytest.raises(ValueError,match='Portable'):
        save_project(tmp_path/'s.hplcms',storage='incremental',include_originals=True)


def test_qt_lifecycle_and_background_save_source_wiring():
    root=Path(__file__).resolve().parents[1]/'src'/'lcms_toolkit'
    app=(root/'app.py').read_text()
    gui=(root/'gui'/'main_window.py').read_text()
    assert 'shell.enable_gui("qt")' in app
    assert 'if shell is not None:\n        return 0' in app
    assert 'app.processEvents()' not in app
    assert 'setQuitOnLastWindowClosed(shell is None)' in app
    assert 'self._session_save_worker' in gui
    assert 'worker=_FunctionWorker(save_project,path,**snapshot,' in gui
    assert 'self._session_revision > self._autosaved_revision' in gui
    assert 'if self._loading or self._workers:' in gui


def test_app_lifecycle_with_host_stub(monkeypatch):
    """Exercise repeated launches without requiring PySide6 in Linux CI.

    This checks app-level ownership logic, not Qt's native C++ destruction.
    A separate live Windows/Spyder check is still required.
    """
    import importlib.util
    import sys
    import types
    app_file=Path(__file__).resolve().parents[1]/'src'/'lcms_toolkit'/'app.py'
    qtp=types.ModuleType('PySide6')
    qtcore=types.SimpleNamespace(Qt=types.SimpleNamespace(WidgetAttribute=types.SimpleNamespace(WA_DeleteOnClose=1)))
    class DummySignal:
        def __init__(self):self.handlers=[]
        def connect(self,cb):self.handlers.append(cb)
        def emit(self):
            for cb in self.handlers:cb()
    class DummyWindow:
        def __init__(self):self.destroyed=DummySignal();self.visible=False;self.deleted=False
        def setAttribute(self,*args):pass
        def show(self):self.visible=True
        def raise_(self):pass
        def activateWindow(self):pass
        def isVisible(self):return self.visible
        def close(self):self.visible=False;return True
        def deleteLater(self):self.deleted=True;self.destroyed.emit()
    class DummyApp:
        singleton=None
        def __init__(self,args):self.exec_calls=0;DummyApp.singleton=self
        @classmethod
        def instance(cls):return cls.singleton
        def setApplicationName(self,name):pass
        def setStyle(self,style):pass
        def setQuitOnLastWindowClosed(self,value):self.quit_with_window=value
        def exec(self):self.exec_calls+=1;return 9
    qtwidgets=types.SimpleNamespace(QApplication=DummyApp)
    qtp.QtCore=qtcore;qtp.QtWidgets=qtwidgets
    fake_gui=types.ModuleType('lcms_toolkit.gui.main_window')
    fake_gui.MainWindow=DummyWindow
    monkeypatch.setitem(sys.modules,'PySide6',qtp)
    monkeypatch.setitem(sys.modules,'lcms_toolkit.gui.main_window',fake_gui)
    spec=importlib.util.spec_from_file_location('lcms_toolkit_app_stub_v617',app_file)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    class Shell:
        def __init__(self):self.gui=[]
        def enable_gui(self,name):self.gui.append(name)
    shell=Shell()
    module._interactive_shell=lambda:shell
    assert module.main()==0
    first=module._WINDOW_REF
    assert first.isVisible()
    assert module.main()==0
    assert module._WINDOW_REF is first  # don't replace visible work
    assert first.close()
    assert module.main()==0
    assert first.deleted
    second=module._WINDOW_REF
    assert second is not first and second.isVisible()
    assert shell.gui==['qt','qt','qt']
    assert DummyApp.singleton.exec_calls==0
    assert DummyApp.singleton.quit_with_window is False
    assert second.close()
    module._interactive_shell=lambda:None
    assert module.main()==9
    assert DummyApp.singleton.exec_calls==1
    assert DummyApp.singleton.quit_with_window is True
