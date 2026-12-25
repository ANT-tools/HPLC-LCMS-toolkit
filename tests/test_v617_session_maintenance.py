import json
from pathlib import Path
import zipfile
import numpy as np

from lcms_toolkit.session.project import save_project,load_project
from lcms_toolkit.session.maintenance import inspect_assets
from lcms_toolkit.processing.general_plot import GeneralTrace


def _tr(n):
    return GeneralTrace(name=f't{n}',x=np.arange(5,dtype=float),y=np.arange(5,dtype=float)+n,
                        x_label='Time',y_label='Signal')


def test_cache_maintenance_keeps_assets_referenced_by_autosave(tmp_path):
    main=tmp_path/'Gly1.hplcms'
    autosave=tmp_path/'Gly1.autosave.hplcms'
    root=tmp_path/'Gly1.assets'
    save_project(main,storage='incremental',general_traces=[_tr(1)],asset_root=root)
    first=load_project(main);first.cleanup()
    save_project(autosave,storage='incremental',general_traces=[_tr(2)],asset_root=root)
    info=inspect_assets(main)
    assert info['reclaimable_bytes']==0
    assert len(info['linked_sessions'])==2
    assert info['removed_count']==0
    autosave.unlink()
    planned=inspect_assets(main)
    assert planned['reclaimable_bytes']>0
    cleaned=inspect_assets(main,delete_unused=True)
    assert cleaned['removed_count']>0
    again=load_project(main)
    try:np.testing.assert_array_equal(again.general_traces[0].y,np.arange(5)+1)
    finally:again.cleanup()


def test_incremental_save_overwrites_manifest_atomically(tmp_path):
    p=tmp_path/'test.hplcms'
    save_project(p,storage='incremental',ui_state={'saved':1})
    save_project(p,storage='incremental',ui_state={'saved':2})
    with zipfile.ZipFile(p) as z:assert json.loads(z.read('session.json'))['ui_state']['saved']==2
    assert not list(tmp_path.glob('.*.tmp'))
