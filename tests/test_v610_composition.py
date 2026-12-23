"""v6.1 compositional plotting and reproducibility regression tests."""
from __future__ import annotations

import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from lcms_toolkit.processing.composition import (
    build_composition, infer_glycine_residues, plot_composition,
    export_composition, export_metadata, MODE_RESIDUE_WEIGHTED,
    MODE_RESIDUE_EQUIVALENTS, MODE_MOLECULAR,
)
from lcms_toolkit.session.project import save_project, load_project
from lcms_toolkit.plotting.settings import PlotSettings


def test_residue_inference_glycine_and_amides_and_dkp():
    expected = {"Gly":1,"GLY2":2,"Gly₃":3,"Gly_4":4,
                "Gly-NH2":1,"Gly2-NH2":2,"Gly3-NH2":3,"DKP":2}
    for k,v in expected.items():
        assert infer_glycine_residues(k)==v
    assert infer_glycine_residues("Mystery compound") is None


def test_residue_weighted_vs_molecular_fractions():
    df = pd.DataFrame({"Cycle":[0,1],"Gly":[3.,1.],"Gly2":[1.,2.]})
    r = build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"])
    assert r.mean.loc[0,"Gly"] == pytest.approx(60)
    assert r.mean.loc[0,"Gly2"] == pytest.approx(40)
    assert r.mean.loc[1,"Gly2"] == pytest.approx(80)
    m = build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"],basis=MODE_MOLECULAR)
    assert m.mean.loc[0,"Gly2"] == pytest.approx(25)
    assert r.residue_counts == {"Gly":1,"Gly2":2}


def test_precomputed_residue_equivalents_not_double_weighted():
    df=pd.DataFrame({"Cycle":[1],"Gly":[60],"Gly2":[40]})
    r=build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"],basis=MODE_RESIDUE_EQUIVALENTS)
    assert r.mean.loc[0,"Gly2"]==pytest.approx(40)


def test_replicate_averaging_and_sd_per_cycle():
    df=pd.DataFrame({
        "Cycle":[1,1,1,2,2,2],
        "Reaction":["R1","R2","R3"]*2,
        "Gly":[80,70,60,50,40,30],
        "Gly2":[20,30,40,50,60,70],
    })
    r=build_composition(df,cycle_column="Cycle",replicate_column="Reaction",
                        species_columns=["Gly","Gly2"],basis=MODE_RESIDUE_EQUIVALENTS)
    assert r.mean.loc[0,"Gly"]==pytest.approx(70)
    assert r.sd.loc[0,"Gly"]==pytest.approx(10)
    assert r.mean.loc[1,"Gly"]==pytest.approx(40)
    assert r.sd.loc[1,"Gly"]==pytest.approx(10)
    assert r.mean["n_replicates"].tolist()==[3,3]
    assert np.allclose(r.mean[["Gly","Gly2"]].sum(axis=1),100)
    assert "Gly SD" in r.export_table().columns
    assert len(r.per_replicate)==6


def test_per_replicate_normalization_before_mean_not_pooled_amounts():
    df=pd.DataFrame({"Cycle":[1,1],"Replicate":["R1","R2"],"Gly":[9,1],"Gly2":[1,9]})
    result=build_composition(df,cycle_column="Cycle",replicate_column="Replicate",
                             species_columns=["Gly","Gly2"],basis=MODE_MOLECULAR)
    assert result.mean.iloc[0]["Gly"]==pytest.approx(50)
    assert result.sd.iloc[0]["Gly"]==pytest.approx(56.56854,rel=1e-5)


def test_non_consecutive_cycles_stay_categorical_and_sort_numeric():
    df=pd.DataFrame({"Cycle":[8,0,2,1],"Gly":[10,100,40,70],"Gly2":[90,0,60,30]})
    r=build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"],basis=MODE_RESIDUE_EQUIVALENTS)
    assert r.cycles==(0,1,2,8)
    fig=plot_composition(r,plot_type="100% stacked bars",show_legend=False)
    try:
        labels=[t.get_text() for t in fig.axes[0].get_xticklabels()]
        assert labels==["0","1","2","8"]
        assert fig.axes[0].get_ylim()==(0,100)
    finally:
        import matplotlib.pyplot as plt
        plt.close(fig)


def test_area_numeric_cycles_uses_actual_cycle_positions():
    df=pd.DataFrame({"Cycle":[0,2,8],"Gly":[100,50,10],"Gly2":[0,50,90]})
    r=build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"],basis=MODE_RESIDUE_EQUIVALENTS)
    fig=plot_composition(r,plot_type="100% stacked area",show_legend=False)
    try:
        assert fig.axes[0].get_xlim()==(0,8)
        assert fig.axes[0].get_ylim()==(0,100)
    finally:
        import matplotlib.pyplot as plt
        plt.close(fig)


def test_area_rejects_nonnumeric_cycles():
    df=pd.DataFrame({"Cycle":["First","Second"],"Gly":[70,40],"Gly2":[30,60]})
    r=build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"],basis=MODE_RESIDUE_EQUIVALENTS)
    with pytest.raises(ValueError,match="numeric cycle"):
        plot_composition(r,plot_type="100% stacked area")


@pytest.mark.parametrize("values", [[4,-1], [4, np.nan], [0,0], [4,np.inf]])
def test_bad_values_rejected(values):
    df=pd.DataFrame({"Cycle":[0],"Gly":[values[0]],"Gly2":[values[1]]})
    with pytest.raises(ValueError):
        build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"])


def test_unknown_species_requires_explicit_residue_count():
    df=pd.DataFrame({"Cycle":[0],"Gly":[2],"X_unknown":[3]})
    with pytest.raises(ValueError,match="Supply"):
        build_composition(df,cycle_column="Cycle",species_columns=["Gly","X_unknown"])
    r=build_composition(df,cycle_column="Cycle",species_columns=["Gly","X_unknown"],
                        residue_counts={"Gly":1,"X_unknown":5})
    assert r.residue_counts["X_unknown"]==5


def test_duplicate_cycle_replicate_rejected():
    df=pd.DataFrame({"Cycle":[1,1],"Replicate":["R1","R1"],"Gly":[2,3]})
    with pytest.raises(ValueError,match="Duplicate"):
        build_composition(df,cycle_column="Cycle",replicate_column="Replicate",species_columns=["Gly"])


def test_one_reaction_sd_missing_not_zero():
    df=pd.DataFrame({"Cycle":[0,1],"Gly":[5,3],"Gly2":[5,7]})
    r=build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"])
    assert np.isnan(r.sd["Gly"].to_numpy()).all()
    assert r.mean["n_replicates"].tolist()==[1,1]


def test_figure_export_and_companion_metadata(tmp_path):
    df=pd.DataFrame({"Cycle":[0,1,2],"Gly":[100,60,40],"Gly2":[0,40,60]})
    r=build_composition(df,cycle_column="Cycle",species_columns=["Gly","Gly2"])
    dest=export_composition(r,tmp_path/"test.svg",plot_type="100% stacked bars")
    assert dest.exists() and "<svg" in dest.read_text(encoding="utf-8")[:1000]
    assert (tmp_path/"test_mean_sd.csv").exists()
    assert (tmp_path/"test_by_replicate.csv").exists()
    md=export_metadata(r,dest,{"plot_type":"100% stacked bars"},"example.csv")
    assert json.loads(md.read_text())["residue_counts"]["Gly2"]==2


def test_composition_builder_state_in_session(tmp_path):
    state={"composition_state":{"dataset_source":"test.csv","basis":MODE_RESIDUE_WEIGHTED,
                                 "residue_counts":{"Gly":1,"Gly2":2},
                                 "selected_species":["Gly","Gly2"],"kind":"100% stacked area"}}
    session=save_project(tmp_path/"analysis.hplcms",plot_settings=PlotSettings(),ui_state=state)
    with zipfile.ZipFile(session) as z:
        assert "session.json" in z.namelist()
    reloaded=load_project(session)
    assert reloaded.ui_state["composition_state"]==state["composition_state"]


def test_molecular_fractions_allow_unknown_species_without_residue_weights():
    df = pd.DataFrame({"Cycle": [0], "UnknownA": [4], "UnknownB": [6]})
    r = build_composition(df, cycle_column="Cycle", species_columns=["UnknownA", "UnknownB"],
                          basis=MODE_MOLECULAR)
    assert r.mean.loc[0, "UnknownA"] == pytest.approx(40)


def test_composition_gui_hook_and_session_field_static():
    # Compile-time/static check is useful on CI images where PySide6 is not installed.
    root = Path(__file__).resolve().parents[1]
    text = (root / "src/lcms_toolkit/gui/main_window.py").read_text(encoding="utf-8")
    assert "self.general_composition_btn.clicked.connect(self._open_composition_dialog)" in text
    assert "composition_state=self._composition_state" in text
    assert 'self._composition_state = dict(st.get("composition_state", {}))' in text


def test_empty_cycle_disallowed():
    df = pd.DataFrame({"Cycle": [None], "Gly": [1]})
    with pytest.raises(ValueError, match="Cycle labels"):
        build_composition(df, cycle_column="Cycle", species_columns=["Gly"])


def test_molecular_fraction_mode_does_not_require_nonzero_count():
    frame = pd.DataFrame({"Cycle":[1], "NonGlyA":[5], "NonGlyB":[5]})
    result = build_composition(frame, cycle_column="Cycle", species_columns=["NonGlyA", "NonGlyB"],
                               residue_counts={"NonGlyA":0, "NonGlyB":0},basis=MODE_MOLECULAR)
    assert result.mean.loc[0, "NonGlyA"] == pytest.approx(50)


def test_composition_only_loaded_table_roundtrips_without_trace(tmp_path):
    from lcms_toolkit.io.tabular import TabularDataset
    raw = pd.DataFrame({"Cycle":[0,1],"Gly":[100,50],"Gly2":[0,50]})
    ds = TabularDataset(name="NMR fractions", source_path=tmp_path / "NMR.csv",
                        frame=raw, delimiter=",", encoding="utf-8")
    state = {"composition_state":{"dataset_name":"NMR fractions", "selected_species":["Gly","Gly2"]}}
    location = save_project(tmp_path / "demo.hplcms", general_datasets=[ds],
                            general_traces=[], ui_state=state)
    loaded = load_project(location)
    assert len(loaded.general_datasets)==1
    pd.testing.assert_frame_equal(loaded.general_datasets[0].frame, raw)
    assert loaded.ui_state["composition_state"]["dataset_name"]=="NMR fractions"


def test_session_prompt_includes_dataset_only_workspaces():
    root=Path(__file__).resolve().parents[1]
    content=(root / "src/lcms_toolkit/gui/main_window.py").read_text(encoding="utf-8")
    assert "self._session_dirty and (self.sequence is not None or self.general_traces or self.general_datasets)" in content
