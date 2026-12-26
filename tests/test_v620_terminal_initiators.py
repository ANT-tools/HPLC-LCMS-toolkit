"""V6.2 terminal initiator/cap regression: do not turn residue counts into masses."""
from pathlib import Path
from dataclasses import asdict
import numpy as np
import pytest

from lcms_toolkit.chemistry.amino_acids import amino_acid_library
from lcms_toolkit.chemistry.formula import formula_masses, oligomer_formula, parse_formula
from lcms_toolkit.chemistry.termini import (terminal_catalogue, terminal_product,
    terminal_series_label, group_from_formula, custom_group,terminal_from_settings)
from lcms_toolkit.core.models import MassScan, MSChannel
from lcms_toolkit.processing.aggregate import aggregate_channel
from lcms_toolkit.analysis.oligohunter import (
    SearchTarget, add_terminals_to_target,run_oligohunter, ion_mz, neutral_oligomer_mass)

GLY=formula_masses('C2H5NO2')[0]
ALA=formula_masses('C3H7NO2')[0]


def test_pyroglutamyl_initiator_is_added_as_one_residue_and_one_water_loss():
    pyro=terminal_catalogue('N')['pyroglu']
    mass,formula,total=terminal_product(GLY,2,base_formula='C2H5NO2',n_term=pyro)
    assert total == 3
    assert formula == 'C9H13N3O5'
    assert mass == pytest.approx(129.04259308399998+2*GLY-2*formula_masses('H2O')[0])
    assert terminal_series_label('Gly',2,n_term=pyro)=='pGlu–Gly₂'


def test_acetyl_cap_is_not_a_new_amino_acid():
    ac=terminal_catalogue('N')['acetyl_cap']
    mass,formula,residues=terminal_product(GLY,2,base_formula='C2H5NO2',n_term=ac)
    assert formula=='C6H10N2O4'
    assert residues==2
    assert mass-formula_masses(oligomer_formula('C2H5NO2',2))[0]==pytest.approx(formula_masses('C2H2O')[0])
    assert terminal_series_label('Gly',2,n_term=ac)=='Ac–Gly₂'


def test_n_acetyl_glycine_block_adds_residue_and_differs_from_direct_acetyl_cap():
    block=terminal_catalogue('N')['nac_gly']
    assert block.formula=='C4H7NO3'
    mass,f,r=terminal_product(GLY,2,base_formula='C2H5NO2',n_term=block)
    assert r==3
    assert f=='C8H13N3O5'
    capped=terminal_product(GLY,2,base_formula='C2H5NO2',n_term=terminal_catalogue('N')['acetyl_cap'])
    assert mass!=capped[0]
    assert mass-capped[0]==pytest.approx(GLY-formula_masses('H2O')[0])


def test_methyl_ester_is_just_ch2_cap_when_modifying_existing_end():
    cap=terminal_catalogue('C')['methyl_ester_cap']
    mass,f,r=terminal_product(GLY,2,base_formula='C2H5NO2',c_term=cap)
    assert f=='C5H10N2O3'
    assert r==2
    assert mass==pytest.approx(formula_masses('C5H10N2O3')[0])
    assert mass-formula_masses('C4H8N2O3')[0]==pytest.approx(formula_masses('CH2')[0])


def test_methyl_ester_gly_block_is_additional_terminal_residue():
    block=terminal_catalogue('C')['me_gly']
    assert block.formula=='C3H7NO2'
    _,f,r=terminal_product(GLY,2,base_formula='C2H5NO2',c_term=block)
    assert f=='C7H13N3O4'
    assert r==3


def test_both_caps_work_without_extra_condensation():
    n=terminal_catalogue('N')['acetyl_cap']
    c=terminal_catalogue('C')['methyl_ester_cap']
    mass,f,r=terminal_product(ALA,3,base_formula='C3H7NO2',n_term=n,c_term=c)
    assert r==3
    expected_mass=3*ALA-2*formula_masses('H2O')[0]+n.exact_mass+c.exact_mass
    assert mass==pytest.approx(expected_mass)
    assert terminal_series_label('Ala',3,n_term=n,c_term=c)=='Ac–Ala₃–OMe'


def test_two_terminal_blocks_subtract_two_extra_waters_and_count_two_units():
    n=terminal_catalogue('N')['pyroglu']
    c=terminal_catalogue('C')['me_gly']
    mass,f,r=terminal_product(ALA,2,base_formula='C3H7NO2',n_term=n,c_term=c)
    assert r==4
    assert mass==pytest.approx(2*ALA+n.exact_mass+c.exact_mass-3*formula_masses('H2O')[0])
    assert f is not None


def test_presets_all_have_consistent_formulas_and_end_positions():
    for pos in ('N','C'):
        entries=terminal_catalogue(pos)
        assert len(entries)>=20
        for value in entries.values():
            assert value.position==pos
            assert value.exact_mass==pytest.approx(formula_masses(value.formula)[0])


def test_mass_only_custom_disables_formula_and_can_roundtrip():
    custom=custom_group(name='Custom N',label='Custom',position='N',kind='block',exact_mass=132.456789)
    mass,formula,residues=terminal_product(GLY,3,base_formula='C2H5NO2',n_term=custom)
    assert formula is None and residues==4
    assert mass==pytest.approx(3*GLY+custom.exact_mass-3*18.010565)
    assert terminal_from_settings(asdict(custom))==custom


def test_custom_formula_and_mass_disagreement_is_rejected():
    with pytest.raises(ValueError,match='disagree'):
        custom_group(name='Cap',label='Cap',position='C',kind='cap',formula='CH2',exact_mass=12.0)
    with pytest.raises(ValueError,match='positive'):
        custom_group(name='Bad',label='Bad',position='N',kind='block',exact_mass=-1)
    with pytest.raises(ValueError,match='position'):
        terminal_product(GLY,2,n_term=terminal_catalogue('C')['me_gly'])
    with pytest.raises(ValueError,match='integer'):
        terminal_product(GLY,1.5)


def test_mixed_preassembled_target_preserves_composition_and_original_length():
    original=SearchTarget('Gly2Ala1',300.0,formula='C7H14N3O4',n=3,
                          composition='Gly:2,Ala:1',possible_sequences=3,total_residues=3)
    # Use formula-derived mass for a physically consistent target.
    original=SearchTarget(original.label,formula_masses(original.formula)[0],original.formula,
                          n=3,composition=original.composition,possible_sequences=3,total_residues=3)
    new=add_terminals_to_target(original,n_terminal=terminal_catalogue('N')['pyroglu'])
    assert new.n==3 and new.total_residues==4 and new.possible_sequences==3
    assert new.composition=='Gly:2,Ala:1' and new.label.startswith('pGlu–')
    assert new.neutral_mass==pytest.approx(original.neutral_mass+terminal_catalogue('N')['pyroglu'].exact_mass-formula_masses('H2O')[0])


def test_oligohunter_detects_terminal_series_and_preserves_regular_series():
    pg=terminal_catalogue('N')['pyroglu']
    target_mass=terminal_product(GLY,2,base_formula='C2H5NO2',n_term=pg)[0]
    peak=ion_mz(target_mass,'positive')
    ch=MSChannel('demo','positive',(MassScan(.1,np.array([peak-1,peak,peak+1]),np.array([1,100,2])),),Path('demo.D'))
    spec=aggregate_channel(ch,'mean')
    out=run_oligohunter(spec,ch,monomer_mass=GLY,monomer_formula='C2H5NO2',
            monomer_name='Glycine',n_min=2,n_max=3,tolerance=.1,
            n_terminal=pg,include_unmodified=True,isotope_matching=True)
    assert len(out.hits)==4
    a=out.hits[0]
    assert a.n_terminal=='pGlu' and a.c_terminal is None
    assert a.n==2 and a.total_residues==3 and a.formula=='C9H13N3O5'
    assert a.target=='pGlu–Gly₂' and a.observed_mz==pytest.approx(peak,abs=0.01)
    assert out.hits[1].target=='Glycine × 2'
    assert out.settings['terminal_include_unmodified']=='True'
    assert 'terminal_n' in out.settings
    assert out.dataframe().loc[0,'total_residues']==3


def test_unmodified_numerical_behavior_is_preserved():
    ch=MSChannel('demo','positive',(MassScan(.1,np.array([132,133,134]),np.array([2,100,2])),),Path('demo.D'))
    out=run_oligohunter(aggregate_channel(ch,'mean'),ch,monomer_mass=GLY,
          monomer_formula='C2H5NO2',monomer_name='Glycine',n_min=2,n_max=3)
    assert out.search_mode=='oligomer series'
    assert out.hits[0].target=='Glycine × 2'
    assert out.hits[0].expected_mz==pytest.approx(ion_mz(formula_masses('C4H8N2O3')[0],'positive'))


def test_gui_controls_and_session_support_are_wired_in_source():
    path=Path(__file__).parents[1]/'src/lcms_toolkit/gui/main_window.py'
    src=path.read_text()
    for token in ('_configure_terminal_groups','terminal_groups_btn',"terminal_config=self._terminal_config",
                  "st.get('terminal_config')",'add_terminals_to_target','n_terminal=nterm'):
        assert token in src
