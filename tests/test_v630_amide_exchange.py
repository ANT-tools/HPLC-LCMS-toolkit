"""V6.3.0: alpha-carboxamide monomers, NH3-exchange mass predictions and termini."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest

from lcms_toolkit.chemistry.amino_acids import amino_acid_library
from lcms_toolkit.chemistry.amides import (
    AMMONIA_MASS, amide_molecule, amino_acid_amide_formula,
    amide_oligomer_formula, amide_oligomer_mass,
    mixed_amide_composition_molecules,subtract_ammonia,
)
from lcms_toolkit.chemistry.formula import formula_masses, oligomer_formula
from lcms_toolkit.chemistry.termini import (
    amide_terminal_product,amide_terminal_series_label,terminal_catalogue,
)
from lcms_toolkit.analysis.oligohunter import (
    run_oligohunter,ion_mz,add_terminals_to_target,SearchTarget,
)
from lcms_toolkit.core.models import MSChannel, MassScan
from lcms_toolkit.processing.aggregate import aggregate_channel
from lcms_toolkit.analysis.export import export_oligohunter


def aa(three):
    return next(a for a in amino_acid_library(False) if a.three==three)


def spectrum_with_target(target, *, polarity='positive'):
    mz=ion_mz(target,polarity)
    channel=MSChannel('synthetic',polarity,(MassScan(.1,np.array([mz-0.7,mz,mz+0.7]),
                                                    np.array([1.,1000.,2.])),),Path('synthetic.D'))
    return aggregate_channel(channel,'mean'),channel


def test_all_20_amides_are_primary_carboxamides_and_single_terminal_substitutions():
    for a in amino_acid_library(False):
        amid=amide_molecule(a)
        f=amino_acid_amide_formula(a.formula)
        assert f==amid.formula
        expected=a.exact_mass + formula_masses('N')[0]+formula_masses('H')[0]-formula_masses('O')[0]
        assert amid.exact_mass==pytest.approx(expected,abs=1e-8)
        assert amid.metadata['amide_exchange']=='NH3'
        # Asn/Gln remain intact as side-chain carboxamides.
        if a.three in {'Asn','Gln'}:assert a.formula!=f


def test_glycinamide_homopolymers_n1_2_3_20():
    mono=amide_molecule(aa('Gly'))
    assert mono.formula=='C2H6N2O'
    expected={1:'C2H6N2O',2:'C4H9N3O2',3:'C6H12N4O3'}
    for n in (1,2,3,20):
        f=amide_oligomer_formula(mono.formula,n)
        if n in expected: assert f==expected[n]
        assert formula_masses(f)[0]==pytest.approx(
            amide_oligomer_mass(mono.exact_mass,n),abs=2e-7)
        assert formula_masses(f)[0]==pytest.approx(
            formula_masses(oligomer_formula('C2H5NO2',n))[0]
            +formula_masses('N')[0]+formula_masses('H')[0]-formula_masses('O')[0],abs=2e-7)


def test_terminal_blocks_follow_correct_nonuniform_losses():
    mono=amide_molecule(aa('Gly'))
    nterm=terminal_catalogue('N')['pyroglu']
    cterm=terminal_catalogue('C')['me_gly']
    total,f,residues=amide_terminal_product(mono.exact_mass,2,base_formula=mono.formula,
                                            n_term=nterm,c_term=cterm)
    assert residues==4
    expected=2*mono.exact_mass+nterm.exact_mass+cterm.exact_mass - 2*AMMONIA_MASS-formula_masses('H2O')[0]
    assert total==pytest.approx(expected,abs=1e-6)
    assert total==pytest.approx(formula_masses(f)[0],abs=1e-6)
    assert amide_terminal_series_label('Gly',2,n_term=nterm,c_term=cterm)=='pGlu–Gly₂–Gly-OMe'


def test_direct_nacetyl_cap_keeps_c_terminal_amide():
    mono=amide_molecule(aa('Ala'))
    cap=terminal_catalogue('N')['acetyl_cap']
    mass,formula,n=amide_terminal_product(mono.exact_mass,2,base_formula=mono.formula,n_term=cap)
    assert formula=='C8H15N3O3'
    assert n==2
    assert amide_terminal_series_label('Ala',2,n_term=cap)=='Ac–Ala₂–NH₂'
    assert mass==pytest.approx(formula_masses(formula)[0])


def test_direct_c_ester_on_amide_is_conversion_not_add_ch2():
    mono=amide_molecule(aa('Gly'))
    c=terminal_catalogue('C')['methyl_ester_cap']
    _,f,count=amide_terminal_product(mono.exact_mass,2,base_formula=mono.formula,c_term=c)
    # Gly2-OMe is a methyl ester of the acid peptide, not amide +CH2.
    assert f=='C5H10N2O3'
    assert count==2
    assert amide_terminal_series_label('Gly',2,c_term=c)=='Gly₂–OMe'
    expected=formula_masses(oligomer_formula('C2H5NO2',2))[0]+formula_masses('CH2')[0]
    assert formula_masses(f)[0]==pytest.approx(expected,abs=1e-7)


def test_custom_end_cap_does_not_silently_replace_carboxamide_terminus():
    from lcms_toolkit.chemistry.termini import custom_group
    base=amide_molecule(aa('Gly'))
    f=amide_oligomer_formula(base.formula,2)
    target=SearchTarget('Gly₂–NH₂',formula_masses(f)[0],formula=f,n=2,total_residues=2)
    custom=custom_group(name='Unknown additive C cap',label='Q',position='C',kind='cap',formula='C2H2')
    modified=add_terminals_to_target(target,c_terminal=custom,bond_loss_formula='NH3')
    assert modified.label=='Gly₂–NH₂–Q'
    assert modified.total_residues==2


def test_custom_error_handling_and_negative_formula_guard():
    with pytest.raises(ValueError, match='free alpha-carboxyl'):
        amino_acid_amide_formula('C2H7N')
    with pytest.raises(ValueError, match='Ammonia loss'):
        subtract_ammonia({'C':2,'H':2,'N':0},1)
    with pytest.raises(ValueError, match='positive integer'):
        amide_oligomer_formula('C2H6N2O',0)


def test_mixed_amide_compositions_preserve_oligomer_masses_and_permutation_count():
    out=mixed_amide_composition_molecules(['Gly','Ala'],2,2)
    assert len(out)==3
    mixture=[(n,label,mol,seq_count) for n,label,mol,seq_count in out if seq_count==2]
    assert len(mixture)==1
    n,label,mol,count=mixture[0]
    gly=amide_molecule(aa('Gly'));ala=amide_molecule(aa('Ala'))
    expected=gly.exact_mass+ala.exact_mass-AMMONIA_MASS
    assert mol.exact_mass==pytest.approx(expected,abs=1e-6)
    assert label.endswith('–NH₂') and count==2 and n==2
    target=SearchTarget(label,mol.exact_mass,mol.formula,n=2,total_residues=2)
    modified=add_terminals_to_target(target,n_terminal=terminal_catalogue('N')['pyroglu'],
                                      c_terminal=terminal_catalogue('C')['me_gly'],bond_loss_formula='NH3')
    assert modified.total_residues==4
    assert '–NH₂–' not in modified.label
    assert modified.formula is not None


def test_run_oligohunter_amide_exchange_detects_synthetic_target_and_reports_settings(tmp_path):
    mono=amide_molecule(aa('Ala'))
    product=formula_masses(amide_oligomer_formula(mono.formula,2))[0]
    spectrum,channel=spectrum_with_target(product)
    r=run_oligohunter(spectrum,channel,monomer_mass=mono.exact_mass,
                      monomer_formula=mono.formula,monomer_name=mono.name,
                      n_min=2,n_max=3,tolerance=.1,bond_loss_formula='NH3',
                      isotope_matching=True)
    assert r.bond_loss_formula=='NH3'
    assert r.bond_loss_mass==pytest.approx(AMMONIA_MASS)
    assert r.hits[0].target=='Ala₂–NH₂'
    assert r.hits[0].observed_mz==pytest.approx(ion_mz(product,'positive'),abs=.01)
    assert r.hits[0].formula=='C6H13N3O2'
    assert r.settings['condensation_loss_formula']=='NH3'
    outputs=export_oligohunter(r,tmp_path/'results.csv')
    assert 'Bond-forming loss: NH3' in outputs[-1].read_text(encoding='utf-8')
    xlsx=export_oligohunter(r,tmp_path/'results.xlsx')[0]
    import openpyxl
    book=openpyxl.load_workbook(xlsx,read_only=True)
    settings=dict(book['Analysis settings'].values)
    assert settings['Condensation loss formula']=='NH3'
    book.close()


def test_amide_terminated_initiated_series_and_old_chemistry_unmodified():
    mono=amide_molecule(aa('Ala'))
    nterm=terminal_catalogue('N')['pyroglu']
    mass=amide_terminal_product(mono.exact_mass,2,base_formula=mono.formula,n_term=nterm)[0]
    spectrum,channel=spectrum_with_target(mass)
    r=run_oligohunter(spectrum,channel,monomer_mass=mono.exact_mass,
                      monomer_formula=mono.formula,monomer_name=mono.name,
                      n_min=2,n_max=2,bond_loss_formula='NH3',n_terminal=nterm,
                      include_unmodified=True,tolerance=.1)
    assert len(r.hits)==2
    assert r.hits[0].target=='pGlu–Ala₂–NH₂'
    assert r.hits[0].n==2 and r.hits[0].total_residues==3
    assert r.hits[0].expected_mz==pytest.approx(ion_mz(mass,'positive'))
    assert r.hits[1].target=='Ala₂–NH₂'
    # Old free-acid search remains literally unchanged for legacy callers.
    acid=aa('Ala')
    normal=run_oligohunter(spectrum,channel,monomer_mass=acid.exact_mass,
                      monomer_formula=acid.formula,monomer_name=acid.name,n_min=2,n_max=2)
    assert normal.hits[0].target=='Alanine × 2'
    assert normal.hits[0].formula==oligomer_formula(acid.formula,2)


def test_invalid_exchange_scheme_rejected():
    mono=amide_molecule(aa('Gly'))
    sp,ch=spectrum_with_target(mono.exact_mass)
    with pytest.raises(ValueError,match='H2O or NH3'):
        run_oligohunter(sp,ch,monomer_mass=mono.exact_mass,
                        n_min=1,n_max=1,bond_loss_formula='CH3OH')


def test_gui_modes_are_appended_and_session_saves_options():
    src=(Path(__file__).parents[1]/'src/lcms_toolkit/gui/main_window.py').read_text()
    assert 'Amino-acid amides (−NH₃)' in src
    assert 'Mixed AA amides (−NH₃)' in src
    assert 'amide_aa_selection=self.aa_amide_combo.currentText()' in src
    assert 'amide_aa_selection' in src
    assert 'mixed_amide_codes' in src


def test_qt_optional_amide_selection():
    pytest.importorskip('PySide6')
    pytest.importorskip('pyqtgraph')
    from PySide6 import QtWidgets
    from lcms_toolkit.gui.main_window import MainWindow
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w=MainWindow()
    try:
        idx=w.input_mode_combo.findText('Amino-acid amides (−NH₃)')
        assert idx==6
        w.input_mode_combo.setCurrentIndex(idx)
        assert w.current_molecule.formula=='C3H8N2O' # first entry = alanine
        w.input_mode_combo.setCurrentIndex(7)
        assert w.mix_amide_list.count()>=20
    finally:
        w.close()
