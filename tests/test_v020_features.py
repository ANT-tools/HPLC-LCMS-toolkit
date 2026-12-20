from pathlib import Path
import math
import numpy as np
import pytest

from lcms_toolkit.chemistry.formula import molecule_from_formula, oligomer_formula
from lcms_toolkit.chemistry.amino_acids import sequence_molecule, mixed_composition_molecules
from lcms_toolkit.chemistry.isotopes import theoretical_isotope_envelope
from lcms_toolkit.chemistry.chemdraw import read_chemdraw
from lcms_toolkit.io.csv_spectrum import read_csv_spectrum
from lcms_toolkit.core.models import MassScan, MSChannel
from lcms_toolkit.processing.aggregate import AggregatedSpectrum
from lcms_toolkit.analysis.oligohunter import run_oligohunter, ion_mz
from lcms_toolkit.analysis.export import export_oligohunter


def test_formula_and_sequence_math():
    gly = molecule_from_formula("C2H5NO2")
    assert gly.formula == "C2H5NO2"
    assert abs(gly.exact_mass - 75.0320284) < 1e-6
    gag = sequence_molecule("Gly-Ala-Gly")
    assert gag.formula == "C7H13N3O4"
    assert gag.metadata["sequence_one_letter"] == "GAG"
    assert oligomer_formula("C2H5NO2", 3) == "C6H11N3O4"


def test_mixed_compositions_collapse_permutations():
    rows = mixed_composition_molecules(["Gly", "Ala"], 3, 3)
    gly2ala = [r for r in rows if r[1] == "Gly2 Ala"][0]
    assert gly2ala[2].formula == "C7H13N3O4"
    assert gly2ala[3] == 3


def test_isotope_envelope_carbon_pattern():
    env = theoretical_isotope_envelope("C6H12N2O3", max_index=3)
    assert env[0].index == 0 and env[0].relative_intensity == pytest.approx(100.0)
    assert any(p.index == 1 and p.relative_intensity > 5 for p in env)


def test_utf16_tab_csv(tmp_path):
    path = tmp_path / "TEST_POS.CSV"
    path.write_text("100.0\t25.0\n101.0\t100.0\n", encoding="utf-16")
    ch = read_csv_spectrum(path)
    assert ch.polarity == "positive"
    assert ch.metadata["delimiter"] == "tab"
    assert ch.metadata["intensity_normalized_to_100"] == "true"
    assert ch.scans[0].mz.tolist() == [100.0, 101.0]


def test_formula_isotope_evidence_and_xlsx_export(tmp_path):
    monomer = molecule_from_formula("C3H7NO2")  # alanine
    formula2 = oligomer_formula(monomer.formula, 2)
    from lcms_toolkit.chemistry.isotopes import theoretical_isotope_envelope
    neutral2 = molecule_from_formula(formula2).exact_mass
    mono_mz = ion_mz(neutral2, "positive")
    env = theoretical_isotope_envelope(formula2, max_index=3)
    mz = [mono_mz]
    inten = [1000.0]
    for p in env:
        if p.index > 0:
            mz.append(mono_mz + p.mass_shift)
            inten.append(1000.0 * p.relative_intensity / 100.0)
    mz += [mono_mz - 0.5, mono_mz + 0.5]
    inten += [5.0, 5.0]
    order = np.argsort(mz)
    arr_mz = np.asarray(mz)[order]
    arr_i = np.asarray(inten)[order]
    scan = MassScan(0.0, arr_mz, arr_i)
    ch = MSChannel("synthetic", "positive", (scan,), Path("synthetic.MS"))
    spec = AggregatedSpectrum(arr_mz, arr_i, "synthetic", 1, (0.0, 0.0))
    result = run_oligohunter(
        spec, ch,
        monomer_mass=monomer.exact_mass,
        monomer_formula=monomer.formula,
        monomer_name="Ala",
        n_min=2, n_max=2,
        tolerance=0.02, tolerance_unit="Da",
        isotope_matching=True,
    )
    hit = result.hits[0]
    assert hit.formula == formula2
    assert hit.isotope_support in {"Pattern supported", "Partial support"}
    dest = tmp_path / "results.xlsx"
    export_oligohunter(result, dest)
    assert dest.exists() and dest.stat().st_size > 0


def test_chemdraw_cdxml_roundtrip(tmp_path):
    pytest.importorskip("rdkit.Chem")
    cdxml = tmp_path / "gly.cdxml"
    cdxml.write_text("""<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >
<CDXML CreationProgram="ChemDraw 22.0" BondLength="30"><page id="1" BoundingBox="0 0 300 300"><fragment id="2">
<n id="3" p="30 100" Element="7"/><n id="4" p="60 100"/><n id="5" p="90 100"/><n id="6" p="120 85" Element="8"/><n id="7" p="120 115" Element="8"/>
<b id="8" B="3" E="4" Order="1"/><b id="9" B="4" E="5" Order="1"/><b id="10" B="5" E="6" Order="2"/><b id="11" B="5" E="7" Order="1"/>
</fragment></page></CDXML>
""", encoding="utf-8")
    parsed = read_chemdraw(cdxml)
    assert parsed and parsed[0].formula == "C2H5NO2"
    assert parsed[0].exact_mass == pytest.approx(75.0320284, abs=1e-6)
