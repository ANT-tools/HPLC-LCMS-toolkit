"""Small amide-exchange smoke test for existing Analysis Engines Conda Python.

Run from the extracted root folder in Anaconda Prompt:
    python tools/check_v630_amide_windows.py

No data uploads, separate Conda environment, or experimental files required.
"""
from __future__ import annotations

from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from lcms_toolkit.chemistry.amino_acids import amino_acid_library
from lcms_toolkit.chemistry.amides import (amide_molecule,amide_oligomer_formula,AMMONIA_MASS)
from lcms_toolkit.chemistry.formula import formula_masses
from lcms_toolkit.analysis.oligohunter import ion_mz

for short,n in [('Gly',2),('Ala',2),('Val',6)]:
    aa=next(a for a in amino_acid_library(False) if a.three==short)
    monomer=amide_molecule(aa)
    formula=amide_oligomer_formula(monomer.formula,n)
    m=formula_masses(formula)[0]
    print(f'{short}{n}–NH2  {formula}: neutral={m:.6f} Da  [M+H]+={ion_mz(m,"positive"):.6f}')
assert abs(AMMONIA_MASS-17.026549)<1e-6
print('Chemical mass tests: PASS')
try:
    from PySide6 import QtWidgets
    import pyqtgraph
except ImportError:
    print('Qt not available in this interpreter; check Spyder / Conda selection.')
else:
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from lcms_toolkit.gui.main_window import MainWindow
    window=MainWindow()
    try:
        index=window.input_mode_combo.findText('Amino-acid amides (−NH₃)')
        assert index>=0
        window.input_mode_combo.setCurrentIndex(index)
        print('Qt monomer selector:',window.current_molecule.name,window.current_molecule.formula)
        assert window.current_molecule.formula=='C3H8N2O'
        print('Qt OligoHunter selector: PASS')
    finally:window.close()
