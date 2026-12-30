"""Optional Qt smoke test for v6.2.0 in your *existing* Analysis Engines env."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

from lcms_toolkit.chemistry.termini import terminal_catalogue,terminal_product
from lcms_toolkit.chemistry.formula import formula_masses

n=terminal_catalogue('N')['pyroglu']
m,formula,unit_count=terminal_product(formula_masses('C2H5NO2')[0],2,
    base_formula='C2H5NO2',n_term=n)
assert formula=='C9H13N3O5' and unit_count==3
print('Chemistry OK: pGlu–Gly₂',formula,round(m,6),'Da')

from PySide6 import QtWidgets
from lcms_toolkit.gui.main_window import MainWindow
app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
w=MainWindow()
try:
    assert w.terminal_groups_btn.text().startswith('Initiators')
    assert 'Standard free ends' in w.terminal_summary_label.text()
    w._terminal_config={'N':{'key':'pyroglu'},'C':{'key':'methyl_ester_cap'},'include_unmodified':True}
    w._update_terminal_summary()
    assert 'pGlu' in w.terminal_summary_label.text()
    assert 'OMe' in w.terminal_summary_label.text()
    assert 'terminal_config' in w._session_ui_state()
    print('Qt controls and session state OK. Manual GUI inspection still needed.')
finally:
    w.close()
