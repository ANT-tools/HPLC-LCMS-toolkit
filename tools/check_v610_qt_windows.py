"""Smoke-test v6.1 Qt composition builder using a synthetic CSV on Windows.

Run with your existing Analysis Engines environment:
    python tools/check_v610_qt_windows.py
Use --offscreen for noninteractive/headless test sessions.
"""
from __future__ import annotations
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
if "--offscreen" in sys.argv:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtWidgets
from lcms_toolkit.io.tabular import load_tabular_file
from lcms_toolkit.gui.composition_dialog import CompositionDialog


def main():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    data = load_tabular_file(ROOT / "examples" / "SYNTHETIC_glycine_replicates.csv")
    dialog = CompositionDialog([data], parent=None)
    dialog._render_preview()
    assert dialog.result is not None, "Qt composition preview did not produce a result"
    assert dialog.canvas is not None, "Figure canvas missing"
    print("PASS: Qt CompositionDialog preview")
    dialog.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
