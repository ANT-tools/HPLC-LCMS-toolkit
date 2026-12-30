"""Windows Qt smoke check for v6.1.7 open-close-reopen without Spyder reset.

Run from an Anaconda Prompt in the existing Analysis Engines environment:
    python tools/check_v617_qt_lifecycle_windows.py

The check uses Qt timers to open a blank toolkit window, close it, reopen it,
and close it again. It deliberately does not load or modify experimental data.
This cannot substitute for a separate test with Spyder %runfile, but it
exercises the Qt object lifecycle without restarting Python.
"""
from __future__ import annotations

import os
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from PySide6 import QtCore, QtWidgets
from lcms_toolkit import app as toolkit_app

app=QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
# Simulate the host owning the Qt event loop, as in IPython/Spyder.
class Host:
    def enable_gui(self,which):
        assert which=='qt'

toolkit_app._interactive_shell=lambda:Host()
steps=[]

def start():
    print('Step 1: open window in interactive-host mode',flush=True)
    toolkit_app.main()
    steps.append('opened')
    QtCore.QTimer.singleShot(350,first_close)

def first_close():
    win=toolkit_app._WINDOW_REF
    assert win is not None and win.isVisible()
    assert win.close()
    steps.append('closed')
    QtCore.QTimer.singleShot(350,second_open)

def second_open():
    print('Step 2: reopen after close in same Python process',flush=True)
    toolkit_app.main()
    assert toolkit_app._WINDOW_REF is not None and toolkit_app._WINDOW_REF.isVisible()
    steps.append('reopened')
    QtCore.QTimer.singleShot(350,last_close)

def last_close():
    assert toolkit_app._WINDOW_REF.close()
    steps.append('closed_again')
    print('PASS: '+' > '.join(steps),flush=True)
    QtCore.QTimer.singleShot(100,app.quit)

QtCore.QTimer.singleShot(0,start)
app.exec()
assert steps==['opened','closed','reopened','closed_again']
