from __future__ import annotations

import sys
from PySide6 import QtCore, QtWidgets

from lcms_toolkit.gui.main_window import MainWindow

# Keep strong references across Spyder/IPython %runfile calls.  Without these,
# the QApplication wrapper may be collected after the first window closes and
# a later launch can require a kernel restart.
_APP_REF: QtWidgets.QApplication | None = None
_WINDOW_REF: MainWindow | None = None
_OWNS_APP = False


def _clear_window_ref(*_args) -> None:
    global _WINDOW_REF
    _WINDOW_REF = None


def main() -> int:
    """Launch or relaunch the toolkit safely in terminals and interactive IDEs.

    If the current Python process already owns a QApplication (for example
    after closing a previous toolkit window in Spyder), reuse it and restart
    its event loop.  If an external host already owns/runs the Qt event loop,
    only create/show the MainWindow and return control to that host.
    """
    global _APP_REF, _WINDOW_REF, _OWNS_APP

    app = QtWidgets.QApplication.instance()
    if app is None:
        app = QtWidgets.QApplication(sys.argv)
        _OWNS_APP = True
    elif _APP_REF is None:
        # A host such as IPython/Spyder already created QApplication.
        _OWNS_APP = False

    _APP_REF = app
    app.setApplicationName("HPLC / LC-MS Toolkit")
    app.setStyle("Fusion")

    # A rerun while an old window still exists should focus a fresh, clean
    # window instead of leaving duplicate signal connections behind.
    if _WINDOW_REF is not None:
        try:
            _WINDOW_REF.close()
            _WINDOW_REF.deleteLater()
            app.processEvents()
        except RuntimeError:
            pass
        _WINDOW_REF = None

    window = MainWindow()
    window.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose, True)
    window.destroyed.connect(_clear_window_ref)
    _WINDOW_REF = window
    window.show()
    try:
        window.raise_()
        window.activateWindow()
    except Exception:
        pass

    # When this module created the QApplication, manage its event loop.  The
    # same QApplication can safely be exec()'d again after the last window was
    # closed, which is what enables repeated Spyder %runfile launches.
    if _OWNS_APP:
        return int(app.exec())

    # An external interactive host already owns Qt integration/event dispatch.
    return 0


if __name__ == "__main__":
    main()
