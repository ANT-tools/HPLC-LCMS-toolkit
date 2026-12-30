"""Qt launcher supporting repeated Spyder/IPython and standalone executions.

IPython owns its own Qt event-loop integration: never enter app.exec() from
%runfile.  Doing so can leave a stale Qt loop and crash the next launch.
"""
from __future__ import annotations

import sys
from PySide6 import QtCore, QtWidgets

from lcms_toolkit.gui.main_window import MainWindow

_APP_REF: QtWidgets.QApplication | None = None
_WINDOW_REF: MainWindow | None = None
_WINDOW_TOKEN: object | None = None


def _interactive_shell():
    try:
        from IPython import get_ipython
        return get_ipython()
    except (ImportError, AttributeError):
        return None


def _clear_window_ref(token: object) -> None:
    """An old window's queued destroyed() must not clear a newer window."""
    global _WINDOW_REF, _WINDOW_TOKEN
    if _WINDOW_TOKEN is token:
        _WINDOW_REF = None
        _WINDOW_TOKEN = None


def main() -> int:
    global _APP_REF, _WINDOW_REF, _WINDOW_TOKEN

    shell = _interactive_shell()
    if shell is not None:
        # This asks IPython to integrate the Qt message pump with its kernel.
        # Never start a second, blocking QApplication.exec() inside Spyder.
        try:
            shell.enable_gui("qt")
        except (AttributeError, RuntimeError, ValueError):
            # A host may already provide its own running Qt integration.
            pass

    app = QtWidgets.QApplication.instance()
    if app is None:
        app = QtWidgets.QApplication(sys.argv)
    _APP_REF = app   # Maintain a strong reference across Spyder %runfile calls.
    app.setApplicationName("HPLC / LC-MS Toolkit")
    app.setStyle("Fusion")
    app.setQuitOnLastWindowClosed(shell is None)

    if _WINDOW_REF is not None:
        try:
            if _WINDOW_REF.isVisible():
                _WINDOW_REF.raise_()
                _WINDOW_REF.activateWindow()
                return 0
            # The previous window was closed and its data was cleaned up in
            # closeEvent. Let Qt delete it in the host event loop, not during
            # a recursive processEvents() on a half-destroyed graphics scene.
            _WINDOW_REF.deleteLater()
        except RuntimeError:
            pass
        _WINDOW_REF = None
        _WINDOW_TOKEN = None

    window = MainWindow()
    token = object()
    _WINDOW_TOKEN = token
    _WINDOW_REF = window
    # In IPython, leave the closed QWidget hidden until the next launch; a
    # deferred C++ destruction during kernel teardown can otherwise crash.
    window.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose, shell is None)
    window.destroyed.connect(lambda *_args, t=token: _clear_window_ref(t))
    window.show()
    try:
        window.raise_()
        window.activateWindow()
    except RuntimeError:
        pass

    if shell is not None:
        return 0
    # Only standalone command-line runs own their Qt event loop.
    return int(app.exec())


if __name__ == "__main__":
    main()
