"""Convenience launcher for Spyder, IPython, or a source checkout.

Unlike older versions this launcher deliberately does not raise SystemExit.
That allows the same Spyder/Jupyter kernel to close and reopen the Qt window.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lcms_toolkit.app import main

if __name__ == "__main__":
    main()
