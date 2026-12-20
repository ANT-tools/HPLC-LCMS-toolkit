from __future__ import annotations

import importlib
import importlib.metadata
import platform
import sys


def _dist_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except Exception:
        return "not installed"


def _module_status(name: str) -> tuple[str, str]:
    try:
        mod = importlib.import_module(name)
        return "available", str(getattr(mod, "__file__", "built-in"))
    except Exception as exc:
        return f"unavailable ({exc})", ""


def system_diagnostics() -> str:
    rainbow_status, rainbow_path = _module_status("rainbow")
    rdkit_status, _ = _module_status("rdkit")
    science_status, _ = _module_status("scienceplots")
    cdx = "unknown"
    try:
        from rdkit import Chem
        cdx = "available" if hasattr(Chem, "MolsFromCDXMLFile") or hasattr(Chem, "MolsFromCDXML") else "check build"
    except Exception:
        cdx = "unavailable"

    lines = [
        "HPLC / LC-MS Toolkit system diagnostics",
        "",
        f"Python: {sys.version.split()[0]}",
        f"Platform: {platform.platform()}",
        f"Toolkit: {_dist_version('hplc-lcms-toolkit')}",
        f"PySide6: {_dist_version('PySide6')}",
        f"pyqtgraph: {_dist_version('pyqtgraph')}",
        f"Matplotlib: {_dist_version('matplotlib')}",
        f"NumPy: {_dist_version('numpy')}",
        f"pandas: {_dist_version('pandas')}",
        f"rainbow-api: {_dist_version('rainbow-api')} ({rainbow_status})",
        f"rainbow import path: {rainbow_path or 'n/a'}",
        f"conflicting rainbow distribution: {_dist_version('rainbow')}",
        f"RDKit: {_dist_version('rdkit')} ({rdkit_status})",
        f"ChemDraw/CDX capability: {cdx}",
        f"SciencePlots: {_dist_version('SciencePlots')} ({science_status})",
        "",
        "Supported paths:",
        "  Agilent native MS: built in",
        "  Agilent HPLC/DAD: rainbow-api",
        "  CSV/TXT spectra: built in",
        "  ChemDraw CDXML/CDX: RDKit capability dependent",
    ]
    return "\n".join(lines)
