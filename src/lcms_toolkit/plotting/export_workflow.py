"""Export names and location policy, independent of Qt for reliable tests.

This is intentionally about *presentation and save dialogs*: never mutate the
instrument data, sample IDs, OligoHunter hit targets, or user annotations.
"""
from __future__ import annotations

from pathlib import Path
import re
import unicodedata

_GENERIC_TITLES = {"", "mass spectrum", "general plot", "chromatogram", "overlay", "plot"}


def filename_stem(label: str, *, fallback: str = "untitled") -> str:
    """Preserve readable specimen names while making a safe Windows basename."""
    text = unicodedata.normalize("NFKC", str(label or "")).strip()
    text = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", text)
    text = re.sub(r"\s+", " ", text).strip(" ._")
    text = text[:120].rstrip(" ._")
    if text.upper().split(".")[0] in {"CON", "PRN", "AUX", "NUL"} | {f"COM{i}" for i in range(1, 10)} | {f"LPT{i}" for i in range(1, 10)}:
        text = "_" + text
    return text or fallback


def source_title_for_injection(injection) -> str:
    """Use the .D folder/CSV sample name, NOT the transient parent directory."""
    if injection is None:
        return "Mass spectrum"
    raw = str(getattr(injection, "name", "") or "").strip()
    path = Path(str(getattr(injection, "path", "") or ""))
    if path.suffix.lower() == ".d":
        raw = path.stem or raw
    if not raw:
        raw = str(getattr(injection, "sample_name", "") or "").strip()
    return raw or "Mass spectrum"


def is_default_title(title: str, previous_auto: str | None = None) -> bool:
    text = str(title or "").strip()
    return text.casefold() in _GENERIC_TITLES or (previous_auto is not None and text == previous_auto)


def updated_title(current: str, previous_auto: str | None, new_source: str) -> str:
    """Auto-title only generic/previous automatic titles; preserve user edits."""
    return new_source if is_default_title(current, previous_auto) else current


def export_base_name(title: str, mode: str, polarity: str = "", *, overlay: bool = False) -> str:
    """Plot and OligoHunter outputs share an identifiable sample/plot stem."""
    stem = filename_stem(title)
    mode_key = mode.strip().lower()
    if mode_key == "oligohunter":
        suffix = "_OligoHunter"
    elif overlay:
        suffix = "_overlay"
    elif mode_key == "ms":
        suffix = "_MS" + ("_" + filename_stem(polarity) if polarity else "")
    elif mode_key == "hplc":
        suffix = "_HPLC"
    elif mode_key == "general":
        suffix = "_plot"
    else:
        suffix = "_plot"
    return filename_stem(stem + suffix)


def preferred_export_directory(last_directory: str | None, *, home: Path | None = None) -> Path:
    """Never fall back to the application's working/source-code folder."""
    if last_directory:
        directory = Path(last_directory).expanduser()
        if directory.is_dir():
            return directory
    home = Path.home() if home is None else Path(home)
    documents = home / "Documents"
    return documents if documents.is_dir() else home


def suggested_export_path(directory: str | Path, stem: str, extension: str) -> Path:
    ext = extension if extension.startswith(".") else "." + extension
    return Path(directory) / (filename_stem(stem) + ext)
