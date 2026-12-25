"""Human-readable MS annotations and scoped bulk style changes.

This module is deliberately independent of Qt and of mass calculations.
OligoHunter's canonical search-target identifiers and export tables are not
modified by the convenience display formatter.
"""
from __future__ import annotations

from collections.abc import Iterable

from lcms_toolkit.chemistry.amino_acids import amino_acid_library
from lcms_toolkit.core.models import PeakAnnotation

SUBSCRIPTS = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
MARKER_STYLES = ("circle", "line", "none")


def oligomer_display_label(monomer_name: str, n: int, *, fallback: str | None = None) -> str:
    """Format a *known amino acid* as Ala₂, Gly₆, etc.

    Mixed compositions and arbitrary ChemDraw/sequence units retain their
    explicit search-target labels to avoid implying the wrong chemistry.
    """
    name = str(monomer_name).strip()
    count = int(n)
    if count < 1:
        raise ValueError("Oligomer count must be positive")
    for aa in amino_acid_library():
        if name.casefold() in {aa.name.casefold(), aa.three.casefold()}:
            return f"{aa.three}{str(count).translate(SUBSCRIPTS)}"
    return fallback if fallback is not None else f"{name} × {count}"


def apply_marker_style(annotations: Iterable[PeakAnnotation], source_key: str,
                       marker: str, selected_ids: set[str] | None = None) -> int:
    """Apply one marker style only to the active run (optionally selected IDs).

    Never change annotation positions, mass values, labels or other runs.
    """
    if marker not in MARKER_STYLES:
        raise ValueError(f"Unsupported annotation marker style: {marker}")
    changed = 0
    for ann in annotations:
        if ann.source_key != source_key:
            continue
        if selected_ids is not None and ann.annotation_id not in selected_ids:
            continue
        if ann.marker != marker:
            ann.marker = marker
            changed += 1
    return changed
