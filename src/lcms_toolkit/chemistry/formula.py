from __future__ import annotations

"""Small molecular-formula utilities used by OligoHunter.

Formula calculations intentionally stay independent from the GUI. RDKit is used
for periodic-table data when available; a compact fallback covers the elements
most common in amino-acid/peptide chemistry.
"""

from dataclasses import dataclass, field
import math
import re
from typing import Mapping

try:
    from rdkit import Chem
except Exception:  # pragma: no cover - exercised only on installs without RDKit
    Chem = None

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")
_FALLBACK = {
    "H": (1.00782503223, 1.008),
    "C": (12.0, 12.011),
    "N": (14.00307400443, 14.007),
    "O": (15.99491461957, 15.999),
    "P": (30.97376199842, 30.973761998),
    "S": (31.9720711744, 32.06),
    "F": (18.99840316273, 18.998403163),
    "Cl": (34.968852682, 35.45),
    "Br": (78.9183376, 79.904),
    "I": (126.9044719, 126.90447),
    "Na": (22.9897692820, 22.98976928),
    "K": (38.9637064864, 39.0983),
    "Si": (27.97692653465, 28.085),
    "B": (11.00930536, 10.81),
}


@dataclass(frozen=True)
class MoleculeDefinition:
    name: str
    formula: str | None
    exact_mass: float
    average_mass: float | None = None
    source: str = "manual"
    metadata: Mapping[str, str] = field(default_factory=dict)
    structure: object | None = field(default=None, repr=False, compare=False)


def parse_formula(formula: str) -> dict[str, int]:
    text = formula.replace(" ", "").strip()
    if not text:
        raise ValueError("Molecular formula is empty")
    pos = 0
    counts: dict[str, int] = {}
    for match in _TOKEN.finditer(text):
        if match.start() != pos:
            raise ValueError(
                f"Unsupported formula syntax near '{text[pos:match.start()] or text[pos:]}' in {formula!r}. "
                "Use an empirical formula such as C6H13NO2."
            )
        element, raw_count = match.groups()
        count = int(raw_count) if raw_count else 1
        if count < 0:
            raise ValueError("Formula counts must be non-negative")
        counts[element] = counts.get(element, 0) + count
        pos = match.end()
    if pos != len(text):
        raise ValueError(
            f"Unsupported formula syntax near '{text[pos:]}' in {formula!r}. "
            "Parentheses and dot-adduct notation are not accepted in manual formula mode."
        )
    if not counts:
        raise ValueError(f"Could not parse molecular formula: {formula!r}")
    return {el: n for el, n in counts.items() if n}


def _atomic_masses(element: str) -> tuple[float, float]:
    if Chem is not None:
        pt = Chem.GetPeriodicTable()
        try:
            z = int(pt.GetAtomicNumber(element))
        except Exception:
            z = 0
        if z > 0:
            return float(pt.GetMostCommonIsotopeMass(z)), float(pt.GetAtomicWeight(z))
    if element not in _FALLBACK:
        raise ValueError(f"Unknown element '{element}'")
    return _FALLBACK[element]


def formula_masses(formula: str | Mapping[str, int]) -> tuple[float, float]:
    counts = parse_formula(formula) if isinstance(formula, str) else dict(formula)
    exact = 0.0
    average = 0.0
    for el, count in counts.items():
        mono, avg = _atomic_masses(el)
        exact += mono * count
        average += avg * count
    return exact, average


def hill_formula(counts: Mapping[str, int]) -> str:
    clean = {el: int(n) for el, n in counts.items() if int(n) != 0}
    if any(n < 0 for n in clean.values()):
        raise ValueError("Formula contains negative atom counts")
    if "C" in clean:
        order = ["C"]
        if "H" in clean:
            order.append("H")
        order += sorted(el for el in clean if el not in {"C", "H"})
    else:
        order = sorted(clean)
    return "".join(el + (str(clean[el]) if clean[el] != 1 else "") for el in order)


def add_formula_counts(*parts: Mapping[str, int]) -> dict[str, int]:
    out: dict[str, int] = {}
    for part in parts:
        for el, n in part.items():
            out[el] = out.get(el, 0) + int(n)
    if any(n < 0 for n in out.values()):
        raise ValueError("Formula arithmetic produced a negative atom count")
    return {el: n for el, n in out.items() if n}


def scale_formula_counts(part: Mapping[str, int], factor: int) -> dict[str, int]:
    if factor < 0:
        raise ValueError("Formula scaling factor must be non-negative")
    return {el: int(n) * factor for el, n in part.items() if int(n) * factor}


def subtract_water(part: Mapping[str, int], waters: int) -> dict[str, int]:
    if waters < 0:
        raise ValueError("Water-loss count must be non-negative")
    out = dict(part)
    out["H"] = out.get("H", 0) - 2 * waters
    out["O"] = out.get("O", 0) - waters
    if out.get("H", 0) < 0 or out.get("O", 0) < 0:
        raise ValueError("Water loss is incompatible with the supplied formula")
    return {el: n for el, n in out.items() if n}


def oligomer_formula(monomer_formula: str, n: int) -> str:
    if n < 1:
        raise ValueError("n must be >= 1")
    counts = scale_formula_counts(parse_formula(monomer_formula), n)
    counts = subtract_water(counts, n - 1)
    return hill_formula(counts)


def molecule_from_formula(formula: str, *, name: str | None = None, source: str = "formula") -> MoleculeDefinition:
    counts = parse_formula(formula)
    canonical = hill_formula(counts)
    exact, average = formula_masses(counts)
    return MoleculeDefinition(
        name=name or canonical,
        formula=canonical,
        exact_mass=exact,
        average_mass=average,
        source=source,
    )


def molecule_from_mass(mass: float, *, name: str = "Manual mass") -> MoleculeDefinition:
    if not math.isfinite(mass) or mass <= 0:
        raise ValueError("Mass must be a positive finite number")
    return MoleculeDefinition(name=name, formula=None, exact_mass=float(mass), average_mass=None, source="mass")
