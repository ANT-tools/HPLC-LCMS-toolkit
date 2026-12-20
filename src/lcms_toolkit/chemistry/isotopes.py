from __future__ import annotations

"""Nominal-isotope envelope calculations suitable for routine LC/MS matching.

The algorithm combines natural-isotope probabilities but collapses unresolved
fine structure into M, M+1, M+2... centroids. That is appropriate for the
single-quadrupole/direct-inject data targeted by v0.2 and remains explicitly
supporting evidence rather than an identification gate.
"""

from dataclasses import dataclass
from typing import Mapping

from .formula import parse_formula, formula_masses

try:
    from rdkit import Chem
except Exception:  # pragma: no cover
    Chem = None


@dataclass(frozen=True)
class IsotopePeak:
    index: int
    mass_shift: float
    exact_mass: float
    relative_intensity: float
    probability: float


def _element_isotopes(symbol: str, *, abundance_cutoff: float = 1e-6):
    if Chem is None:
        raise RuntimeError("RDKit is required for formula-based isotope matching")
    pt = Chem.GetPeriodicTable()
    z = int(pt.GetAtomicNumber(symbol))
    if z <= 0:
        raise ValueError(f"Unknown element '{symbol}'")
    base_a = int(pt.GetMostCommonIsotope(z))
    base_mass = float(pt.GetMostCommonIsotopeMass(z))
    isotopes = []
    # Stable naturally occurring isotopes are close to the common isotope.
    for a in range(max(1, base_a - 8), base_a + 13):
        try:
            abundance = float(pt.GetAbundanceForIsotope(z, a)) / 100.0
            mass = float(pt.GetMassForIsotope(z, a))
        except Exception:
            continue
        if abundance > abundance_cutoff and mass > 0:
            isotopes.append((a - base_a, mass - base_mass, abundance))
    if not isotopes:
        isotopes = [(0, 0.0, 1.0)]
    total = sum(p for _, _, p in isotopes)
    return [(k, dm, p / total) for k, dm, p in isotopes]


def theoretical_isotope_envelope(formula: str | Mapping[str, int], *, max_index: int = 4) -> list[IsotopePeak]:
    counts = parse_formula(formula) if isinstance(formula, str) else dict(formula)
    # nominal index -> [probability, probability-weighted exact mass shift]
    dist: dict[int, tuple[float, float]] = {0: (1.0, 0.0)}
    for element, count in counts.items():
        atom_dist = _element_isotopes(element)
        for _ in range(int(count)):
            new: dict[int, tuple[float, float]] = {}
            for k1, (p1, weighted1) in dist.items():
                mean1 = weighted1 / p1 if p1 else 0.0
                for dk, dm, p2 in atom_dist:
                    k = k1 + dk
                    if k < 0 or k > max_index:
                        continue
                    p = p1 * p2
                    weighted = p * (mean1 + dm)
                    old_p, old_w = new.get(k, (0.0, 0.0))
                    new[k] = (old_p + p, old_w + weighted)
            dist = new
            if not dist:
                break
    mono_mass = formula_masses(counts)[0]
    p0 = dist.get(0, (0.0, 0.0))[0]
    if p0 <= 0:
        p0 = max((p for p, _ in dist.values()), default=1.0)
    peaks = []
    for index in range(0, max_index + 1):
        p, weighted = dist.get(index, (0.0, 0.0))
        if p <= 0:
            continue
        shift = weighted / p
        peaks.append(
            IsotopePeak(
                index=index,
                mass_shift=shift,
                exact_mass=mono_mass + shift,
                relative_intensity=100.0 * p / p0,
                probability=p,
            )
        )
    return peaks
