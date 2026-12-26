"""End-specific oligomer chemistry, independent of the Qt frontend.

Two distinct chemical operations must not be confused:
- block: add one complete end-residue molecule and form one new peptide bond
  (one H2O is removed for each *attached* block);
- cap: substitute an existing polymer terminus using a measured elemental
  composition *delta* (e.g. N-acetylation +C2H2O, methyl esterification +CH2).

The reported n is the number of repeat-unit molecules, NOT the number of
all residues when attached terminal blocks are present.
These are composition/mass predictions; functional-group compatibility is
an assumption that users must verify for their exact chemistry.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from typing import Mapping

from .amino_acids import amino_acid_library
from .formula import (parse_formula, hill_formula, add_formula_counts,
                      formula_masses, subtract_water)

WATER = 18.010565

@dataclass(frozen=True)
class TerminalGroup:
    name: str
    label: str
    position: str  # N or C
    kind: str      # block or cap
    exact_mass: float
    formula: str | None = None

    def __post_init__(self):
        if self.position not in {'N', 'C'}:
            raise ValueError('position must be N or C')
        if self.kind not in {'block', 'cap'}:
            raise ValueError('kind must be block or cap')
        if not self.name.strip() or not self.label.strip():
            raise ValueError('Terminal name and label cannot be empty')
        if not isfinite(self.exact_mass) or self.exact_mass <= 0:
            raise ValueError('Terminal mass must be positive and finite')
        if self.formula is not None:
            f = hill_formula(parse_formula(self.formula))
            object.__setattr__(self, 'formula', f)
            if abs(formula_masses(f)[0] - self.exact_mass) > 1e-5:
                raise ValueError('Terminal formula and exact mass disagree')

    @property
    def extra_residues(self) -> int:
        return int(self.kind == 'block')


def group_from_formula(name: str, label: str, position: str, kind: str, formula: str) -> TerminalGroup:
    canonical=hill_formula(parse_formula(formula))
    return TerminalGroup(name, label, position, kind, formula_masses(canonical)[0], canonical)


def custom_group(*, name: str, label: str, position: str, kind: str,
                 formula: str = '', exact_mass: float = 0.0) -> TerminalGroup:
    """Custom fully specified terminal building block or additive end cap.

    Formula takes precedence; supplying mass alone disables isotope predictions
    for the resulting terminal-containing series.
    """
    if formula.strip():
        out=group_from_formula(name,label,position,kind,formula)
        if exact_mass and abs(out.exact_mass-exact_mass)>1e-5:
            raise ValueError('Custom formula and mass disagree')
        return out
    return TerminalGroup(name,label,position,kind,float(exact_mass),None)


def _add_formula(a: str, b: str) -> str:
    return hill_formula(add_formula_counts(parse_formula(a),parse_formula(b)))


def terminal_catalogue(position: str) -> dict[str,TerminalGroup]:
    """Keys are stable for .hplcms session settings; labels are human readable."""
    if position not in {'N','C'}:
        raise ValueError('Unknown terminus')
    if position == 'N':
        out={
            'pyroglu':group_from_formula('Pyroglutamic acid','pGlu','N','block','C5H7NO3'),
            'acetyl_cap':group_from_formula('N-acetyl terminal cap','Ac','N','cap','C2H2O'),
        }
        for aa in amino_acid_library():
            out[f'nac_{aa.three.lower()}']=group_from_formula(
                f'N-acetyl {aa.name}',f'Ac-{aa.three}','N','block',
                _add_formula(aa.formula,'C2H2O'))
        return out
    out={'methyl_ester_cap':group_from_formula('C-terminal methyl ester','OMe','C','cap','CH2')}
    for aa in amino_acid_library():
        out[f'me_{aa.three.lower()}']=group_from_formula(
            f'{aa.name} methyl ester',f'{aa.three}-OMe','C','block',
            _add_formula(aa.formula,'CH2'))
    return out


def terminal_product(base_mass: float, n: int, *, base_formula: str | None = None,
                     n_term: TerminalGroup | None = None, c_term: TerminalGroup | None = None,
                     water_mass: float = WATER) -> tuple[float, str | None, int]:
    """Product of n repeat units with zero or one group at each *end*.

    Product = n*base + sum(block) + sum(cap delta)
              - (n-1+number of blocks)*H2O.
    A cap delta adds atoms, not an additional amino-acid residue or H2O loss.
    For base_formula, calculates the exact mass from the full product formula;
    mass-only mode uses the historically configured water_mass.
    """
    if not isinstance(n,int) or isinstance(n,bool) or n < 1:
        raise ValueError('n must be an integer >= 1')
    if not isfinite(base_mass) or base_mass<=0 or not isfinite(water_mass) or water_mass < 0:
        raise ValueError('Invalid base or water mass')
    if n_term is not None and n_term.position != 'N':
        raise ValueError('N-terminal selection has wrong position')
    if c_term is not None and c_term.position != 'C':
        raise ValueError('C-terminal selection has wrong position')
    groups=[g for g in (n_term,c_term) if g is not None]
    blocks=sum(g.extra_residues for g in groups)
    waters=n-1+blocks
    total=base_mass*n+sum(g.exact_mass for g in groups)-waters*water_mass
    if not isfinite(total) or total<=0:
        raise ValueError('Calculated terminal product has non-positive mass')
    formula=None
    if base_formula and all(g.formula is not None for g in groups):
        base_counts={el:num*n for el,num in parse_formula(base_formula).items()}
        parts=[base_counts]+[parse_formula(g.formula) for g in groups]
        formula=hill_formula(subtract_water(add_formula_counts(*parts),waters))
        total=formula_masses(formula)[0]
    return total,formula,n+blocks


def terminal_series_label(base_label: str, n: int, *, n_term:TerminalGroup|None=None,
                          c_term:TerminalGroup|None=None) -> str:
    sub=str(int(n)).translate(str.maketrans('0123456789','₀₁₂₃₄₅₆₇₈₉'))
    name=f'{base_label}{sub}'
    if n_term: name=f'{n_term.label}–{name}'
    if c_term: name=f'{name}–{c_term.label}'
    return name


def terminal_from_settings(row: Mapping | None) -> TerminalGroup | None:
    if row is None:
        return None
    return TerminalGroup(name=str(row['name']),label=str(row['label']),
                         position=str(row['position']),kind=str(row['kind']),
                         exact_mass=float(row['exact_mass']),formula=row.get('formula'))
