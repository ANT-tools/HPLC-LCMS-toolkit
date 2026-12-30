"""C-terminal amino-acid amide monomers and NH3-exchange oligomer masses.

Only the *alpha-carboxyl* terminus is modeled as -CONH2. An amino acid
R-CH(NH2)-COOH becomes R-CH(NH2)-CONH2 (net +N+H-O).  If n such amides
are joined by aminolysis of a carboxamide, n-1 NH3 molecules depart.
The result is an alpha-peptide with one terminal -CONH2 group.
This is a molecular-composition hypothesis, not a reaction mechanism proof.
"""
from __future__ import annotations

import math
from .formula import (MoleculeDefinition, parse_formula, hill_formula,
                      formula_masses, scale_formula_counts, add_formula_counts)

AMMONIA_FORMULA = "H3N"
AMMONIA_MASS = formula_masses(AMMONIA_FORMULA)[0]


def amino_acid_amide_formula(acid_formula: str) -> str:
    """Convert the alpha-COOH of an amino-acid formula to alpha-CONH2.

    Side-chain amides (Asn/Gln) stay as they are; no side-chain chemistry
    is asserted. A formula alone cannot establish regioselectivity.
    """
    c = parse_formula(acid_formula)
    if c.get("O", 0) < 2 or c.get("H", 0) < 1 or c.get("C", 0) < 1:
        raise ValueError("Expected an amino acid with a free alpha-carboxyl group (COOH)")
    c["O"] -= 1
    c["N"] = c.get("N", 0) + 1
    c["H"] = c.get("H", 0) + 1
    return hill_formula(c)


def amide_molecule(aa) -> MoleculeDefinition:
    f = amino_acid_amide_formula(aa.formula)
    exact, average = formula_masses(f)
    return MoleculeDefinition(name=f"{aa.name} amide",formula=f,
                              exact_mass=exact,average_mass=average,
                              source=f"alpha-amino acid carboxamide ({aa.three})",
                              metadata={"amide_exchange":"NH3", "amino_acid":aa.name,
                                        "short_code":aa.three})


def subtract_ammonia(counts: dict[str,int], quantity: int) -> dict[str,int]:
    if not isinstance(quantity,int) or quantity < 0:
        raise ValueError("Ammonia loss count must be a nonnegative integer")
    out = dict(counts)
    out["N"] = out.get("N",0) - quantity
    out["H"] = out.get("H",0) - 3*quantity
    if out["N"] < 0 or out["H"] < 0:
        raise ValueError("Ammonia loss is incompatible with the molecular formula")
    return {e:n for e,n in out.items() if n}


def amide_oligomer_formula(monomer_formula: str,n: int) -> str:
    if not isinstance(n,int) or n < 1:
        raise ValueError("n must be a positive integer")
    return hill_formula(subtract_ammonia(scale_formula_counts(parse_formula(monomer_formula),n),n-1))


def amide_oligomer_mass(monomer_mass: float,n: int,ammonia_mass:float=AMMONIA_MASS) -> float:
    if not isinstance(n,int) or n < 1 or not math.isfinite(monomer_mass) or monomer_mass <= 0:
        raise ValueError("Invalid monomer mass or oligomer length")
    if not math.isfinite(ammonia_mass) or ammonia_mass <= 0:
        raise ValueError("Invalid ammonia mass")
    mass = n*monomer_mass-(n-1)*ammonia_mass
    if not math.isfinite(mass) or mass <= 0:
        raise ValueError("Amide oligomer mass must be positive")
    return mass


def mixed_amide_composition_molecules(codes, min_length, max_length, *, max_targets=5000):
    """Mixed alpha-amino-acid amides give a C-terminal amide peptide.

    Any ordering of identical residue multiset gives the same MS1 formula.
    Converting the ordinary peptide's terminal acid to amide is exactly
    equivalent to subtracting (n-1) NH3 from n amidated amino acids.
    """
    from .amino_acids import mixed_composition_molecules
    ordinary=mixed_composition_molecules(codes,min_length,max_length,max_targets=max_targets)
    out=[]
    for n,label,mol,possible_sequences in ordinary:
        f=amino_acid_amide_formula(mol.formula)
        exact,avg=formula_masses(f)
        meta=dict(mol.metadata)
        meta.update({"amide_exchange":"NH3","terminus":"CONH2"})
        result=MoleculeDefinition(name=f"{label}–NH₂",formula=f,exact_mass=exact,
                                  average_mass=avg,source="mixed amino-acid amides",
                                  metadata=meta)
        out.append((n,result.name,result,possible_sequences))
    return out
