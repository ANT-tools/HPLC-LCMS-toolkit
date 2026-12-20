from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations_with_replacement
from math import factorial, comb
from pathlib import Path
import json
import re

from .formula import (
    MoleculeDefinition,
    add_formula_counts,
    formula_masses,
    hill_formula,
    molecule_from_formula,
    parse_formula,
    subtract_water,
)


@dataclass(frozen=True)
class AminoAcid:
    name: str
    three: str
    one: str
    formula: str
    custom: bool = False

    @property
    def exact_mass(self) -> float:
        return formula_masses(self.formula)[0]

    @property
    def average_mass(self) -> float:
        return formula_masses(self.formula)[1]


_CANONICAL = [
    AminoAcid("Alanine", "Ala", "A", "C3H7NO2"),
    AminoAcid("Arginine", "Arg", "R", "C6H14N4O2"),
    AminoAcid("Asparagine", "Asn", "N", "C4H8N2O3"),
    AminoAcid("Aspartic acid", "Asp", "D", "C4H7NO4"),
    AminoAcid("Cysteine", "Cys", "C", "C3H7NO2S"),
    AminoAcid("Glutamine", "Gln", "Q", "C5H10N2O3"),
    AminoAcid("Glutamic acid", "Glu", "E", "C5H9NO4"),
    AminoAcid("Glycine", "Gly", "G", "C2H5NO2"),
    AminoAcid("Histidine", "His", "H", "C6H9N3O2"),
    AminoAcid("Isoleucine", "Ile", "I", "C6H13NO2"),
    AminoAcid("Leucine", "Leu", "L", "C6H13NO2"),
    AminoAcid("Lysine", "Lys", "K", "C6H14N2O2"),
    AminoAcid("Methionine", "Met", "M", "C5H11NO2S"),
    AminoAcid("Phenylalanine", "Phe", "F", "C9H11NO2"),
    AminoAcid("Proline", "Pro", "P", "C5H9NO2"),
    AminoAcid("Serine", "Ser", "S", "C3H7NO3"),
    AminoAcid("Threonine", "Thr", "T", "C4H9NO3"),
    AminoAcid("Tryptophan", "Trp", "W", "C11H12N2O2"),
    AminoAcid("Tyrosine", "Tyr", "Y", "C9H11NO3"),
    AminoAcid("Valine", "Val", "V", "C5H11NO2"),
]


def canonical_amino_acids() -> list[AminoAcid]:
    return list(_CANONICAL)


def _custom_library_path() -> Path:
    return Path.home() / ".hplc_lcms_toolkit" / "amino_acids.json"


def load_custom_amino_acids(path: Path | None = None) -> list[AminoAcid]:
    source = path or _custom_library_path()
    if not source.exists():
        return []
    try:
        payload = json.loads(source.read_text(encoding="utf-8"))
    except Exception:
        return []
    out = []
    for row in payload if isinstance(payload, list) else []:
        try:
            aa = AminoAcid(
                str(row["name"]), str(row["three"]), str(row.get("one", "")),
                hill_formula(parse_formula(str(row["formula"]))), custom=True,
            )
            out.append(aa)
        except Exception:
            continue
    return out


def save_custom_amino_acid(aa: AminoAcid, path: Path | None = None) -> None:
    if not aa.custom:
        aa = AminoAcid(aa.name, aa.three, aa.one, aa.formula, custom=True)
    source = path or _custom_library_path()
    source.parent.mkdir(parents=True, exist_ok=True)
    existing = load_custom_amino_acids(source)
    by_three = {x.three.lower(): x for x in existing}
    by_three[aa.three.lower()] = aa
    payload = [
        {"name": x.name, "three": x.three, "one": x.one, "formula": x.formula}
        for x in sorted(by_three.values(), key=lambda x: x.three.lower())
    ]
    source.write_text(json.dumps(payload, indent=2), encoding="utf-8")


def amino_acid_library(include_custom: bool = True) -> list[AminoAcid]:
    values = canonical_amino_acids()
    if include_custom:
        values.extend(load_custom_amino_acids())
    return values


def amino_acid_lookup(include_custom: bool = True) -> dict[str, AminoAcid]:
    lookup: dict[str, AminoAcid] = {}
    for aa in amino_acid_library(include_custom):
        for key in {aa.name.lower(), aa.three.lower(), aa.one.lower()}:
            if key:
                lookup[key] = aa
    return lookup


def parse_sequence(text: str, *, include_custom: bool = True) -> list[AminoAcid]:
    raw = text.strip()
    if not raw:
        raise ValueError("Amino-acid sequence is empty")
    lookup = amino_acid_lookup(include_custom)

    # Hyphen/space/comma-separated names or three-letter codes.
    if re.search(r"[-,\s]", raw):
        tokens = [t for t in re.split(r"[-,\s]+", raw) if t]
    elif len(raw) > 1 and raw.lower() not in lookup:
        # Compact one-letter sequence, e.g. GAG.
        tokens = list(raw)
    else:
        tokens = [raw]

    out = []
    for token in tokens:
        aa = lookup.get(token.lower())
        if aa is None:
            raise ValueError(f"Unknown amino acid '{token}'. Add it as a custom amino acid or check the sequence.")
        out.append(aa)
    return out


def sequence_molecule(text: str) -> MoleculeDefinition:
    aas = parse_sequence(text)
    counts: dict[str, int] = {}
    for aa in aas:
        counts = add_formula_counts(counts, parse_formula(aa.formula))
    counts = subtract_water(counts, len(aas) - 1)
    formula = hill_formula(counts)
    exact, average = formula_masses(counts)
    label = "-".join(aa.three for aa in aas)
    one_letter = "".join(aa.one or "?" for aa in aas)
    return MoleculeDefinition(
        name=label,
        formula=formula,
        exact_mass=exact,
        average_mass=average,
        source="amino-acid sequence",
        metadata={"sequence_three_letter": label, "sequence_one_letter": one_letter, "residue_count": str(len(aas))},
    )


def mixed_composition_molecules(codes: list[str], min_length: int, max_length: int, *, max_targets: int = 5000) -> list[tuple[int, str, MoleculeDefinition, int]]:
    """Generate unique compositions, collapsing sequence permutations at MS1 level.

    Returns (length, composition_label, molecule, number_of_ordered_sequences).
    """
    lookup = amino_acid_lookup()
    aas: list[AminoAcid] = []
    for code in codes:
        aa = lookup.get(code.lower())
        if aa is None:
            raise ValueError(f"Unknown amino acid '{code}'")
        if aa.three.lower() not in {x.three.lower() for x in aas}:
            aas.append(aa)
    if not aas:
        raise ValueError("Choose at least one amino acid")
    if min_length < 1 or max_length < min_length:
        raise ValueError("Invalid composition length range")
    target_count = sum(comb(len(aas) + length - 1, length) for length in range(min_length, max_length + 1))
    if target_count > max_targets:
        raise ValueError(
            f"This mixed-composition request generates {target_count:,} unique MS1 compositions. "
            f"Reduce the amino-acid set or length range (current safety limit: {max_targets:,})."
        )

    out = []
    # combinations_with_replacement directly represents unique MS1 compositions.
    for length in range(min_length, max_length + 1):
        for combo in combinations_with_replacement(range(len(aas)), length):
            multiplicities = [combo.count(i) for i in range(len(aas))]
            counts: dict[str, int] = {}
            label_parts = []
            denom = 1
            for aa, mult in zip(aas, multiplicities):
                if mult:
                    counts = add_formula_counts(counts, {el: n * mult for el, n in parse_formula(aa.formula).items()})
                    label_parts.append(f"{aa.three}{mult if mult != 1 else ''}")
                    denom *= factorial(mult)
            counts = subtract_water(counts, length - 1)
            formula = hill_formula(counts)
            exact, average = formula_masses(counts)
            seq_count = factorial(length) // denom
            label = " ".join(label_parts)
            mol = MoleculeDefinition(
                name=label,
                formula=formula,
                exact_mass=exact,
                average_mass=average,
                source="mixed amino-acid composition",
                metadata={"length": str(length), "possible_sequences": str(seq_count)},
            )
            out.append((length, label, mol, seq_count))
    return out
