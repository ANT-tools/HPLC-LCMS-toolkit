from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from .formula import MoleculeDefinition


def _require_rdkit():
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, rdMolDescriptors
        try:
            from rdkit.Chem import rdChemDraw
        except Exception:
            rdChemDraw = None
        return Chem, Descriptors, rdMolDescriptors, rdChemDraw
    except Exception as exc:
        raise RuntimeError(
            "ChemDraw import requires RDKit. Install the v0.2 requirements (pip install -r requirements.txt)."
        ) from exc


def read_chemdraw(path: str | Path) -> list[MoleculeDefinition]:
    source = Path(path).expanduser().resolve()
    if source.suffix.lower() not in {".cdxml", ".cdx"}:
        raise ValueError("ChemDraw input must be .cdxml or .cdx")
    Chem, Descriptors, rdMolDescriptors, rdChemDraw = _require_rdkit()
    if source.suffix.lower() == ".cdx" and not Chem.HasChemDrawCDXSupport():
        raise RuntimeError(
            "This RDKit build does not include ChemDraw CDX support. CDXML is supported; "
            "install a current RDKit wheel with ChemDraw CDX support or save the drawing as .cdxml."
        )
    try:
        if rdChemDraw is not None:
            mols = list(rdChemDraw.MolsFromChemDrawFile(str(source)))
        else:
            mols = list(Chem.MolsFromCDXMLFile(str(source)))
    except Exception as exc:
        raise ValueError(f"Could not parse ChemDraw file {source.name}: {exc}") from exc
    out = []
    for i, mol in enumerate(mols, start=1):
        if mol is None or mol.GetNumAtoms() == 0:
            continue
        formula = rdMolDescriptors.CalcMolFormula(mol)
        exact = float(Descriptors.ExactMolWt(mol))
        average = float(Descriptors.MolWt(mol))
        name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") and mol.GetProp("_Name").strip() else f"Structure {i}"
        fragments = len(Chem.GetMolFrags(mol))
        out.append(
            MoleculeDefinition(
                name=name,
                formula=formula,
                exact_mass=exact,
                average_mass=average,
                source=f"ChemDraw {source.suffix.lower()}",
                metadata={"source_path": str(source), "structure_index": str(i), "fragment_count": str(fragments)},
                structure=mol,
            )
        )
    if not out:
        raise ValueError("No molecular structures were found in the ChemDraw file")
    return out


def render_molecule_png(molecule: MoleculeDefinition, size: tuple[int, int] = (340, 220)) -> bytes:
    if molecule.structure is None:
        raise ValueError("No structure is attached to this molecule")
    _Chem, _Descriptors, _rdMolDescriptors, _rdChemDraw = _require_rdkit()
    from rdkit.Chem import Draw
    from io import BytesIO
    img = Draw.MolToImage(molecule.structure, size=size)
    buf = BytesIO()
    img.save(buf, format="PNG")
    return buf.getvalue()
