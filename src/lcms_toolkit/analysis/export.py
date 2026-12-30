from __future__ import annotations

from pathlib import Path

from .oligohunter import OligoHunterResult, OLIGOHUNTER_STATUS_GUIDE, OLIGOHUNTER_INTERPRETATION_NOTES


def interpretation_rows():
    rows = [("Evidence class", "Meaning")]
    rows.extend(OLIGOHUNTER_STATUS_GUIDE.items())
    rows.append(("Important note", OLIGOHUNTER_INTERPRETATION_NOTES))
    rows.extend([
        ("Isotope: Pattern supported", "Formula-based supporting evidence: at least two informative isotope peaks were found and the current envelope score is at least 70/100. This is not proof of identity."),
        ("Isotope: Partial support", "At least one informative theoretical isotope has a corresponding signal, but the full envelope criterion is not met."),
        ("Isotope: No supporting isotopes", "The target mass-window signal may still be real; the expected isotope peaks were not sufficiently observed. This class never rejects a target by itself."),
    ])
    return rows


def export_oligohunter(result: OligoHunterResult, path: str | Path, *, columns: list[str] | None = None) -> list[Path]:
    dest = Path(path)
    suffix = dest.suffix.lower()
    table = result.dataframe()
    if columns is not None:
        valid = [c for c in columns if c in table.columns]
        if valid:
            table = table.loc[:, valid]
    if suffix == ".xlsx":
        import pandas as pd
        with pd.ExcelWriter(dest, engine="openpyxl") as writer:
            table.to_excel(writer, sheet_name="Results", index=False)
            settings = {
                "Search mode": result.search_mode,
                "Monomer/name": result.monomer_name,
                "Monomer exact mass": result.monomer_mass,
                "Monomer formula": result.monomer_formula,
                "n minimum": result.n_min,
                "n maximum": result.n_max,
                "Polarity": result.polarity,
                "Charge": result.charge,
                "Tolerance": result.tolerance,
                "Tolerance unit": result.tolerance_unit,
                "Condensation loss formula": result.bond_loss_formula,
                "Condensation loss mass (Da)": result.bond_loss_mass,
                "Isotope matching": result.isotope_matching,
            }
            for key, value in result.settings.items():
                settings.setdefault(key.replace("_", " ").title(), value)
            pd.DataFrame(list(settings.items()), columns=["Setting", "Value"]).to_excel(writer, sheet_name="Analysis settings", index=False)
            pd.DataFrame(interpretation_rows()[1:], columns=interpretation_rows()[0]).to_excel(writer, sheet_name="Interpretation", index=False)
        return [dest]
    if suffix == ".csv":
        table.to_csv(dest, index=False)
        legend = dest.with_name(dest.stem + "_interpretation.txt")
        lines = ["OligoHunter interpretation legend", "", OLIGOHUNTER_INTERPRETATION_NOTES, ""]
        lines += [f"Monomer: {result.monomer_name}",
                  f"Bond-forming loss: {result.bond_loss_formula} ({result.bond_loss_mass:.8f} Da)",
                  "For NH3 series: the final peptide has one C-terminal CONH2; n is the number of amino-acid amide monomers.", ""]
        if result.settings.get('terminal_n') or result.settings.get('terminal_c') or result.settings.get('terminal_config'):
            lines += ["", "Terminal chemistry used in this search:"]
            for name in ('terminal_n','terminal_c','terminal_config','terminal_length_definition','repeat_count_definition'):
                if result.settings.get(name):
                    lines += [f'{name}: {result.settings[name]}']
            lines += ["n counts repeated monomers; N-terminal acid blocks lose H2O, C-terminal blocks on amide-exchange chains lose NH3, and normal acid chains lose H2O.", ""]
        for label, desc in OLIGOHUNTER_STATUS_GUIDE.items():
            lines.extend([label, desc, ""])
        lines.extend([
            "Isotope matching",
            "Formula-based isotope matching is supporting evidence only in v0.2. Pattern supported/partial/no support never replaces the mass-window evidence class.",
        ])
        legend.write_text("\n".join(lines), encoding="utf-8")
        return [dest, legend]
    raise ValueError("OligoHunter export must be .xlsx or .csv")
