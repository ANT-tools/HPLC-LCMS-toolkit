from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Iterable
import math

import numpy as np
import pandas as pd

from lcms_toolkit.core.models import MSChannel
from lcms_toolkit.processing.aggregate import AggregatedSpectrum
from lcms_toolkit.chemistry.formula import MoleculeDefinition, formula_masses, oligomer_formula
from lcms_toolkit.chemistry.isotopes import theoretical_isotope_envelope
from lcms_toolkit.chemistry.termini import (TerminalGroup, terminal_product, terminal_series_label,
    amide_terminal_product, amide_terminal_series_label)
from lcms_toolkit.chemistry.amides import AMMONIA_MASS, amide_oligomer_formula, amide_oligomer_mass

WATER_MASS = 18.010565
PROTON_MASS = 1.007276466621

STATUS_NO_SIGNAL = "No signal"
STATUS_STRONG_LOCAL = "Strong local signal"
STATUS_PERSISTENT = "Persistent signal"
STATUS_MASS_WINDOW = "Mass-window signal"

OLIGOHUNTER_STATUS_GUIDE = {
    STATUS_NO_SIGNAL: (
        "No positive intensity was found inside the selected m/z tolerance window "
        "in the aggregated spectrum."
    ),
    STATUS_STRONG_LOCAL: (
        "Signal is present inside the target m/z window and its peak intensity is at "
        "least 5× the local median background in the aggregated spectrum (S/B ≥ 5)."
    ),
    STATUS_PERSISTENT: (
        "Signal is present inside the target m/z window in at least 50% of the raw scans, "
        "but it does not meet the S/B ≥ 5 strong-local-signal criterion (or local "
        "background could not be estimated)."
    ),
    STATUS_MASS_WINDOW: (
        "A positive signal occurs inside the target m/z window, but it has S/B < 5 (when "
        "background is measurable) and is present in fewer than 50% of raw scans."
    ),
}

OLIGOHUNTER_INTERPRETATION_NOTES = (
    "These classes describe evidence at the predicted m/z only. They do not prove that "
    "the signal is the proposed oligomer. Isotope matching in v0.2 is optional supporting "
    "evidence and is not required for a mass-window signal to be reported. Relative intensity "
    "is normalized to the strongest target-window peak in the current search, not to total ion current."
)


@dataclass(frozen=True)
class SearchTarget:
    label: str
    neutral_mass: float
    formula: str | None = None
    n: int | None = None
    composition: str | None = None
    possible_sequences: int | None = None
    n_terminal: str | None = None
    c_terminal: str | None = None
    total_residues: int | None = None


@dataclass(frozen=True)
class OligomerHit:
    target: str
    n: int | None
    formula: str | None
    neutral_mass: float
    expected_mz: float
    observed_mz: float | None
    error_da: float | None
    error_ppm: float | None
    intensity: float
    window_sum: float
    relative_intensity: float
    persistence_pct: float | None
    local_background: float
    signal_to_background: float | None
    isotope_support: str
    isotope_score: float | None
    isotope_peaks_matched: int | None
    isotope_note: str
    possible_sequences: int | None
    status: str
    evidence_basis: str
    n_terminal: str | None = None
    c_terminal: str | None = None
    total_residues: int | None = None


@dataclass
class OligoHunterResult:
    hits: list[OligomerHit]
    monomer_mass: float | None
    n_min: int
    n_max: int
    polarity: str
    tolerance: float
    tolerance_unit: str
    monomer_formula: str | None = None
    monomer_name: str = ""
    charge: int = 1
    isotope_matching: bool = False
    search_mode: str = "oligomer series"
    water_mass: float = WATER_MASS
    bond_loss_formula: str = "H2O"
    bond_loss_mass: float = WATER_MASS
    settings: dict[str, str] = field(default_factory=dict)

    def dataframe(self) -> pd.DataFrame:
        return pd.DataFrame([asdict(hit) for hit in self.hits])


def neutral_oligomer_mass(monomer_mass: float, n: int, water_mass: float = WATER_MASS) -> float:
    if n < 1:
        raise ValueError("n must be >= 1")
    if not (math.isfinite(monomer_mass) and monomer_mass > 0 and math.isfinite(water_mass) and water_mass >= 0):
        raise ValueError("Monomer mass must be finite/positive and water mass finite/nonnegative")
    result = n * monomer_mass - (n - 1) * water_mass
    if not math.isfinite(result) or result <= 0:
        raise ValueError("Calculated oligomer neutral mass is non-positive or non-finite")
    return result


def ion_mz(neutral_mass: float, polarity: str, charge: int = 1) -> float:
    if not isinstance(charge, int) or charge < 1:
        raise ValueError("charge must be an integer >= 1")
    if not math.isfinite(neutral_mass) or neutral_mass <= 0:
        raise ValueError("neutral mass must be positive and finite")
    p = polarity.lower()
    if p == "positive":
        result = (neutral_mass + charge * PROTON_MASS) / charge
    elif p == "negative":
        result = (neutral_mass - charge * PROTON_MASS) / charge
    else:
        raise ValueError("polarity must be 'positive' or 'negative'")
    if not math.isfinite(result) or result <= 0:
        raise ValueError("Calculated ion m/z must be positive and finite")
    return result


def _tolerance_da(target: float, tolerance: float, tolerance_unit: str) -> float:
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Tolerance must be positive and finite")
    unit = tolerance_unit.lower().strip()
    if unit == "ppm":
        return target * tolerance * 1e-6
    if unit in {"da", "dalton", "daltons"}:
        return tolerance
    raise ValueError("tolerance_unit must be 'Da' or 'ppm'")


def _target_signal(mz: np.ndarray, intensity: np.ndarray, target: float, tolerance: float, tolerance_unit: str):
    """Return the strongest signal in a target window using sorted m/z lookup.

    Toolkit readers and aggregated spectra keep m/z arrays sorted. searchsorted
    avoids allocating a full-length Boolean mask for every target and every raw
    scan, which materially improves large OligoHunter searches.
    """
    tol = _tolerance_da(target, tolerance, tolerance_unit)
    lo = int(np.searchsorted(mz, target - tol, side="left"))
    hi = int(np.searchsorted(mz, target + tol, side="right"))
    if hi <= lo:
        return None, 0.0, 0.0
    local_mz = mz[lo:hi]
    local_i = intensity[lo:hi]
    if local_i.size == 0 or not np.any(np.isfinite(local_i)):
        return None, 0.0, 0.0
    best = int(np.nanargmax(local_i))
    positive_peak = float(local_i[best])
    # A baseline-corrected negative window is not a detected MS peak.
    if positive_peak <= 0:
        return None, 0.0, float(np.nansum(local_i))
    return float(local_mz[best]), positive_peak, float(np.nansum(local_i))


def _local_background(mz: np.ndarray, intensity: np.ndarray, target: float, tol_da: float) -> float:
    outer = max(0.75, tol_da * 5)
    guard = max(tol_da * 1.5, 0.05)
    lo = int(np.searchsorted(mz, target - outer, side="left"))
    hi = int(np.searchsorted(mz, target + outer, side="right"))
    if hi <= lo:
        return 0.0
    local_mz = mz[lo:hi]
    local_i = intensity[lo:hi]
    keep = np.abs(local_mz - target) > guard
    vals = local_i[keep]
    if vals.size == 0:
        return 0.0
    return float(np.median(vals))


def _isotope_evidence(
    spectrum: AggregatedSpectrum,
    *,
    formula: str | None,
    expected_mz: float,
    monoisotopic_intensity: float,
    charge: int,
    tolerance: float,
    tolerance_unit: str,
    enabled: bool,
    max_index: int = 4,
    min_theoretical_pct: float = 0.5,
) -> tuple[str, float | None, int | None, str]:
    if not enabled:
        return "Not evaluated", None, None, "Isotope matching is disabled."
    if not formula:
        return "Unavailable", None, None, "A molecular formula is required for theoretical isotope-envelope matching."
    if monoisotopic_intensity <= 0:
        return "No target signal", 0.0, 0, "The monoisotopic target-window signal is absent."

    try:
        envelope = theoretical_isotope_envelope(formula, max_index=max_index)
    except Exception as exc:
        return "Unavailable", None, None, f"Could not calculate theoretical isotope envelope: {exc}"

    candidates = [p for p in envelope if p.index >= 1 and p.relative_intensity >= min_theoretical_pct]
    if not candidates:
        return "No informative isotopes", None, 0, "No M+1 or higher isotope exceeds the configured theoretical-intensity cutoff."

    predicted = []
    observed = []
    matched = 0
    details = []
    for peak in candidates:
        iso_mz = expected_mz + peak.mass_shift / charge
        obs_mz, obs_i, _ = _target_signal(spectrum.mz, spectrum.intensity, iso_mz, tolerance, tolerance_unit)
        pred_ratio = peak.relative_intensity / 100.0
        obs_ratio = obs_i / monoisotopic_intensity if monoisotopic_intensity > 0 else 0.0
        predicted.append(pred_ratio)
        observed.append(obs_ratio)
        tol_da = _tolerance_da(iso_mz, tolerance, tolerance_unit)
        bg = _local_background(spectrum.mz, spectrum.intensity, iso_mz, tol_da)
        threshold = max(0.0, bg * 1.5)
        is_match = obs_i > threshold if bg > 0 else obs_i > 0
        if is_match:
            matched += 1
        details.append(f"M+{peak.index}: theo {peak.relative_intensity:.1f}%, obs {100*obs_ratio:.1f}%")

    pred = np.asarray(predicted, dtype=float)
    obs = np.asarray(observed, dtype=float)
    # Ratio error is intentionally strict about missing peaks but kept only as
    # supporting evidence; it never suppresses the mass-window result.
    denom = np.maximum(pred, 0.05)
    relative_error = float(np.mean(np.minimum(np.abs(obs - pred) / denom, 1.0)))
    score = 100.0 * (1.0 - relative_error)

    if matched >= 2 and score >= 70:
        support = "Pattern supported"
    elif matched >= 1:
        support = "Partial support"
    else:
        support = "No supporting isotopes"
    note = f"{matched}/{len(candidates)} informative isotope peaks matched; pattern score {score:.1f}/100. " + "; ".join(details)
    return support, score, matched, note


def _classify(row: dict) -> tuple[str, str]:
    if row["observed_mz"] is None or row["intensity"] <= 0:
        return STATUS_NO_SIGNAL, "No positive signal inside the selected tolerance window."
    if row["signal_to_background"] is not None and row["signal_to_background"] >= 5:
        return STATUS_STRONG_LOCAL, f"Aggregated-spectrum S/B = {row['signal_to_background']:.3g} (criterion: ≥ 5)."
    if row["persistence_pct"] is not None and row["persistence_pct"] >= 50:
        if row["signal_to_background"] is None:
            basis = f"Signal present in {row['persistence_pct']:.1f}% of scans (criterion: ≥ 50%); local S/B unavailable."
        else:
            basis = f"Signal present in {row['persistence_pct']:.1f}% of scans (criterion: ≥ 50%); S/B = {row['signal_to_background']:.3g} < 5."
        return STATUS_PERSISTENT, basis
    if row["persistence_pct"] is None:
        if row["signal_to_background"] is None:
            basis = "Signal found within tolerance; scan persistence is unavailable for this pre-aggregated spectrum; local S/B unavailable."
        else:
            basis = f"Signal found within tolerance; scan persistence is unavailable for this pre-aggregated spectrum; S/B = {row['signal_to_background']:.3g} < 5."
    elif row["signal_to_background"] is None:
        basis = f"Signal found within tolerance; persistence = {row['persistence_pct']:.1f}% (< 50%); local S/B unavailable."
    else:
        basis = f"Signal found within tolerance; persistence = {row['persistence_pct']:.1f}% (< 50%) and S/B = {row['signal_to_background']:.3g} < 5."
    return STATUS_MASS_WINDOW, basis


def search_targets(
    spectrum: AggregatedSpectrum,
    channel: MSChannel,
    targets: Iterable[SearchTarget],
    *,
    polarity: str | None = None,
    charge: int = 1,
    tolerance: float = 0.3,
    tolerance_unit: str = "Da",
    isotope_matching: bool = False,
    isotope_max_index: int = 4,
    search_mode: str = "target list",
    monomer_name: str = "",
    monomer_mass: float | None = None,
    monomer_formula: str | None = None,
    n_min: int = 1,
    n_max: int = 1,
    bond_loss_formula: str = "H2O",
) -> OligoHunterResult:
    if bond_loss_formula not in {"H2O", "NH3"}:
        raise ValueError("Bond loss must be H2O or NH3")
    targets = list(targets)
    if not targets:
        raise ValueError("No OligoHunter targets were generated")
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be positive and finite")
    if charge < 1:
        raise ValueError("charge must be >= 1")
    polarity = (polarity or channel.polarity).lower()
    persistence_available = channel.metadata.get("persistence_available", "true").lower() != "false"

    provisional = []
    max_signal = 0.0
    for target in targets:
        expected = ion_mz(target.neutral_mass, polarity, charge=charge)
        observed, peak_intensity, window_sum = _target_signal(
            spectrum.mz, spectrum.intensity, expected, tolerance, tolerance_unit
        )
        max_signal = max(max_signal, peak_intensity)
        tol_da = _tolerance_da(expected, tolerance, tolerance_unit)

        if persistence_available:
            per_scan = []
            for scan in channel.scans:
                _, value, _ = _target_signal(scan.mz, scan.intensity, expected, tolerance, tolerance_unit)
                per_scan.append(value)
            per_scan_arr = np.asarray(per_scan, dtype=float)
            persistence = 100.0 * float(np.mean(per_scan_arr > 0)) if per_scan_arr.size else 0.0
        else:
            persistence = None

        background = _local_background(spectrum.mz, spectrum.intensity, expected, tol_da)
        sb = None if background <= 0 else peak_intensity / background
        error_da = None if observed is None else observed - expected
        error_ppm = None if observed is None else error_da / expected * 1e6
        iso_support, iso_score, iso_matched, iso_note = _isotope_evidence(
            spectrum,
            formula=target.formula,
            expected_mz=expected,
            monoisotopic_intensity=peak_intensity,
            charge=charge,
            tolerance=tolerance,
            tolerance_unit=tolerance_unit,
            enabled=isotope_matching,
            max_index=isotope_max_index,
        )
        provisional.append(
            dict(
                target=target.label,
                n=target.n,
                formula=target.formula,
                neutral_mass=target.neutral_mass,
                expected_mz=expected,
                observed_mz=observed,
                error_da=error_da,
                error_ppm=error_ppm,
                intensity=peak_intensity,
                window_sum=window_sum,
                persistence_pct=persistence,
                local_background=background,
                signal_to_background=sb,
                isotope_support=iso_support,
                isotope_score=iso_score,
                isotope_peaks_matched=iso_matched,
                isotope_note=iso_note,
                possible_sequences=target.possible_sequences,
                n_terminal=target.n_terminal,
                c_terminal=target.c_terminal,
                total_residues=target.total_residues,
            )
        )

    hits = []
    for row in provisional:
        rel = 0.0 if max_signal <= 0 else 100.0 * row["intensity"] / max_signal
        status, evidence_basis = _classify(row)
        hits.append(OligomerHit(relative_intensity=rel, status=status, evidence_basis=evidence_basis, **row))

    return OligoHunterResult(
        hits=hits,
        monomer_mass=monomer_mass,
        monomer_formula=monomer_formula,
        monomer_name=monomer_name,
        n_min=n_min,
        n_max=n_max,
        polarity=polarity,
        tolerance=tolerance,
        tolerance_unit=tolerance_unit,
        charge=charge,
        isotope_matching=isotope_matching,
        search_mode=search_mode,
        bond_loss_formula=bond_loss_formula,
        bond_loss_mass=AMMONIA_MASS if bond_loss_formula=="NH3" else WATER_MASS,
        settings={
            "condensation_loss_formula":bond_loss_formula,
            "condensation_loss_exact_mass":f"{(AMMONIA_MASS if bond_loss_formula=='NH3' else WATER_MASS):.9f}",
            "search_mode": search_mode,
            "polarity": polarity,
            "charge": str(charge),
            "tolerance": f"{tolerance:g} {tolerance_unit}",
            "isotope_matching": str(bool(isotope_matching)),
            "isotope_max_index": str(isotope_max_index),
        },
    )


def add_terminals_to_target(target: SearchTarget, *,
                            n_terminal: TerminalGroup | None = None,
                            c_terminal: TerminalGroup | None = None,
                            water_mass: float = WATER_MASS,
                            bond_loss_formula: str = "H2O") -> SearchTarget:
    """Attach a terminal group to an already-condensed composition/sequence.

    `target.n` remains the existing number of repeat residues, so the
    arbitrary mixed-composition length is not reset to 1.
    """
    if n_terminal is None and c_terminal is None:
        return target
    if bond_loss_formula == "NH3":
        neutral,formula,residues=amide_terminal_product(
            target.neutral_mass,1,base_formula=target.formula,
            n_term=n_terminal,c_term=c_terminal)
    elif bond_loss_formula == "H2O":
        neutral,formula,residues=terminal_product(
            target.neutral_mass,1,base_formula=target.formula,
            n_term=n_terminal,c_term=c_terminal,water_mass=water_mass)
    else:
        raise ValueError("Bond loss must be H2O or NH3")
    name=(n_terminal.label+'–' if n_terminal else '')+target.label
    if c_terminal:
        if (bond_loss_formula=='NH3' and name.endswith('–NH₂') and
            (c_terminal.kind=='block' or c_terminal.name=='C-terminal methyl ester')):
            # Substituting/adding a final C-terminal residue removes the
            # original CONH2, so never report both terminal groups at once.
            name=name[:-len('–NH₂')]
        name+='–'+c_terminal.label
    return SearchTarget(
        label=name,neutral_mass=neutral,formula=formula,
        n=target.n,composition=target.composition,
        possible_sequences=target.possible_sequences,
        n_terminal=n_terminal.label if n_terminal else None,
        c_terminal=c_terminal.label if c_terminal else None,
        total_residues=((target.total_residues if target.total_residues is not None else target.n)
                        +residues-1 if target.total_residues is not None or target.n is not None else None))


def run_oligohunter(
    spectrum: AggregatedSpectrum,
    channel: MSChannel,
    *,
    monomer_mass: float,
    monomer_formula: str | None = None,
    monomer_name: str = "Monomer",
    n_min: int = 2,
    n_max: int = 15,
    polarity: str | None = None,
    charge: int = 1,
    tolerance: float = 0.3,
    tolerance_unit: str = "Da",
    water_mass: float = WATER_MASS,
    isotope_matching: bool = False,
    isotope_max_index: int = 4,
    persistence_threshold_fraction: float = 0.0,  # retained for API compatibility
    n_terminal: TerminalGroup | None = None,
    c_terminal: TerminalGroup | None = None,
    include_unmodified: bool = False,
    bond_loss_formula: str = "H2O",
) -> OligoHunterResult:
    if not math.isfinite(monomer_mass) or monomer_mass <= 0:
        raise ValueError("monomer mass must be positive and finite")
    if n_min < 1 or n_max < n_min:
        raise ValueError("invalid oligomer range")
    if bond_loss_formula not in {"H2O","NH3"}:
        raise ValueError("Bond loss must be H2O or NH3")
    amide_exchange = bond_loss_formula == "NH3"

    targets = []
    modified = n_terminal is not None or c_terminal is not None
    if modified:
        label_base = monomer_name
        # Readable conventional amino-acid symbols when available; arbitrary
        # formulas, sequences and manually named units retain their names.
        from lcms_toolkit.chemistry.amino_acids import amino_acid_library
        for aa in amino_acid_library():
            if monomer_name.casefold() in {aa.name.casefold(),aa.three.casefold(),
                                          f"{aa.name} amide".casefold()}:
                label_base=aa.three
                break
    for n in range(n_min, n_max + 1):
        if modified:
            if amide_exchange:
                neutral,formula,residues=amide_terminal_product(
                    monomer_mass,n,base_formula=monomer_formula,
                    n_term=n_terminal,c_term=c_terminal)
            else:
                neutral,formula,residues = terminal_product(
                    monomer_mass,n,base_formula=monomer_formula,
                    n_term=n_terminal,c_term=c_terminal,water_mass=water_mass)
            targets.append(SearchTarget(
                label=(amide_terminal_series_label(label_base,n,n_term=n_terminal,c_term=c_terminal)
                       if amide_exchange else terminal_series_label(label_base,n,n_term=n_terminal,c_term=c_terminal)),
                neutral_mass=neutral,formula=formula,n=n,
                n_terminal=n_terminal.label if n_terminal else None,
                c_terminal=c_terminal.label if c_terminal else None,
                total_residues=residues))
        if not modified or include_unmodified:
            formula = (amide_oligomer_formula(monomer_formula,n) if amide_exchange else oligomer_formula(monomer_formula,n)) if monomer_formula else None
            neutral = formula_masses(formula)[0] if formula else (amide_oligomer_mass(monomer_mass,n) if amide_exchange else neutral_oligomer_mass(monomer_mass,n,water_mass))
            if amide_exchange:
                from lcms_toolkit.chemistry.amino_acids import amino_acid_library
                aa = next((a for a in amino_acid_library() if monomer_name.casefold() in
                           {f"{a.name} amide".casefold(),a.name.casefold(),a.three.casefold()}),None)
                short=aa.three if aa else monomer_name.replace(" amide", "")
                label=amide_terminal_series_label(short,n)
            else:
                label=f"{monomer_name} × {n}"
            targets.append(SearchTarget(label=label, neutral_mass=neutral, formula=formula,
                                        n=n,total_residues=n))

    result = search_targets(
        spectrum,
        channel,
        targets,
        polarity=polarity,
        charge=charge,
        tolerance=tolerance,
        tolerance_unit=tolerance_unit,
        isotope_matching=isotope_matching,
        isotope_max_index=isotope_max_index,
        search_mode=(("terminal-modified amide-exchange series" if modified else "amide-exchange oligomer series")
                     if amide_exchange else ("terminal-modified oligomer series" if modified else "oligomer series")),
        monomer_name=monomer_name,
        monomer_mass=monomer_mass,
        monomer_formula=monomer_formula,
        n_min=n_min,
        n_max=n_max,
        bond_loss_formula=bond_loss_formula,
    )
    result.water_mass = water_mass
    result.bond_loss_formula=bond_loss_formula
    result.bond_loss_mass=AMMONIA_MASS if amide_exchange else water_mass
    result.settings.update({
        "monomer_chemistry": "alpha-amino-acid carboxamide (CONH2)" if amide_exchange else "free amino-acid acid (COOH)",
        "condensation_loss_formula": bond_loss_formula,
        "condensation_loss_exact_mass": f"{result.bond_loss_mass:.9f}",
        "condensation_mechanism": "amine substitution at carboxamide, loss of NH3" if amide_exchange else "peptide dehydration, loss of H2O",
    })
    if modified:
        from dataclasses import asdict
        import json
        result.settings.update({
            'terminal_n': json.dumps(asdict(n_terminal)) if n_terminal else '',
            'terminal_c': json.dumps(asdict(c_terminal)) if c_terminal else '',
            'terminal_include_unmodified':str(bool(include_unmodified)),
            'repeat_count_definition':'n is the count of base repeat units; attached terminal blocks add residues',
        })
    return result
