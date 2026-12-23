"""Validated, reproducible compositional (100% stacked) plot preparation.

Distinguish molecule amounts from residue equivalents. Importantly, percentages
are conditional on the supplied, assigned species; this module cannot infer
absolute conversion or a mass balance from partial NMR assignments.

Replicate observations are normalized independently before aggregation. The
sample SD is computed across independent replicate reactions at EACH cycle.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence
import re

import numpy as np
import pandas as pd

MODE_RESIDUE_WEIGHTED = "Molecule amounts → residue fractions"
MODE_RESIDUE_EQUIVALENTS = "Residue equivalents → residue fractions"
MODE_MOLECULAR = "Molecule amounts → molecular fractions"
MODES = (MODE_RESIDUE_WEIGHTED, MODE_RESIDUE_EQUIVALENTS, MODE_MOLECULAR)

SUBSCRIPT_DIGITS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def infer_glycine_residues(label: str) -> int | None:
    """Guess from explicit glycine formulas only; never infer unknown species.

    DKP is treated as cyclo(Gly-Gly) *for the user's specific glycine study*;
    this default is editable in the GUI. A generic mixed-residue DKP must be
    reassigned by the analyst before quantitative use.
    """
    clean = str(label).strip().translate(SUBSCRIPT_DIGITS)
    low = re.sub(r"\s+", "", clean).lower()
    if low in {"dkp", "cyclo(gly-gly)", "cyclogly-gly", "cyclo(glygly)", "cyclo(gly2)"}:
        return 2
    match = re.fullmatch(r"gly(?:cine)?(?:[-_]?([1-9]\d*))?(?:[-_]?nh2|[-_]?amide)?", low)
    return int(match.group(1)) if match and match.group(1) else (1 if match else None)


def _sorted_cycles(values: Sequence) -> list:
    """Sort numeric cycles numerically; keep order of appearance for labels."""
    unique = list(dict.fromkeys(values))
    try:
        parsed = [float(v) for v in unique]
        if all(np.isfinite(v) for v in parsed) and len(set(parsed)) == len(unique):
            return [x for _, x in sorted(zip(parsed, unique), key=lambda k: k[0])]
    except (TypeError, ValueError):
        pass
    return unique


@dataclass(frozen=True)
class CompositionResult:
    cycles: tuple
    species: tuple[str, ...]
    basis: str
    residue_counts: dict[str, int]
    per_replicate: pd.DataFrame  # cycle/replicate species-normalized percentages
    mean: pd.DataFrame           # cycle, species percentages, N, assigned totals
    sd: pd.DataFrame             # cycle, species sample standard deviations, NaN when n<2
    has_replicates: bool

    def export_table(self) -> pd.DataFrame:
        out = self.mean.copy()
        for name in self.species:
            out[f"{name} SD"] = self.sd[name].to_numpy(dtype=float)
        return out


def build_composition(frame: pd.DataFrame, *, cycle_column: str,
                      species_columns: Sequence[str],
                      residue_counts: Mapping[str, int] | None = None,
                      basis: str = MODE_RESIDUE_WEIGHTED,
                      replicate_column: str | None = None) -> CompositionResult:
    """Build 100%-normalized species distribution at each observed cycle.

    Missing, negative or infinite inputs are rejected, never silently replaced
    by zero. Two rows with the same cycle+replicate are rejected to avoid
    accidentally double-weighting that replicate. The statistic is calculated
    across separately normalized reactions, not pooled peak integrals.
    """
    if basis not in MODES:
        raise ValueError(f"Unknown basis: {basis}")
    if cycle_column not in frame.columns:
        raise ValueError(f"Missing cycle column: {cycle_column}")
    names = [str(v) for v in species_columns]
    if not names or len(set(names)) != len(names):
        raise ValueError("Select at least one distinct product column")
    missing = [v for v in names if v not in frame.columns]
    if missing:
        raise ValueError("Missing species columns: " + ", ".join(missing))
    if cycle_column in names or (replicate_column is not None and replicate_column in names):
        raise ValueError("Cycle/replicate columns cannot be species columns")
    if replicate_column is not None and replicate_column not in frame.columns:
        raise ValueError(f"Missing replicate column: {replicate_column}")
    if frame.empty:
        raise ValueError("No composition measurements supplied")

    cycles = frame[cycle_column]
    if cycles.isna().any() or cycles.astype(str).str.strip().eq("").any():
        raise ValueError("Cycle labels cannot be missing or blank")
    reps = frame[replicate_column] if replicate_column else pd.Series(["single"] * len(frame), index=frame.index)
    if reps.isna().any() or reps.astype(str).str.strip().eq("").any():
        raise ValueError("Replicate names cannot be missing or blank")
    seen = pd.DataFrame({"cycle": cycles, "replicate": reps})
    if seen.duplicated(["cycle", "replicate"]).any():
        raise ValueError("Duplicate cycle/replicate rows: each independent reaction must contribute at most one sample per cycle")

    values = np.column_stack([pd.to_numeric(frame[col], errors="coerce").to_numpy(dtype=float) for col in names])
    if not np.all(np.isfinite(values)):
        raise ValueError("Every selected species value must be finite (no blank/NaN values); fill or remove incomplete measurements explicitly")
    if np.any(values < 0):
        raise ValueError("Negative chemical amounts are not valid for compositional normalization")
    counts: dict[str, int] = {}
    residue_counts = residue_counts or {}
    for name in names:
        raw = residue_counts.get(name, infer_glycine_residues(name))
        if basis == MODE_MOLECULAR:
            # Molecular-fraction charts have no residue weighting. Keep an
            # explicit placeholder for metadata, but NEVER use it as a mass
            # or chemical-residue assignment.
            counts[name] = 1
            continue
        if raw is None or isinstance(raw, bool):
            raise ValueError(f"Supply a positive integer number of residues for '{name}'")
        try:
            integer = int(raw)
            valid = integer == raw and integer > 0
        except (ValueError, TypeError, OverflowError):
            valid = False
        if not valid:
            raise ValueError(f"Supply a positive integer number of residues for '{name}'")
        counts[name] = integer
    weights = np.array([counts[n] if basis == MODE_RESIDUE_WEIGHTED else 1 for n in names], dtype=float)
    weighted = values * weights[None, :]
    totals = weighted.sum(axis=1)
    if np.any(~np.isfinite(totals)) or np.any(totals <= 0):
        raise ValueError("Each cycle/replicate needs a positive total amount of assigned species")
    percentages = 100.0 * weighted / totals[:, None]

    per = pd.DataFrame(percentages, columns=names)
    per.insert(0, "Replicate", reps.to_numpy(copy=True))
    per.insert(0, "Cycle", cycles.to_numpy(copy=True))
    per["Assigned total (weighted input units)"] = totals

    cycle_order = _sorted_cycles(cycles.tolist())
    grouped = per.groupby("Cycle", sort=False, dropna=False)
    means = grouped[names].mean().reindex(cycle_order)
    sample_sd = grouped[names].std(ddof=1).reindex(cycle_order)
    n = grouped.size().reindex(cycle_order)
    mean_totals = grouped["Assigned total (weighted input units)"].mean().reindex(cycle_order)

    # Cycle labels are deliberately left unchanged (including string codes).
    mean = means.reset_index()
    mean["n_replicates"] = n.to_numpy(dtype=int)
    mean["Mean assigned total (weighted input units)"] = mean_totals.to_numpy(dtype=float)
    sd = sample_sd.reset_index()
    return CompositionResult(tuple(cycle_order), tuple(names), basis, counts,
                             per, mean, sd, replicate_column is not None)


def _cycle_numbers(result: CompositionResult) -> np.ndarray:
    try:
        numeric = np.array([float(x) for x in result.cycles], dtype=float)
    except (ValueError, TypeError):
        raise ValueError("Stacked area charts require numeric cycle coordinates; use stacked bars for categorical labels") from None
    if not np.all(np.isfinite(numeric)) or np.any(np.diff(numeric) <= 0):
        raise ValueError("Stacked area plots need unique, increasing numeric cycle positions")
    if len(numeric) < 2:
        raise ValueError("At least two cycles are required for a stacked area plot")
    return numeric


TAB10 = ("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf")
GLYCINE_COLORS = ("#454545", "#2083b8", "#1aa384", "#dc6c17", "#ca82aa", "#64b8e8", "#eead18", "#8473a2")
PLOT_TYPES = ("100% stacked bars", "100% stacked area", "Component trends ± SD")


def plot_composition(result: CompositionResult, *, plot_type: str = "100% stacked bars",
                     palette: str = "Glycine colors", colors: Mapping[str, str] | None = None,
                     title: str = "", xlabel: str = "Reaction cycle",
                     ylabel: str = "Assigned glycine-residue distribution (%)",
                     figsize: tuple[float, float] = (9.5, 5.8),
                     show_legend: bool = True, show_replicates: bool = False):
    """Make a Matplotlib Figure; caller may save SVG/PDF/PNG/TIFF.

    Stacked plots use means, without false SD bars on cumulative stack tops.
    For compositional uncertainty use separate component trends ± SD.
    """
    import matplotlib.pyplot as plt

    if plot_type not in PLOT_TYPES:
        raise ValueError(f"Unknown composition plot type: {plot_type}")
    palette_colors = TAB10 if palette == "Matplotlib tab10" else GLYCINE_COLORS
    user_colors = colors or {}
    chosen = [user_colors.get(s) or palette_colors[i % len(palette_colors)] for i, s in enumerate(result.species)]
    figure, ax = plt.subplots(figsize=figsize)
    vals = result.mean[list(result.species)].to_numpy(dtype=float)
    if plot_type == "100% stacked bars":
        x = np.arange(len(result.cycles), dtype=float)
        base = np.zeros(len(x), dtype=float)
        for j, species in enumerate(result.species):
            ax.bar(x, vals[:, j], bottom=base, label=species, width=.76,
                   color=chosen[j], linewidth=0)
            base += vals[:, j]
        ax.set_xticks(x, [str(c) for c in result.cycles])
        ax.set_xlim(-.6, len(x) - .4)
        ax.set_ylim(0, 100)
    elif plot_type == "100% stacked area":
        x = _cycle_numbers(result)
        ax.stackplot(x, *(vals[:, j] for j in range(len(result.species))),
                     labels=result.species, colors=chosen, linewidth=0)
        ax.set_xticks(x, [str(c) for c in result.cycles])
        ax.set_xlim(float(x[0]), float(x[-1]))
        ax.set_ylim(0, 100)
    else:
        x = _cycle_numbers(result)
        sd = result.sd[list(result.species)].to_numpy(dtype=float)
        for j, species in enumerate(result.species):
            finite = np.isfinite(sd[:, j]); y = vals[:, j]
            ax.plot(x, y, marker="o", markersize=4, linewidth=1.5,
                    label=species, color=chosen[j])
            if finite.any():
                ax.errorbar(x[finite], y[finite], yerr=sd[finite, j],
                            fmt="none", ecolor=chosen[j], capsize=2.5,
                            elinewidth=.95, alpha=.8)
            if show_replicates and result.has_replicates:
                for _, group in result.per_replicate.groupby("Replicate", sort=False):
                    pts = group.set_index("Cycle")[species].reindex(result.cycles)
                    good = np.isfinite(pts.to_numpy(dtype=float))
                    ax.plot(x[good], pts.to_numpy(dtype=float)[good],
                            color=chosen[j], linewidth=.75, alpha=.22)
        ax.set_xticks(x, [str(c) for c in result.cycles])
        ax.set_xlim(float(x[0]), float(x[-1]))
        ax.set_ylim(bottom=0)
        ylabel = ylabel.replace("distribution (%)", "composition (%)")

    ax.set_xlabel(xlabel, fontsize=11)
    ax.set_ylabel(ylabel, fontsize=11)
    if title:
        ax.set_title(title, fontsize=12, fontweight="semibold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=10)
    if show_legend:
        ax.legend(loc="center left", bbox_to_anchor=(1.015, .5), frameon=False,
                  fontsize=9, borderaxespad=0)
        figure.subplots_adjust(right=.78)
    else:
        figure.subplots_adjust(right=.97)
    figure.subplots_adjust(left=.12, bottom=.14, top=.9)
    return figure


def export_composition(result: CompositionResult, dest: str, **plot_kwargs):
    """Export figure and companion CSVs without changing source measurements."""
    from pathlib import Path
    import matplotlib.pyplot as plt

    path = Path(dest).expanduser().resolve()
    if path.suffix.lower() not in {".png", ".svg", ".pdf", ".tiff", ".tif"}:
        raise ValueError("Supported composition formats: PNG, SVG, PDF, TIFF")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig = plot_composition(result, **plot_kwargs)
    try:
        fig.savefig(path, dpi=300, facecolor="white")
    finally:
        plt.close(fig)
    result.export_table().to_csv(path.with_name(path.stem + "_mean_sd.csv"), index=False)
    result.per_replicate.to_csv(path.with_name(path.stem + "_by_replicate.csv"), index=False)
    return path


def export_metadata(result: CompositionResult, figure_path, settings: dict,
                    source_path: str = ""):
    """Write an explicit, machine-readable record of normalization choices."""
    import json
    from pathlib import Path

    path = Path(figure_path)
    meta = {
        "kind": "HPLC-LCMS v6.1 composition analysis",
        "source_file": str(source_path),
        "normalization": "Each input reaction/cycle row normalized to 100% of included species before averaging",
        "percentage_denominator": "sum of selected assigned components (not necessarily total reaction conversion)",
        "basis": result.basis,
        "residue_counts": result.residue_counts,
        "species": list(result.species),
        "cycles": [str(c) for c in result.cycles],
        "n_per_cycle": result.mean["n_replicates"].tolist(),
        "sample_sd": "ddof=1 across independent reaction replicates, missing when n<2",
        "settings": settings,
        "experimental_warning": "Correct NMR signals for contributing protons and verify assignments; unassigned products are not included.",
    }
    dest = path.with_name(path.stem + "_metadata.json")
    dest.write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    return dest
