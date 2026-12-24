from __future__ import annotations

from dataclasses import asdict, dataclass
import json
from pathlib import Path


@dataclass
class PlotSettings:
    """Display/export settings kept separate from scientific data arrays."""

    title: str = "Mass spectrum"
    xlabel: str = "m/z"
    ylabel: str = "Intensity"
    line_width: float = 1.2
    line_style: str = "Solid"
    opacity: float = 1.0
    font_size: int = 11
    title_font_size: int = 12
    tick_font_size: int = 10
    show_grid: bool = False
    log_y: bool = False
    color: str = "#4C78A8"
    background_color: str = "#FFFFFF"
    show_top_spine: bool = True
    show_right_spine: bool = True
    show_left_spine: bool = True
    show_bottom_spine: bool = True
    spine_width: float = 1.0
    tick_direction: str = "out"
    show_minor_ticks: bool = True
    legend_visible: bool = True
    legend_location: str = "best"
    legend_font_size: int = 9
    science_style: str = "Toolkit default"
    use_no_latex: bool = True
    figure_width: float = 9.0
    figure_height: float = 5.5
    export_dpi: int = 300
    qt_export_dpi: int = 600  # Independent of Matplotlib; SVG remains vector
    qt_ms_export_emphasis: bool = True
    mpl_ms_match_qt_view: bool = True  # Matplotlib MS defaults to the visible Qt zoom  # Export-only stroke/opacity boost
    transparent_export: bool = False
    # General Plot point representation. None of these options alter data.
    general_trace_mode: str = "Points only"  # Points only / Lines + points / Lines only
    general_marker_shape: str = "Circle"
    general_marker_size: float = 6.0
    general_marker_filled: bool = True
    general_marker_edge_width: float = 1.2
    # Auto / Integers / Fixed step: independent of zoom and export backend.
    x_tick_mode: str = "Auto"
    x_tick_step: float = 1.0
    y_tick_mode: str = "Auto"
    y_tick_step: float = 1.0
    x_limits: tuple[float, float] | None = None
    y_limits: tuple[float, float] | None = None

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict) -> "PlotSettings":
        known = {k: v for k, v in data.items() if k in cls.__dataclass_fields__}
        for key in ("x_limits", "y_limits"):
            if known.get(key) is not None:
                known[key] = tuple(map(float, known[key]))
        return cls(**known)

    def save(self, path: str | Path) -> Path:
        path = Path(path)
        path.write_text(json.dumps(self.to_dict(), indent=2), encoding="utf-8")
        return path

    @classmethod
    def load(cls, path: str | Path) -> "PlotSettings":
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))


def qt_pen_style(name: str):
    """Return Qt pen-style name mapping without importing Qt at module import."""
    return {
        "Solid": "SolidLine",
        "Dash": "DashLine",
        "Dot": "DotLine",
        "Dash-dot": "DashDotLine",
    }.get(name, "SolidLine")


def matplotlib_linestyle(name: str) -> str:
    return {"Solid": "-", "Dash": "--", "Dot": ":", "Dash-dot": "-."}.get(name, "-")


def scienceplot_styles(style_name: str, no_latex: bool = True) -> list[str]:
    """Map GUI names to SciencePlots style cascades.

    Importing ``scienceplots`` is deliberately left to the caller so the GUI can
    continue to run when the optional dependency is unavailable.
    """
    mapping = {
        "Science": ["science"],
        "Nature": ["science", "nature"],
        "IEEE": ["science", "ieee"],
    }
    styles = list(mapping.get(style_name, []))
    if styles and no_latex:
        styles.append("no-latex")
    return styles
