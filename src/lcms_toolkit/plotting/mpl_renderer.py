"""Matplotlib kwargs for General Plot, shared marker choices with live Qt."""
from __future__ import annotations

from lcms_toolkit.plotting.markers import MARKERS, resolve_marker
from lcms_toolkit.plotting.settings import matplotlib_linestyle


def general_mpl_kwargs(trace, settings, rendered_color: str, line_scale: float = 1.0) -> dict:
    marker = resolve_marker(settings, trace, rendered_color)
    return {
        "linewidth": float(trace.line_width) * float(line_scale),
        "color": rendered_color,
        "linestyle": matplotlib_linestyle(trace.line_style) if marker.lines else "None",
        "marker": MARKERS[marker.shape][1] if marker.points else None,
        "markersize": marker.size,
        "markerfacecolor": rendered_color if marker.filled else "none",
        "markeredgecolor": marker.edge_color,
        "markeredgewidth": marker.edge_width,
        "alpha": trace.opacity,
    }


def publication_font_size(settings, field: str, style_enabled: bool):
    """Let a SciencePlots preset select default fonts unless user overrides.

    None tells Matplotlib to use the font size from its active style context.
    """
    from lcms_toolkit.plotting.settings import PlotSettings
    default = getattr(PlotSettings(), field)
    value = getattr(settings, field)
    return None if style_enabled and value == default else value


def publication_legend_kwargs(settings, style_enabled: bool) -> dict:
    return dict(loc=settings.legend_location,
                fontsize=publication_font_size(settings, "legend_font_size", style_enabled))


def apply_publication_axes(ax, settings, style_enabled: bool = False) -> None:
    """Use the active Matplotlib style as the baseline, honoring custom settings.

    Previously every toolkit default (white background, all four spines,
    default linewidth, etc.) was unconditionally forced back onto SciencePlots.
    That made distinct publication styles look almost identical. User choices
    differing from the toolkit defaults still take precedence.
    """
    import matplotlib as mpl
    from matplotlib.ticker import FixedLocator
    from lcms_toolkit.plotting.settings import PlotSettings
    from lcms_toolkit.plotting.ticks import tick_values

    defaults = PlotSettings()
    if not style_enabled or settings.background_color.lower() not in ("#ffffff", "white"):
        ax.set_facecolor(settings.background_color)
    for axis, mode, step, limits in ((ax.xaxis, settings.x_tick_mode, settings.x_tick_step, settings.x_limits),
                                     (ax.yaxis, settings.y_tick_mode, settings.y_tick_step, settings.y_limits)):
        if mode in ("Integers", "Fixed step"):
            current = axis.get_view_interval()
            lo, hi = limits if limits is not None else (float(current[0]), float(current[1]))
            ticks = tick_values(lo, hi, mode, step)
            if ticks is not None:
                axis.set_major_locator(FixedLocator(ticks[1]))
    if settings.x_limits is not None:
        ax.set_xlim(*settings.x_limits)
    if settings.y_limits is not None:
        ax.set_ylim(*settings.y_limits)

    # Don't flatten the active SciencePlots grid/ticks/spines when the user
    # hasn't customized them. In standard mode the toolkit defaults apply.
    if not style_enabled or settings.show_grid != defaults.show_grid:
        ax.grid(settings.show_grid)
    if not style_enabled or settings.tick_direction != defaults.tick_direction:
        ax.tick_params(direction=settings.tick_direction)
    if not style_enabled or settings.tick_font_size != defaults.tick_font_size:
        ax.tick_params(labelsize=settings.tick_font_size)
    if not style_enabled or settings.show_minor_ticks != defaults.show_minor_ticks:
        ax.minorticks_on() if settings.show_minor_ticks else ax.minorticks_off()
    for name in ("top", "right", "left", "bottom"):
        field = f"show_{name}_spine"
        if not style_enabled or getattr(settings, field) != getattr(defaults, field):
            ax.spines[name].set_visible(getattr(settings, field))
    if not style_enabled or settings.spine_width != defaults.spine_width:
        for spine in ax.spines.values():
            spine.set_linewidth(settings.spine_width)
    # SciencePlots can enable top/right ticks independently of the spine.
    # An explicitly disabled axis means neither its line nor major/minor tick
    # marks nor labels may appear.  Do this AFTER the style has been applied.
    for side,axis in (("top","x"),("bottom","x"),("left","y"),("right","y")):
        if not getattr(settings,f"show_{side}_spine"):
            ax.spines[side].set_visible(False)
            ax.tick_params(axis=axis,which="both",**{side:False,"label"+side:False})


def apply_ms_label_layout(ax, labels, *, pixel_padding: float = 5.0) -> None:
    """Relocate only automatically positioned MS labels in a rendered figure.

    ``labels`` contains ``(TextArtist, peak_x, peak_y, fixed)``.  Explicitly
    positioned annotations stay exactly where the user placed them.  Layout
    uses display pixels *after* tight_layout and changes text positions only.
    """
    import numpy as np
    from lcms_toolkit.plotting.label_layout import Box, place_label

    if not labels:
        return
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    rect = ax.get_window_extent(renderer)
    # Convert the Matplotlib bottom-left pixel system to top-left coordinates.
    canvas_height = fig.bbox.height
    bounds = Box(rect.x0 + pixel_padding, canvas_height - rect.y1 + pixel_padding,
                 max(1, rect.width - 2 * pixel_padding),
                 max(1, rect.height - 2 * pixel_padding))
    occupied = []
    variable = []
    for artist, px, py, fixed in labels:
        if fixed:
            r = artist.get_window_extent(renderer)
            occupied.append(Box(r.x0, canvas_height - r.y1, r.width, r.height))
        else:
            variable.append((artist, float(px), float(py)))
    # Reserve the actual visible high-intensity peaks so annotations do not
    # silently obscure adjacent spectral features.
    obstacles = []
    for px, py in getattr(ax, "_lcms_peak_obstacles", []):
        point = ax.transData.transform((px, py))
        if np.all(np.isfinite(point)):
            xpos, ypos = float(point[0]), canvas_height - float(point[1])
            obstacles.append(Box(xpos - 1.6, ypos, 3.2, max(1, bounds.bottom - ypos)))
    for artist, px, py in variable:
        point = ax.transData.transform((px, py))
        if not np.all(np.isfinite(point)):
            continue
        r = artist.get_window_extent(renderer)
        xpos, ypos = float(point[0]), canvas_height - float(point[1])
        target = place_label(xpos, ypos, max(r.width, 2), max(r.height, 2), bounds,
                             occupied, obstacles)
        # textcoords='offset pixels' ensures offsets are deterministic at any DPI.
        artist.set_position((target.left + target.width / 2 - xpos,
                             -(target.bottom - ypos)))
        artist.set_ha("center")
        artist.set_va("bottom")
        artist.set_rotation(0)
        occupied.append(target)
