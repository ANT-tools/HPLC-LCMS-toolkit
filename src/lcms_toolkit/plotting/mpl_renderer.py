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


def ms_peak_callout(ax, mz: float, intensity: float, color: str, *, size: float = 12.0):
    """Place a hollow annotation ring *above* the apex, not over the signal.

    DrawingArea and AnnotationBbox use display-space offsets. The ring has no
    filled center; a thin leader identifies the exact data point underneath.
    Everything stays vector-based in SVG/PDF and responds to output DPI.
    """
    from matplotlib.offsetbox import AnnotationBbox, DrawingArea
    from matplotlib.patches import Circle

    area = DrawingArea(size, size, 0, 0)
    radius = size * .38
    circle = Circle((size / 2, size / 2), radius, fill=False,
                    edgecolor=color, linewidth=1.5)
    area.add_artist(circle)
    callout = AnnotationBbox(
        area, (mz, intensity), xycoords="data", xybox=(0, 15),
        boxcoords="offset points", frameon=False, pad=0,
        arrowprops={"arrowstyle": "-", "color": color, "lw": .9,
                    "shrinkA": size * .4, "shrinkB": 2.0},
        zorder=9, annotation_clip=True,
    )
    ax.add_artist(callout)
    return callout


def ms_qt_view_limits(view_box, *, log_y: bool = False):
    """Convert a displayed Qt MS view to Matplotlib data-axis limits.

    Qt stores log10 intensity as linear scene Y whereas Matplotlib uses a
    logarithmic axis. Reject invalid or transient zero-sized ranges.
    """
    import numpy as np
    xr, yr = view_box.viewRange()
    xlo, xhi = map(float, xr)
    ylo, yhi = map(float, yr)
    if not (np.isfinite([xlo, xhi, ylo, yhi]).all() and xlo < xhi and ylo < yhi):
        return None
    if log_y:
        ylo, yhi = 10.0 ** ylo, 10.0 ** yhi
        if not (np.isfinite([ylo, yhi]).all() and ylo > 0 and ylo < yhi):
            return None
    return (xlo, xhi), (ylo, yhi)


def apply_ms_label_layout(ax, labels, *, pixel_padding: float = 5.0) -> None:
    """Keep all mass labels aligned to their exact m/z peak coordinates.

    Labels created by the application use data-anchored Matplotlib Annotations
    with *pixel* offsets. Previously a 2-D greedy layout could move text in X,
    visually assigning a mass to the wrong adjacent peak. Layout now searches
    only vertically; when no valid position exists it hides an AUTOMATIC label
    rather than relocating it over another peak. Manually added labels are
    always kept, and explicit user positioning is never touched.

    Call this AFTER setting the figure's final output DPI and tight_layout.
    """
    import numpy as np
    from lcms_toolkit.plotting.label_layout import Box, place_vertical_label

    if not labels:
        return
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    rect = ax.get_window_extent(renderer)
    canvas_height = fig.bbox.height
    bounds = Box(rect.x0 + pixel_padding, canvas_height - rect.y1 + pixel_padding,
                 max(1.0, rect.width - 2 * pixel_padding),
                 max(1.0, rect.height - 2 * pixel_padding))
    occupied = []
    movable = []
    for entry in labels:
        artist, px, py, fixed = entry[:4]
        is_manual = bool(entry[4]) if len(entry) > 4 else False
        if fixed:
            r = artist.get_window_extent(renderer)
            occupied.append(Box(r.x0, canvas_height - r.y1, r.width, r.height))
        else:
            movable.append((artist, float(px), float(py), is_manual))
    obstacles = []
    for px, py in getattr(ax, "_lcms_peak_obstacles", []):
        point = ax.transData.transform((px, py))
        if np.all(np.isfinite(point)):
            x, y = float(point[0]), canvas_height - float(point[1])
            if bounds.left <= x <= bounds.right and bounds.top <= y <= bounds.bottom:
                obstacles.append(Box(x - 1.4, y, 2.8, max(1., bounds.bottom - y)))
    # Annotation callout rings also reserve screen real estate. A generated
    # m/z label must not obscure a user's red ring or its thin leader.
    for marker in getattr(ax, "_lcms_marker_obstacles", ()):
        r = marker.get_window_extent(renderer)
        if np.all(np.isfinite([r.x0,r.y0,r.width,r.height])):
            occupied.append(Box(r.x0,canvas_height-r.y1,r.width,r.height))
    # Persistent user annotations first. Auto-generated labels must yield.
    movable.sort(key=lambda row: not row[3])
    for artist, px, py, is_manual in movable:
        point = ax.transData.transform((px, py))
        if not np.all(np.isfinite(point)):
            if not is_manual:
                artist.set_visible(False)
            continue
        x, y = float(point[0]), canvas_height - float(point[1])
        r = artist.get_window_extent(renderer)
        w, h = max(float(r.width), 2.0), max(float(r.height), 2.0)
        # A marker ring sits 15 points above its peak, so persistent labels
        # have to clear it. Ordinary m/z labels need only a small gap.
        gap = 31 * fig.dpi / 72.0 if is_manual and getattr(artist, "_lcms_has_circle", False) else 8 * fig.dpi / 72.0
        target = place_vertical_label(x, y, w, h, bounds, occupied,
                                      obstacles, gap=gap, max_levels=(8 if is_manual else 3))
        if target is None:
            if not is_manual:
                artist.set_visible(False)
            # A persistent annotation is never silently dropped; retain its
            # original data-anchored position for manual editing.
            continue
        # Keep horizontal offset = 0 px for all non-fixed labels, forever.
        artist.set_position((0.0, y - target.bottom))
        artist.set_ha("center")
        artist.set_va("bottom")
        artist.set_rotation(0)
        occupied.append(target)
