"""Reliable high-resolution export of the *visible* pyqtgraph display.

Unlike Matplotlib publication export this captures the currently rendered
QGraphicsView, preserving interactive zoom and any visible annotation items.
QtSvg is used for vector SVG, instead of the pyqtgraph exporter menu whose
availability and behavior vary with pyqtgraph versions.
"""
from __future__ import annotations

from pathlib import Path
import math
from contextlib import contextmanager


def display_export_dimensions(
    viewport_width: int,
    viewport_height: int,
    width_inches: float = 9.0,
    dpi: int = 300,
    max_side: int = 14000,
    max_pixels: int = 55_000_000,
) -> tuple[int, int]:
    """Compute bounded pixel dimensions while retaining the current view ratio.

    Deliberately independent of Qt so the size calculation can be tested on
    machines without PySide6 installed. Width and DPI refer to the full visible
    plot, not to the data range or to an implied rectangular publication page.
    """
    if viewport_width <= 0 or viewport_height <= 0:
        raise ValueError("Plot view is not visible or has zero size")
    if not (math.isfinite(width_inches) and 0 < width_inches <= 60):
        raise ValueError("Export width in inches must be positive and finite")
    if not (72 <= dpi <= 2400):
        raise ValueError("Export DPI must be between 72 and 2400")
    width = float(width_inches * dpi)
    height = width * viewport_height / viewport_width
    scale = min(1.0, max_side / max(width, height),
                math.sqrt(max_pixels / (width * height)))
    return max(1, round(width * scale)), max(1, round(height * scale))


def normalized_save_path(filename: str | Path, selected_filter: str,
                         allowed: tuple[str, ...]) -> Path:
    """Choose a real extension consistent with the selected Qt save-file filter.

    Qt's native save dialog sometimes retains the prior `.png` filename when
    users switch its filter to SVG or PDF; otherwise the wrong image format is
    silently written. A custom extension *outside* the allowed set is rejected
    rather than generating an incorrectly named file.
    """
    path = Path(filename)
    filter_upper = selected_filter.upper()
    selected = next((ext for ext in allowed if f"*{ext.upper()}" in filter_upper), None)
    if not selected:
        selected = allowed[0]
    if path.suffix.lower() in allowed:
        return path.with_suffix(selected)
    if path.suffix:
        raise ValueError(f"Unsupported export file extension: {path.suffix}")
    return path.with_suffix(selected)


def default_export_backend(data_mode: str, overlay_active: bool = False) -> str:
    """Default to faithful Qt plots only for a single MS spectrum.

    For overlay, chromatography and General Plot, keep the established
    Matplotlib publication export as the default.  Both backends remain
    available through the second export action and context menu.
    """
    return "qt" if data_mode == "MS" and not overlay_active else "matplotlib"


def _paint_visible_view_as_svg(view, path: Path, background: str) -> None:
    """Record the live *vector* scene once, at screen-coordinate geometry.

    Qt's SVG resolution is the screen's logical DPI, *not* the PNG export DPI;
    applying 300/600 to the QSvgGenerator is what enlarged tick-label fonts
    in the previously reported Windows SVG export.
    """
    from PySide6 import QtCore, QtGui
    from PySide6.QtSvg import QSvgGenerator

    size = view.viewport().size()
    screen_dpi = max(72, min(240, round(float(view.logicalDpiX()))))
    source = QtCore.QRect(0, 0, size.width(), size.height())
    generator = QSvgGenerator()
    generator.setFileName(str(path))
    generator.setSize(QtCore.QSize(size.width(), size.height()))
    generator.setViewBox(source)
    generator.setTitle("HPLC / LC-MS Toolkit — visible plot")
    generator.setResolution(screen_dpi)
    painter = QtGui.QPainter(generator)
    if not painter.isActive():
        raise OSError(f"Could not initialize vector export: {path}")
    try:
        painter.setRenderHints(QtGui.QPainter.RenderHint.Antialiasing |
                               QtGui.QPainter.RenderHint.TextAntialiasing)
        painter.fillRect(QtCore.QRectF(source), QtGui.QColor(background))
        view.render(painter, QtCore.QRectF(source), source,
                    QtCore.Qt.AspectRatioMode.KeepAspectRatio)
    finally:
        painter.end()
    if not path.is_file() or path.stat().st_size < 100:
        raise OSError(f"Vector export did not produce a valid SVG: {path}")


@contextmanager
def _temporary_strong_ms_trace(curve):
    """Boost exported single-MS stroke contrast, then restore live Qt styling.

    Qt vector export can make a very thin / partly transparent line look pale
    against white when viewed at publication scale.  This makes only the
    exported single-MS trace fully opaque and >=1.6 screen pixels wide.  It
    NEVER changes the measured intensities, default plot style or live view.
    """
    if curve is None:
        yield
        return
    from PySide6 import QtGui
    old_pen = getattr(getattr(curve, "curve", None), "opts", {}).get("pen")
    if old_pen is None:
        yield
        return
    original = QtGui.QPen(old_pen)
    old_opacity = float(curve.opacity())
    emphasized = QtGui.QPen(original)
    color = QtGui.QColor(original.color())
    color.setAlpha(255)
    emphasized.setColor(color)
    emphasized.setWidthF(max(1.6, float(original.widthF())))
    try:
        curve.setPen(emphasized)
        curve.setOpacity(1.0)
        yield
    finally:
        curve.setPen(original)
        curve.setOpacity(old_opacity)


def export_visible_qt_plot(view, filename: str | Path, *,
                           width_inches: float = 9.0, dpi: int = 600,
                           background: str = "#ffffff", ms_trace=None) -> Path:
    """High-resolution Qt-style plot export without screenshot upscaling.

    PNG: capture the viewport as vector instructions, then rasterize directly
    at the requested dimensions. This produces new pixels from Qt's vector
    paths, lines and text — never an enlarged screenshot of the display.
    SVG: retain the vector representation with screen-correct typography.
    Both formats preserve the currently visible X/Y range and annotations.
    """
    from tempfile import TemporaryDirectory
    from PySide6 import QtCore, QtGui
    from PySide6.QtSvg import QSvgRenderer

    path = Path(filename)
    suffix = path.suffix.lower()
    if suffix not in (".png", ".svg"):
        raise ValueError("Qt view export supports PNG and SVG; use Matplotlib for PDF/TIFF")
    size = view.viewport().size()
    if size.width() <= 0 or size.height() <= 0:
        raise ValueError("Plot view is not visible or has zero size")

    with _temporary_strong_ms_trace(ms_trace):
        if suffix == ".svg":
            _paint_visible_view_as_svg(view, path, background)
            return path

        width, height = display_export_dimensions(size.width(), size.height(),
                                                   width_inches, dpi)
        # Keep the temporary vector entirely separate from the destination.
        # This also makes export independent of the user's installed SVG viewer.
        with TemporaryDirectory(prefix="lcms-qt-png-") as folder:
            svg_path = Path(folder) / "current_view.svg"
            _paint_visible_view_as_svg(view, svg_path, background)
            renderer = QSvgRenderer(str(svg_path))
            if not renderer.isValid():
                raise OSError("Qt could not load the intermediate vector plot")
            image = QtGui.QImage(width, height, QtGui.QImage.Format.Format_ARGB32_Premultiplied)
            if image.isNull():
                raise MemoryError("Could not allocate high-resolution PNG image")
            image.fill(QtGui.QColor(background))
            painter = QtGui.QPainter(image)
            try:
                painter.setRenderHints(QtGui.QPainter.RenderHint.Antialiasing |
                                       QtGui.QPainter.RenderHint.TextAntialiasing |
                                       QtGui.QPainter.RenderHint.SmoothPixmapTransform)
                renderer.render(painter, QtCore.QRectF(0.0, 0.0, width, height))
            finally:
                painter.end()
            # Physical resolution is file metadata, not a QPainter text-layout DPI.
            image.setDotsPerMeterX(round(dpi / 0.0254))
            image.setDotsPerMeterY(round(dpi / 0.0254))
            if not image.save(str(path), "PNG"):
                raise OSError(f"Qt could not write high-resolution PNG: {path}")
        return path
