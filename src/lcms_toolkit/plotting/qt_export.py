"""Reliable high-resolution export of the *visible* pyqtgraph display.

Unlike Matplotlib publication export this captures the currently rendered
QGraphicsView, preserving interactive zoom and any visible annotation items.
QtSvg is used for vector SVG, instead of the pyqtgraph exporter menu whose
availability and behavior vary with pyqtgraph versions.
"""
from __future__ import annotations

from pathlib import Path
import math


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


def export_visible_qt_plot(view, filename: str | Path, *,
                           width_inches: float = 9.0, dpi: int = 300,
                           background: str = "#ffffff") -> Path:
    """Export a PlotWidget / GraphicsLayoutWidget to high-DPI PNG or vector SVG.

    Assumes the calling thread is the Qt GUI thread and *view* is visible.
    No modification to the view, plot range, or underlying numerical data.
    """
    from PySide6 import QtCore, QtGui

    path = Path(filename)
    suffix = path.suffix.lower()
    if suffix not in (".png", ".svg"):
        raise ValueError("Current-display export supports PNG and SVG. Use publication export for PDF/TIFF.")
    size = view.viewport().size()
    width, height = display_export_dimensions(size.width(), size.height(), width_inches, dpi)
    source = QtCore.QRect(0, 0, size.width(), size.height())
    target = QtCore.QRectF(0, 0, width, height)

    if suffix == ".png":
        image = QtGui.QImage(width, height, QtGui.QImage.Format.Format_ARGB32_Premultiplied)
        if image.isNull():
            raise MemoryError("Could not allocate high-resolution export image")
        image.fill(QtGui.QColor(background))
        # Embed the intended physical resolution for publishing/print software.
        dots_per_meter = round(dpi / 0.0254)
        image.setDotsPerMeterX(dots_per_meter)
        image.setDotsPerMeterY(dots_per_meter)
        painter = QtGui.QPainter(image)
        try:
            painter.setRenderHints(QtGui.QPainter.RenderHint.Antialiasing |
                                   QtGui.QPainter.RenderHint.TextAntialiasing |
                                   QtGui.QPainter.RenderHint.SmoothPixmapTransform)
            view.render(painter, target, source, QtCore.Qt.AspectRatioMode.KeepAspectRatio)
        finally:
            painter.end()
        if not image.save(str(path), "PNG"):
            raise OSError(f"Qt could not write PNG: {path}")
    else:
        # QtSvg is provided by PySide6 Essentials (part of the toolkit's Qt
        # dependency) and draws lines, paths, and text as vectors where possible.
        from PySide6.QtSvg import QSvgGenerator
        generator = QSvgGenerator()
        generator.setFileName(str(path))
        generator.setSize(QtCore.QSize(width, height))
        generator.setViewBox(QtCore.QRect(0, 0, width, height))
        generator.setTitle("HPLC / LC-MS Toolkit — visible plot")
        generator.setResolution(dpi)
        painter = QtGui.QPainter(generator)
        if not painter.isActive():
            raise OSError(f"Could not initialize SVG export: {path}")
        try:
            painter.setRenderHints(QtGui.QPainter.RenderHint.Antialiasing |
                                   QtGui.QPainter.RenderHint.TextAntialiasing)
            painter.fillRect(target, QtGui.QColor(background))
            view.render(painter, target, source, QtCore.Qt.AspectRatioMode.KeepAspectRatio)
        finally:
            painter.end()
        if not path.is_file() or path.stat().st_size < 100:
            raise OSError(f"SVG export did not produce a valid file: {path}")
    return path
