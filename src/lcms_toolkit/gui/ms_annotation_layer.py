"""Interactive, independent Qt annotation-label layer for MS spectra.

Peak m/z, peak intensity and marker remain unchanged. Mouse drags change
only a text object's data-space display position via a callback.
"""
from __future__ import annotations

from PySide6 import QtCore, QtWidgets
import pyqtgraph as pg


class DraggableMSLabel(pg.TextItem):
    """A movable text object above the spectrum, not part of the signal curve.

    In pyqtgraph's GraphicsScene, accepting a drag from hover/scene events
    prevents the ViewBox from interpreting it as a box-zoom or pan.
    """
    def __init__(self, *args, view_box, moved, enabled=lambda: True, selected=None, **kwargs):
        super().__init__(*args, **kwargs)
        self._view_box = view_box
        self._on_moved = moved
        self._can_drag = enabled
        self._on_selected = selected
        self._drag_origin = None
        self._scene_origin = None
        self.setZValue(100)
        self.setAcceptHoverEvents(True)
        self.setAcceptedMouseButtons(QtCore.Qt.MouseButton.LeftButton)
        # The child text item must not steal presses intended for dragging.
        self.textItem.setAcceptedMouseButtons(QtCore.Qt.MouseButton.NoButton)
        self.setToolTip("Drag to reposition; the measured peak stays fixed. Select its table row to reset.")

    def hoverEvent(self, event):
        if self._can_drag() and not event.isExit():
            event.acceptDrags(QtCore.Qt.MouseButton.LeftButton)
            self.setCursor(QtCore.Qt.CursorShape.OpenHandCursor)
        else:
            self.unsetCursor()

    def mouseClickEvent(self, event):
        if event.button() == QtCore.Qt.MouseButton.LeftButton:
            if callable(self._on_selected):
                self._on_selected()
            event.accept()
        else:
            event.ignore()

    def mouseDragEvent(self, event):
        if event.button() != QtCore.Qt.MouseButton.LeftButton or not self._can_drag():
            event.ignore()
            return
        event.accept()
        if event.isStart() or self._drag_origin is None:
            self._drag_origin = QtCore.QPointF(self.pos())
            self._scene_origin = QtCore.QPointF(event.buttonDownScenePos())
            if callable(self._on_selected):
                self._on_selected()
        start = self._view_box.mapSceneToView(self._scene_origin)
        current = self._view_box.mapSceneToView(event.scenePos())
        position = QtCore.QPointF(self._drag_origin.x() + current.x() - start.x(),
                                   self._drag_origin.y() + current.y() - start.y())
        self.setPos(position)
        self._on_moved(float(position.x()), float(position.y()), bool(event.isFinish()))
        if event.isFinish():
            self._drag_origin = None
            self._scene_origin = None
