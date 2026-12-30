from __future__ import annotations

from pathlib import Path
import traceback
import copy

import numpy as np
import pandas as pd
from PySide6 import QtCore, QtGui, QtWidgets
import pyqtgraph as pg
from lcms_toolkit.gui.ms_annotation_layer import DraggableMSLabel
from lcms_toolkit.plotting.ms_label_state import mz_token, is_hidden, set_hidden, as_json, from_json
from lcms_toolkit.plotting.annotation_presentation import oligomer_display_label, apply_marker_style

from lcms_toolkit.io.agilent_sequence import cleanup_sequence
from lcms_toolkit.io.unified import load_agilent_run, load_agilent_chromatography_for_injection
from lcms_toolkit.io.csv_spectrum import load_csv_spectra, infer_polarity_from_filename
from lcms_toolkit.io.tabular import load_tabular_files
from lcms_toolkit.processing.aggregate import aggregate_channel, AggregatedSpectrum, clear_aggregation_cache
from lcms_toolkit.processing.display import minmax_decimate
from lcms_toolkit.processing.general_plot import GeneralTrace, normalize_trace, subtract_trace, smooth_trace
from lcms_toolkit.processing.uncertainty import (with_errors, constant_errors, from_replicates,
    present_errors, draw_mpl_errors)
from lcms_toolkit.processing.baseline import correct_baseline
from lcms_toolkit.analysis.oligohunter import (
    run_oligohunter,
    search_targets,
    SearchTarget,
    add_terminals_to_target,
    OLIGOHUNTER_STATUS_GUIDE,
    OLIGOHUNTER_INTERPRETATION_NOTES,
)
from lcms_toolkit.analysis.export import export_oligohunter
from lcms_toolkit.chemistry.formula import molecule_from_formula, molecule_from_mass, MoleculeDefinition
from lcms_toolkit.chemistry.termini import (terminal_catalogue, custom_group, terminal_product, terminal_series_label,
     amide_terminal_product, amide_terminal_series_label)
from lcms_toolkit.chemistry.amides import (amide_molecule, mixed_amide_composition_molecules,
    AMMONIA_MASS)
from lcms_toolkit.chemistry.amino_acids import (
    AminoAcid,
    amino_acid_library,
    sequence_molecule,
    mixed_composition_molecules,
    save_custom_amino_acid,
)
from lcms_toolkit.chemistry.chemdraw import read_chemdraw, render_molecule_png
from lcms_toolkit.plotting.settings import PlotSettings, matplotlib_linestyle, scienceplot_styles
from lcms_toolkit.plotting.ticks import tick_values, tick_label
from lcms_toolkit.plotting.markers import MARKERS, resolve_marker
from lcms_toolkit.plotting.mpl_renderer import (
    general_mpl_kwargs, apply_publication_axes, publication_font_size,
    publication_legend_kwargs,
)
from lcms_toolkit.plotting.qt_export import (
    export_visible_qt_plot, normalized_save_path, default_export_backend,
)
from lcms_toolkit.plotting.export_workflow import (
    export_base_name, filename_stem, preferred_export_directory,
    source_title_for_injection, suggested_export_path, updated_title,
)
from lcms_toolkit.plotting.zoom import zoom_range
from lcms_toolkit.plotting.overlay import overlay_display_traces
from lcms_toolkit.analysis.annotations import nearest_peak, annotation_label, strongest_local_peaks
from lcms_toolkit.core.models import DefinedPeak, PeakAnnotation, DefinedChromatogramPeak, ChromatogramAnnotation, OverlayTrace
from lcms_toolkit.diagnostics import system_diagnostics
from lcms_toolkit.session.project import save_project, load_project, EXTENSION

def _set_graphics_widget_background(widget, color):
    """Set a GraphicsLayoutWidget/GraphicsView background across pyqtgraph versions."""
    try:
        widget.setBackground(color)
        return
    except Exception:
        pass
    try:
        widget.setBackgroundBrush(pg.mkBrush(color))
    except Exception:
        pass


class ScrollSafeComboBox(QtWidgets.QComboBox):
    """Hovering over a closed combo must scroll its enclosing panel, not change data.

    An *open* dropdown still supports normal wheel navigation. Keyboard arrows
    and explicit clicks on the combo remain fully functional.
    """

    def wheelEvent(self, event):
        if self.view().isVisible():
            super().wheelEvent(event)
        else:
            event.ignore()  # Qt propagates ignored wheel events to the scroll area.


class ScrollSafeSpinBox(QtWidgets.QSpinBox):
    """A hovered spin box must not change a scientific parameter on wheel."""

    def wheelEvent(self, event):
        if event.modifiers() & QtCore.Qt.KeyboardModifier.ControlModifier:
            super().wheelEvent(event)  # Explicit Ctrl+wheel is intentional.
        else:
            event.ignore()  # Let the enclosing QScrollArea scroll.


class ScrollSafeDoubleSpinBox(QtWidgets.QDoubleSpinBox):
    """Keep neutral masses, time ranges and limits safe while scrolling UI."""

    def wheelEvent(self, event):
        if event.modifiers() & QtCore.Qt.KeyboardModifier.ControlModifier:
            super().wheelEvent(event)
        else:
            event.ignore()


class ControlledAxisItem(pg.AxisItem):
    """Use a stable scientific tick policy across mouse-zoom and figure export."""

    def __init__(self, orientation, **kwargs):
        super().__init__(orientation=orientation, **kwargs)
        self.tick_mode = "Auto"
        self.tick_step = 1.0

    def set_tick_policy(self, mode, step):
        self.tick_mode = mode
        self.tick_step = float(step)
        self.picture = None
        self.update()

    def tickValues(self, minVal, maxVal, size):
        # Limits follow the current zoom range; no fixed tick strings to go stale.
        # Available pixel width controls density, while small integer ranges
        # continue to display every integer (e.g. 3, 4, 5).
        max_ticks = max(4, min(24, int(float(size) / 55.0) + 1))
        positions = tick_values(minVal, maxVal, self.tick_mode, self.tick_step, max_ticks=max_ticks)
        if positions is None:
            return super().tickValues(minVal, maxVal, size)
        spacing, values = positions
        return [(spacing, values)]

    def tickStrings(self, values, scale, spacing):
        if self.tick_mode == "Auto":
            return super().tickStrings(values, scale, spacing)
        return [tick_label(float(value)) for value in values]


class IntensityScaleViewBox(pg.ViewBox):
    """ViewBox with Y-wheel scaling, double-click reset, and LC RT selection."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.reset_callback = None
        self.region_drag_callback = None
        self.region_selection_enabled = False
        self.xy_wheel_zoom = False
        self._region_start_x = None

    def mouseDoubleClickEvent(self, ev):
        if callable(self.reset_callback):
            self.reset_callback()
            ev.accept()
            return
        super().mouseDoubleClickEvent(ev)

    def mouseDragEvent(self, ev, axis=None):
        if self.region_selection_enabled and ev.button() == QtCore.Qt.MouseButton.LeftButton:
            try:
                x = float(self.mapSceneToView(ev.scenePos()).x())
            except Exception:
                x = float(self.mapToView(ev.pos()).x())
            if ev.isStart() or self._region_start_x is None:
                try:
                    self._region_start_x = float(self.mapSceneToView(ev.buttonDownScenePos()).x())
                except Exception:
                    self._region_start_x = x
            if callable(self.region_drag_callback):
                self.region_drag_callback(self._region_start_x, x, bool(ev.isFinish()))
            if ev.isFinish():
                self._region_start_x = None
            ev.accept()
            return
        super().mouseDragEvent(ev, axis=axis)

    def wheelEvent(self, ev, axis=None):
        # General Plot: deterministic two-axis zoom around the cursor.
        # Avoid pyqtgraph's version-dependent scaling and auto-range behavior.
        if self.xy_wheel_zoom:
            try:
                delta = float(ev.delta())
            except (AttributeError, TypeError):
                try: delta = float(ev.angleDelta().y())
                except (AttributeError, TypeError): delta = 0.0
            if delta == 0:
                ev.accept(); return
            try:
                point = self.mapSceneToView(ev.scenePos())
                cx, cy = float(point.x()), float(point.y())
                (x0, x1), (y0, y1) = self.viewRange()
                # 120 wheel units correspond to one notch; cap unusual device
                # deltas so a single event never makes the view disappear.
                steps = max(-5.0, min(5.0, delta / 120.0))
                factor = 0.82 ** steps
                x_range = zoom_range(x0, x1, cx, factor)
                y_range = zoom_range(y0, y1, cy, factor)
                self.setRange(xRange=x_range, yRange=y_range,
                              padding=0.0, disableAutoRange=True)
            except (ValueError, OverflowError, AttributeError, TypeError):
                # Do not leave a half-updated view after a malformed wheel event.
                pass
            ev.accept()
            return
        try:
            delta = float(ev.delta())
        except Exception:
            try:
                delta = float(ev.angleDelta().y())
            except Exception:
                delta = 0.0
        if delta == 0:
            ev.accept()
            return
        _xr, yr = self.viewRange()
        lo, hi = map(float, yr)
        span = max(hi - lo, 1e-12)
        factor = 0.82 if delta > 0 else 1.0 / 0.82
        if lo >= -0.02 * max(abs(hi), 1.0):
            new_hi = max(span * factor, 1e-12)
            self.setYRange(0.0, new_hi, padding=0.0)
        else:
            self.setYRange(lo * factor, hi * factor, padding=0.0)
        ev.accept()


class _WorkerSignals(QtCore.QObject):
    result = QtCore.Signal(object)
    error = QtCore.Signal(str)
    finished = QtCore.Signal()


class _FunctionWorker(QtCore.QRunnable):
    """Run slow file parsing off the GUI thread."""

    def __init__(self, fn, *args, **kwargs):
        super().__init__()
        self.fn = fn
        self.args = args
        self.kwargs = kwargs
        self.signals = _WorkerSignals()

    @QtCore.Slot()
    def run(self):
        try:
            self.signals.result.emit(self.fn(*self.args, **self.kwargs))
        except Exception:
            self.signals.error.emit(traceback.format_exc())
        finally:
            self.signals.finished.emit()


class ChemDrawSelectionDialog(QtWidgets.QDialog):
    def __init__(self, molecules: list[MoleculeDefinition], parent=None):
        super().__init__(parent)
        self.setWindowTitle("Choose ChemDraw structure")
        self.resize(720, 420)
        self.molecules = molecules
        layout = QtWidgets.QVBoxLayout(self)
        split = QtWidgets.QSplitter()
        self.list = QtWidgets.QListWidget()
        for mol in molecules:
            frag = mol.metadata.get("fragment_count", "1")
            self.list.addItem(f"{mol.name}   {mol.formula}   exact {mol.exact_mass:.6f} Da   fragments={frag}")
        self.preview = QtWidgets.QLabel("Select a structure")
        self.preview.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
        self.preview.setMinimumSize(350, 240)
        self.preview.setStyleSheet("QLabel { background: white; color: black; border: 1px solid #bbb; }")
        split.addWidget(self.list); split.addWidget(self.preview); split.setStretchFactor(1, 1)
        layout.addWidget(split, 1)
        self.note = QtWidgets.QLabel(
            "Review disconnected fragments/counterions before using a structure as an OligoHunter monomer."
        )
        self.note.setWordWrap(True); layout.addWidget(self.note)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept); buttons.rejected.connect(self.reject); layout.addWidget(buttons)
        self.list.currentRowChanged.connect(self._update_preview)
        self.list.setCurrentRow(0)

    def _update_preview(self, row):
        if row < 0:
            return
        try:
            data = render_molecule_png(self.molecules[row])
            pix = QtGui.QPixmap(); pix.loadFromData(data, "PNG")
            self.preview.setPixmap(pix.scaled(self.preview.size(), QtCore.Qt.AspectRatioMode.KeepAspectRatio, QtCore.Qt.TransformationMode.SmoothTransformation))
        except Exception as exc:
            self.preview.setText(f"Preview unavailable\n{exc}")

    def selected_molecule(self):
        row = self.list.currentRow()
        return self.molecules[row] if 0 <= row < len(self.molecules) else None


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("HPLC / LC-MS Toolkit v6.3.0")
        self.resize(1500, 900)

        self.sequence = None
        self.injection = None
        self.channel = None
        self.spectrum = None
        self.chrom_dataset = None
        self.chrom_trace = None
        self.data_mode = "MS"
        self.defined_peaks: list[DefinedPeak] = []
        self.chrom_defined_peaks: list[DefinedChromatogramPeak] = []
        self.oligo_result = None
        # The choices are serialized as JSON-compatible UI state; no native Qt
        # objects or formula-derived caches enter a saved analysis session.
        self._terminal_config = {
            'N': {'key':'none'}, 'C': {'key':'none'}, 'include_unmodified':False,
        }
        self._results_df = pd.DataFrame()
        self._result_raw_columns: list[str] = []
        self._visible_result_columns: set[str] = set()
        self.plot_settings = PlotSettings()
        self._previous_automatic_title = None
        # QSettings persists per-user across toolkit versions and Spyder kernels.
        self._save_prefs = QtCore.QSettings("ANT-tools", "HPLC-LCMS-Toolkit")
        self._spectrum_curve = None
        self._highlight_line = None
        self._annotation_graphics: dict[str, tuple[object, object | None]] = {}
        self._annotation_callout_stems: dict[str, object] = {}
        self._defined_peak_graphics: dict[str, object] = {}
        self._chrom_defined_graphics: dict[str, object] = {}
        self._chrom_annotation_graphics: dict[str, tuple[object, object | None]] = {}
        self._plot_legend = None
        self.annotations: list[PeakAnnotation] = []
        self.chrom_annotations: list[ChromatogramAnnotation] = []
        self.overlay_traces: list[OverlayTrace] = []
        self.overlay_active = False
        self.current_molecule: MoleculeDefinition | None = None
        self.chemdraw_molecule: MoleculeDefinition | None = None
        self.thread_pool = QtCore.QThreadPool.globalInstance()
        self._workers: list[object] = []
        self._loading = False
        self._aggregate_result_cache: dict[tuple, AggregatedSpectrum] = {}
        self._spectrum_plot_signature = None
        self._rt_region: tuple[float, float] | None = None
        self._rt_region_item = None
        self._chrom_curves: list[object] = []
        self._hplc_plots: list[object] = []
        self._hplc_plot_meta: list[tuple[str,int,object]] = []
        self._hplc_region_items: list[object] = []
        self._hplc_plot_signature = None
        self._hplc_controls_injection_id = None
        self._auto_peak_labels: list[object] = []
        self._auto_peak_candidates: list[tuple[float, float]] = []
        self._hidden_auto_mz: dict[str, set[str]] = {}
        self._annotation_drag_active = False
        self._auto_peak_timer = QtCore.QTimer(self); self._auto_peak_timer.setSingleShot(True); self._auto_peak_timer.setInterval(120)
        self._auto_peak_timer.timeout.connect(self._redraw_auto_peak_labels)
        self._hplc_colors = ["#4C78A8", "#F58518", "#54A24B", "#E45756", "#72B7B2", "#B279A2", "#FF9DA6", "#9D755D"]
        self._chrom_trace_cache: dict[tuple[int,int], object] = {}
        # General scientific plotting workspace (arbitrary tabular CSV/TSV/TXT).
        self.general_datasets = []
        self.general_traces: list[GeneralTrace] = []
        self._general_plots: list[object] = []
        self._general_plot_meta: list[GeneralTrace] = []
        self._general_plot_signature = None
        self._session_path = None
        self._session_dirty = False
        self._session_revision = 0
        self._autosaved_revision = -1
        self._session_storage_mode = "incremental"
        self._session_save_worker = None
        self._session_save_failure = None
        self._session_save_target = None
        self._session_save_kind = None
        self._session_save_new_storage = "incremental"
        self._session_save_revision = 0
        self._session_load_worker = None
        self._session_open_source = None
        self._session_open_selected = None
        self._pending_close_after_save = False
        self._session_restoring = False
        self._session_temporary = None
        self._autosave_timer = QtCore.QTimer(self)
        self._autosave_timer.setInterval(5 * 60 * 1000)
        self._autosave_timer.timeout.connect(self._autosave_session)
        self._autosave_timer.start()
        self._composition_state = {}
        self._general_colors = ["#4C78A8", "#F58518", "#54A24B", "#E45756", "#72B7B2", "#B279A2", "#FF9DA6", "#9D755D"]

        self._build_ui()
        self._refresh_amino_acid_widgets()
        self._update_input_mode()
        self.statusBar().showMessage("Open a run; all supported MS and chromatographic signals will be discovered automatically")

    def _assign_source_plot_title(self, source_name):
        """Use the source filename by default; never overwrite a custom title."""
        proposed = str(source_name).strip()
        if not proposed:
            return
        self.plot_settings.title = updated_title(
            self.plot_settings.title, self._previous_automatic_title, proposed)
        self._previous_automatic_title = proposed

    def _export_directory(self):
        return preferred_export_directory(
            str(self._save_prefs.value("exports/last_directory", "") or ""))

    def _export_default_file(self, stem, extension):
        return str(suggested_export_path(self._export_directory(), stem, extension))

    def _remember_export_directory(self, saved):
        """Update only after a successful export, not after Cancel or failure."""
        directory = Path(saved).expanduser().resolve().parent
        if directory.is_dir():
            self._save_prefs.setValue("exports/last_directory", str(directory))
            self._save_prefs.sync()

    def _plot_export_basename(self, *, result=False):
        source = self.plot_settings.title
        if self.injection is not None and self.data_mode != "GENERAL":
            if not source or source.casefold() in {
                "mass spectrum", "chromatogram", "general plot", "overlay"}:
                source = source_title_for_injection(self.injection)
        if self.data_mode == "GENERAL" and (not source or source.casefold() == "general plot"):
            selected = self.general_dataset_combo.currentIndex()
            if 0 <= selected < len(self.general_datasets):
                source = self.general_datasets[selected].name
        if self.overlay_active:
            mode = "overlay"
        else:
            mode = self.data_mode
        if result:
            return export_base_name(source, "OligoHunter")
        return export_base_name(source, mode, self.channel.polarity if mode == "MS" and self.channel else "",
                                overlay=self.overlay_active)

    def _build_ui(self):
        central = QtWidgets.QWidget(); self.setCentralWidget(central)
        outer = QtWidgets.QHBoxLayout(central); outer.setContentsMargins(8, 8, 8, 8)
        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal); outer.addWidget(splitter)

        left_scroll = QtWidgets.QScrollArea(); left_scroll.setWidgetResizable(True); left_scroll.setMinimumWidth(365); left_scroll.setMaximumWidth(470)
        left = QtWidgets.QWidget(); left_scroll.setWidget(left)
        lyt = QtWidgets.QVBoxLayout(left)

        open_row = QtWidgets.QHBoxLayout()
        self.open_data_btn = QtWidgets.QPushButton("Open data file(s)…")
        self.open_folder_btn = QtWidgets.QPushButton("Open data folder…")
        self.open_data_btn.setToolTip("Open an Agilent sequence ZIP or one/more exported MS CSV/TXT spectra")
        self.open_folder_btn.setToolTip("Open an Agilent .D folder or a sequence folder; MS and chromatographic channels are discovered together")
        open_row.addWidget(self.open_data_btn, 1); open_row.addWidget(self.open_folder_btn, 1)
        lyt.addLayout(open_row)
        self.open_general_btn = QtWidgets.QPushButton("General Plot: CSV / TXT / WDF…")
        self.open_general_btn.setToolTip("Import CSV/TSV/TXT/DPT and single-spectrum Renishaw WDF files. Plot and baseline-correct spectra without overwriting originals.")
        lyt.addWidget(self.open_general_btn)

        lyt.addWidget(QtWidgets.QLabel("Runs / injections"))
        self.injection_list = QtWidgets.QListWidget(); self.injection_list.setMinimumHeight(115); lyt.addWidget(self.injection_list)
        self.signal_view_combo = ScrollSafeComboBox()
        self.signal_view_combo.setToolTip("Switch between signal families available in the selected injection")
        lyt.addWidget(QtWidgets.QLabel("View")); lyt.addWidget(self.signal_view_combo)

        self.ms_controls = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(self.ms_controls); form.setContentsMargins(0,0,0,0)
        self.polarity_combo = ScrollSafeComboBox(); self.polarity_combo.addItems(["positive", "negative"])
        self.aggregate_combo = ScrollSafeComboBox(); self.aggregate_combo.addItems(["mean", "sum", "median", "max"])
        form.addRow("Polarity", self.polarity_combo); form.addRow("Aggregate scans", self.aggregate_combo)
        self.auto_peak_labels_check = QtWidgets.QCheckBox("Auto-label strong m/z peaks"); self.auto_peak_labels_check.setChecked(True)
        self.auto_peak_count_spin = ScrollSafeSpinBox(); self.auto_peak_count_spin.setRange(1,50); self.auto_peak_count_spin.setValue(12)
        self.auto_peak_threshold_spin = ScrollSafeDoubleSpinBox(); self.auto_peak_threshold_spin.setRange(0.0,100.0); self.auto_peak_threshold_spin.setDecimals(1); self.auto_peak_threshold_spin.setValue(2.0); self.auto_peak_threshold_spin.setSuffix(" % base peak")
        form.addRow(self.auto_peak_labels_check); form.addRow("Auto-label count", self.auto_peak_count_spin); form.addRow("Minimum label intensity", self.auto_peak_threshold_spin)
        self.full_run_check = QtWidgets.QCheckBox("Use full run"); self.full_run_check.setChecked(True)
        self.time_start_spin = ScrollSafeDoubleSpinBox(); self.time_start_spin.setDecimals(4); self.time_start_spin.setRange(0, 1e5); self.time_start_spin.setSuffix(" min")
        self.time_end_spin = ScrollSafeDoubleSpinBox(); self.time_end_spin.setDecimals(4); self.time_end_spin.setRange(0, 1e5); self.time_end_spin.setSuffix(" min")
        self.time_start_spin.setEnabled(False); self.time_end_spin.setEnabled(False)
        form.addRow(self.full_run_check); form.addRow("Start time", self.time_start_spin); form.addRow("End time", self.time_end_spin)
        lyt.addWidget(self.ms_controls)

        self.hplc_controls = QtWidgets.QWidget(); hf = QtWidgets.QFormLayout(self.hplc_controls); hf.setContentsMargins(0,0,0,0)
        self.hplc_detector_combo = ScrollSafeComboBox()
        self.hplc_channel_combo = ScrollSafeComboBox()
        self.hplc_trace_list = QtWidgets.QListWidget(); self.hplc_trace_list.setMinimumHeight(95)
        self.hplc_trace_list.setToolTip("Check multiple detector channels. By default each selected trace gets its own synchronized plot.")
        self.hplc_display_combo = ScrollSafeComboBox(); self.hplc_display_combo.addItems(["Separate synchronized plots", "Overlay selected traces"])
        hf.addRow("Active detector", self.hplc_detector_combo); hf.addRow("Active channel", self.hplc_channel_combo); hf.addRow("Multiple-channel view", self.hplc_display_combo); hf.addRow("Visible traces", self.hplc_trace_list)

        self.region_controls = QtWidgets.QGroupBox("LC-MS retention-time selection"); rg = QtWidgets.QGridLayout(self.region_controls)
        self.region_select_btn = QtWidgets.QPushButton("Drag RT region on plot"); self.region_select_btn.setCheckable(True)
        self.region_label = QtWidgets.QLabel("No RT region selected")
        self.region_polarity_combo = ScrollSafeComboBox(); self.region_aggregate_combo = ScrollSafeComboBox(); self.region_aggregate_combo.addItems(["mean","sum","median","max"])
        self.region_show_ms_btn = QtWidgets.QPushButton("Show MS from region"); self.region_clear_btn = QtWidgets.QPushButton("Clear region")
        rg.addWidget(self.region_select_btn,0,0,1,2); rg.addWidget(self.region_label,1,0,1,2)
        rg.addWidget(QtWidgets.QLabel("MS polarity"),2,0); rg.addWidget(self.region_polarity_combo,2,1)
        rg.addWidget(QtWidgets.QLabel("Aggregate"),3,0); rg.addWidget(self.region_aggregate_combo,3,1)
        rg.addWidget(self.region_show_ms_btn,4,0); rg.addWidget(self.region_clear_btn,4,1)
        hf.addRow(self.region_controls)
        self.hplc_controls.setVisible(False); lyt.addWidget(self.hplc_controls)

        # Generic scientific plotting controls. These reuse the same plot editor
        # and export engine but make no assumptions about column meaning.
        self.general_controls = QtWidgets.QGroupBox("General plotting")
        gv = QtWidgets.QVBoxLayout(self.general_controls)
        gf = QtWidgets.QFormLayout()
        self.general_dataset_combo = ScrollSafeComboBox(); self.general_x_combo = ScrollSafeComboBox()
        self.general_display_combo = ScrollSafeComboBox(); self.general_display_combo.addItems(["Overlay selected traces", "Separate synchronized plots"])
        self.general_normalize_combo = ScrollSafeComboBox(); self.general_normalize_combo.addItems(["None", "Maximum to 100%", "Area to 1"])
        self.general_global_offset = ScrollSafeDoubleSpinBox(); self.general_global_offset.setRange(-1e12,1e12); self.general_global_offset.setDecimals(4); self.general_global_offset.setValue(0.0)
        gf.addRow("Dataset", self.general_dataset_combo); gf.addRow("X column", self.general_x_combo); gf.addRow("Display", self.general_display_combo); gf.addRow("Display normalization", self.general_normalize_combo); gf.addRow("Stack offset", self.general_global_offset)
        gv.addLayout(gf)
        gv.addWidget(QtWidgets.QLabel("Y columns")); self.general_y_list=QtWidgets.QListWidget(); self.general_y_list.setMinimumHeight(85); gv.addWidget(self.general_y_list)
        gbuttons=QtWidgets.QHBoxLayout(); self.general_add_y_btn=QtWidgets.QPushButton("Add checked Y"); self.general_edit_trace_btn=QtWidgets.QPushButton("Edit trace…"); self.general_error_btn=QtWidgets.QPushButton("Error bars / bands…"); self.general_remove_trace_btn=QtWidgets.QPushButton("Remove selected"); self.general_clear_btn=QtWidgets.QPushButton("Clear workspace")
        gbuttons.addWidget(self.general_add_y_btn);gbuttons.addWidget(self.general_edit_trace_btn);gbuttons.addWidget(self.general_error_btn);gbuttons.addWidget(self.general_remove_trace_btn);gbuttons.addWidget(self.general_clear_btn);gv.addLayout(gbuttons)
        gv.addWidget(QtWidgets.QLabel("Plot traces / derived traces")); self.general_trace_list=QtWidgets.QListWidget(); self.general_trace_list.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection); self.general_trace_list.setMinimumHeight(95); gv.addWidget(self.general_trace_list)
        gp=QtWidgets.QGroupBox("Non-destructive processing"); gpf=QtWidgets.QFormLayout(gp)
        self.general_reference_combo=ScrollSafeComboBox(); self.general_subtract_btn=QtWidgets.QPushButton("Subtract reference from selected")
        self.general_smooth_combo=ScrollSafeComboBox(); self.general_smooth_combo.addItems(["Savitzky–Golay","Moving average","Gaussian"])
        self.general_smooth_window=ScrollSafeSpinBox(); self.general_smooth_window.setRange(3,1001); self.general_smooth_window.setSingleStep(2); self.general_smooth_window.setValue(9)
        self.general_smooth_poly=ScrollSafeSpinBox(); self.general_smooth_poly.setRange(1,9); self.general_smooth_poly.setValue(3)
        self.general_smooth_btn=QtWidgets.QPushButton("Smooth selected")
        gpf.addRow("Reference trace",self.general_reference_combo);gpf.addRow(self.general_subtract_btn);gpf.addRow("Smoothing",self.general_smooth_combo);gpf.addRow("Window",self.general_smooth_window);gpf.addRow("SG polynomial",self.general_smooth_poly);gpf.addRow(self.general_smooth_btn)
        gv.addWidget(gp)
        rb = QtWidgets.QGroupBox("Baseline correction (Raman / generic XY)")
        rbf = QtWidgets.QFormLayout(rb)
        self.general_baseline_method = ScrollSafeComboBox()
        self.general_baseline_method.addItems(["AsLS", "Rolling percentile"])
        self.general_baseline_loglam = ScrollSafeDoubleSpinBox(); self.general_baseline_loglam.setRange(1, 12); self.general_baseline_loglam.setSingleStep(.5); self.general_baseline_loglam.setDecimals(1); self.general_baseline_loglam.setValue(5.0)
        self.general_baseline_p = ScrollSafeDoubleSpinBox(); self.general_baseline_p.setRange(.001, .49); self.general_baseline_p.setDecimals(3); self.general_baseline_p.setSingleStep(.005); self.general_baseline_p.setValue(.01)
        self.general_baseline_window = ScrollSafeSpinBox(); self.general_baseline_window.setRange(5, 1001); self.general_baseline_window.setSingleStep(20); self.general_baseline_window.setValue(151)
        self.general_baseline_button = QtWidgets.QPushButton("Baseline-correct selected trace(s)")
        self.general_baseline_export_btn = QtWidgets.QPushButton("Export selected trace CSV…")
        self.general_baseline_export_btn.setToolTip("Exports the selected raw or corrected trace and a metadata JSON sidecar with processing parameters.")
        rbf.addRow("Method",self.general_baseline_method)
        rbf.addRow("AsLS log10(lambda)",self.general_baseline_loglam)
        rbf.addRow("AsLS asymmetry (p)",self.general_baseline_p)
        rbf.addRow("Rolling window (points)",self.general_baseline_window)
        rbf.addRow(self.general_baseline_button)
        rbf.addRow(self.general_baseline_export_btn)
        gv.addWidget(rb)
        self.general_composition_btn = QtWidgets.QPushButton("Composition plots: stacked bars / area…")
        self.general_composition_btn.setToolTip(
            "Create 100% stacked bars, stacked areas or composition vs cycle with SD "
            "from a General Plot dataset. Account for glycine residues per product.")
        gv.addWidget(self.general_composition_btn)
        gv.addWidget(QtWidgets.QLabel("Plot settings → Trace: points/lines; Axes: integer ticks and ranges."))
        self.general_controls.setVisible(False); lyt.addWidget(self.general_controls)

        self.oligo_box = QtWidgets.QGroupBox("OligoHunter — Direct Inject")
        oligo_box = self.oligo_box
        oligo_layout = QtWidgets.QVBoxLayout(oligo_box)
        mode_form = QtWidgets.QFormLayout()
        self.input_mode_combo = ScrollSafeComboBox()
        self.input_mode_combo.addItems([
            "Manual mass", "Molecular formula", "Amino acid library", "Amino-acid sequence", "ChemDraw structure", "Mixed AA compositions",
            "Amino-acid amides (−NH₃)", "Mixed AA amides (−NH₃)"
        ])
        mode_form.addRow("Target definition", self.input_mode_combo); oligo_layout.addLayout(mode_form)

        self.input_stack = QtWidgets.QStackedWidget(); oligo_layout.addWidget(self.input_stack)

        # Manual mass
        manual = QtWidgets.QWidget(); f = QtWidgets.QFormLayout(manual); f.setContentsMargins(0,0,0,0)
        self.mass_spin = ScrollSafeDoubleSpinBox(); self.mass_spin.setDecimals(6); self.mass_spin.setRange(1.0, 100000.0); self.mass_spin.setValue(100.0)
        self.manual_name = QtWidgets.QLineEdit("Monomer")
        f.addRow("Name", self.manual_name); f.addRow("Neutral exact mass", self.mass_spin); self.input_stack.addWidget(manual)

        # Formula
        formula_w = QtWidgets.QWidget(); f = QtWidgets.QFormLayout(formula_w); f.setContentsMargins(0,0,0,0)
        self.formula_edit = QtWidgets.QLineEdit(); self.formula_edit.setPlaceholderText("e.g. C6H13NO2")
        self.formula_apply_btn = QtWidgets.QPushButton("Calculate from formula")
        f.addRow("Formula", self.formula_edit); f.addRow(self.formula_apply_btn); self.input_stack.addWidget(formula_w)

        # Amino acid
        aa_w = QtWidgets.QWidget(); f = QtWidgets.QFormLayout(aa_w); f.setContentsMargins(0,0,0,0)
        self.aa_combo = ScrollSafeComboBox(); self.add_custom_aa_btn = QtWidgets.QPushButton("Add custom amino acid…")
        f.addRow("Amino acid", self.aa_combo); f.addRow(self.add_custom_aa_btn); self.input_stack.addWidget(aa_w)

        # Sequence
        seq_w = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(seq_w); v.setContentsMargins(0,0,0,0)
        seq_add = QtWidgets.QHBoxLayout(); self.seq_aa_combo = ScrollSafeComboBox(); self.seq_add_btn = QtWidgets.QPushButton("Add"); self.seq_clear_btn = QtWidgets.QPushButton("Clear")
        seq_add.addWidget(self.seq_aa_combo,1); seq_add.addWidget(self.seq_add_btn); seq_add.addWidget(self.seq_clear_btn); v.addLayout(seq_add)
        self.sequence_edit = QtWidgets.QLineEdit(); self.sequence_edit.setPlaceholderText("Gly-Ala-Gly or GAG")
        v.addWidget(self.sequence_edit); self.sequence_calc_btn = QtWidgets.QPushButton("Calculate sequence"); v.addWidget(self.sequence_calc_btn); self.input_stack.addWidget(seq_w)

        # ChemDraw
        cdx_w = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(cdx_w); v.setContentsMargins(0,0,0,0)
        self.chemdraw_btn = QtWidgets.QPushButton("Load .cdxml / .cdx…"); v.addWidget(self.chemdraw_btn)
        self.chemdraw_label = QtWidgets.QLabel("No ChemDraw structure loaded"); self.chemdraw_label.setWordWrap(True); v.addWidget(self.chemdraw_label)
        self.input_stack.addWidget(cdx_w)

        # Mixed compositions
        mix_w = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(mix_w); v.setContentsMargins(0,0,0,0)
        v.addWidget(QtWidgets.QLabel("Select amino acids. MS1 permutations with the same composition are collapsed."))
        self.mix_list = QtWidgets.QListWidget(); self.mix_list.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.NoSelection); self.mix_list.setMaximumHeight(155); v.addWidget(self.mix_list)
        self.input_stack.addWidget(mix_w)

        # Dedicated C-terminal primary carboxamide monomer mode; preserve
        # the old six mode indices for backward-compatible saved sessions.
        amide_w = QtWidgets.QWidget(); af = QtWidgets.QFormLayout(amide_w)
        af.setContentsMargins(0,0,0,0)
        self.aa_amide_combo = ScrollSafeComboBox()
        af.addRow("Alpha-amino acid amide",self.aa_amide_combo)
        amide_note = QtWidgets.QLabel("The free α-COOH becomes α-CONH₂. "
            "Every new peptide bond removes NH₃, leaving one C-terminal amide (–CONH₂). "
            "Assumes backbone coupling; side-chain reactions are not enumerated.")
        amide_note.setWordWrap(True); af.addRow(amide_note)
        self.input_stack.addWidget(amide_w)

        amix_w=QtWidgets.QWidget(); amv=QtWidgets.QVBoxLayout(amix_w)
        amv.setContentsMargins(0,0,0,0)
        msg=QtWidgets.QLabel("Choose amidated α-amino acid monomers. Each backbone "
            "coupling removes NH₃; permutations with identical MS1 formula are collapsed.")
        msg.setWordWrap(True); amv.addWidget(msg)
        self.mix_amide_list=QtWidgets.QListWidget()
        self.mix_amide_list.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.NoSelection)
        self.mix_amide_list.setMaximumHeight(155); amv.addWidget(self.mix_amide_list)
        self.input_stack.addWidget(amix_w)

        self.molecule_summary = QtWidgets.QLabel()
        self.molecule_summary.setWordWrap(True)
        self.molecule_summary.setTextFormat(QtCore.Qt.TextFormat.RichText)
        # Use palette roles rather than fixed light colors so this information
        # panel remains legible under both dark and light Qt/system themes.
        self.molecule_summary.setStyleSheet(
            "QLabel { "
            "background-color: palette(base); "
            "color: palette(text); "
            "padding: 7px; "
            "border: 1px solid palette(mid); "
            "border-radius: 3px; "
            "}"
        )
        oligo_layout.addWidget(self.molecule_summary)

        termini_row = QtWidgets.QHBoxLayout()
        self.terminal_groups_btn = QtWidgets.QPushButton("Initiators / terminal caps…")
        self.terminal_groups_btn.setToolTip(
            "Specify an N-terminal initiator and/or C-terminal cap. A full "
            "N-terminal acid blocks on amino-acid amide chains lose H₂O; "
            "internal/C-terminal amide-exchange bonds lose NH₃. End caps "
            "modify an existing chain terminus without adding a residue.")
        termini_row.addWidget(self.terminal_groups_btn)
        termini_row.addStretch(1)
        oligo_layout.addLayout(termini_row)
        self.terminal_summary_label = QtWidgets.QLabel("Standard free ends; no initiator")
        self.terminal_summary_label.setTextFormat(QtCore.Qt.TextFormat.PlainText)
        self.terminal_summary_label.setWordWrap(True)
        oligo_layout.addWidget(self.terminal_summary_label)

        search_form = QtWidgets.QFormLayout()
        self.nmin_spin = ScrollSafeSpinBox(); self.nmin_spin.setRange(1, 100); self.nmin_spin.setValue(2)
        self.nmax_spin = ScrollSafeSpinBox(); self.nmax_spin.setRange(1, 100); self.nmax_spin.setValue(12)
        self.charge_spin = ScrollSafeSpinBox(); self.charge_spin.setRange(1, 8); self.charge_spin.setValue(1)
        self.tolerance_spin = ScrollSafeDoubleSpinBox(); self.tolerance_spin.setDecimals(4); self.tolerance_spin.setRange(0.0001, 1000); self.tolerance_spin.setValue(0.3)
        self.tolerance_unit_combo = ScrollSafeComboBox(); self.tolerance_unit_combo.addItems(["Da", "ppm"])
        tol_row = QtWidgets.QWidget(); hl = QtWidgets.QHBoxLayout(tol_row); hl.setContentsMargins(0,0,0,0); hl.addWidget(self.tolerance_spin); hl.addWidget(self.tolerance_unit_combo)
        self.isotope_check = QtWidgets.QCheckBox("Evaluate formula-based isotope envelope (supporting evidence only)")
        self.isotope_check.setChecked(False)
        self.isotope_max_spin = ScrollSafeSpinBox(); self.isotope_max_spin.setRange(1,6); self.isotope_max_spin.setValue(4)
        search_form.addRow("Minimum n / length", self.nmin_spin); search_form.addRow("Maximum n / length", self.nmax_spin)
        search_form.addRow("Charge |z|", self.charge_spin); search_form.addRow("Mass tolerance", tol_row)
        search_form.addRow(self.isotope_check); search_form.addRow("Highest isotope", self.isotope_max_spin)
        oligo_layout.addLayout(search_form)

        buttons = QtWidgets.QHBoxLayout(); self.run_oligo_btn = QtWidgets.QPushButton("Run OligoHunter"); self.oligo_help_btn = QtWidgets.QPushButton("Interpretation guide")
        buttons.addWidget(self.run_oligo_btn,1); buttons.addWidget(self.oligo_help_btn); oligo_layout.addLayout(buttons)
        lyt.addWidget(oligo_box)

        self.export_results_btn = QtWidgets.QPushButton("Export OligoHunter results + legend")
        self.export_results_btn.setEnabled(False); lyt.addWidget(self.export_results_btn); lyt.addStretch(1)
        splitter.addWidget(left_scroll)

        right_split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        self.right_split = right_split
        splitter.addWidget(right_split); splitter.setStretchFactor(1,1)
        plot_wrap = QtWidgets.QWidget(); p_layout = QtWidgets.QVBoxLayout(plot_wrap); p_layout.setContentsMargins(0,0,0,0)
        toolbar = QtWidgets.QHBoxLayout()
        self.zoom_btn = QtWidgets.QToolButton(); self.zoom_btn.setText("Zoom"); self.zoom_btn.setCheckable(True); self.zoom_btn.setChecked(True)
        self.pan_btn = QtWidgets.QToolButton(); self.pan_btn.setText("Pan"); self.pan_btn.setCheckable(True)
        self.reset_view_btn = QtWidgets.QToolButton(); self.reset_view_btn.setText("Reset view")
        self.auto_y_btn = QtWidgets.QToolButton(); self.auto_y_btn.setText("Auto Y"); self.auto_y_btn.setToolTip("Fit Y scale to the currently visible X range")
        wheel_note = QtWidgets.QLabel("Wheel: Y scale"); wheel_note.setToolTip("Mouse wheel changes only the displayed Y/intensity scale; it does not alter X or numerical data")
        self.add_overlay_btn = QtWidgets.QPushButton("Add to overlay")
        self.overlay_toggle_btn = QtWidgets.QPushButton("Show overlay"); self.overlay_toggle_btn.setCheckable(True)
        self.lower_panel_btn = QtWidgets.QToolButton()
        self.lower_panel_btn.setText("Hide details")
        self.lower_panel_btn.setCheckable(True)
        self.lower_panel_btn.setChecked(True)
        self.lower_panel_btn.setToolTip("Collapse or restore the lower results/annotation panel to enlarge the plot")
        self.plot_settings_btn = QtWidgets.QPushButton("Plot settings")
        self.export_qt_btn = QtWidgets.QPushButton("Export plot (Qt)")
        self.export_qt_btn.setToolTip("Save the exact visible Qt zoom, labels, and annotations as high-resolution PNG or vector SVG")
        self.export_plot_btn = QtWidgets.QPushButton("Export with Matplotlib")
        self.export_plot_btn.setToolTip("Rebuild full-resolution data in Matplotlib using your chosen SciencePlots style; PNG/PDF/SVG/TIFF")
        toolbar.addWidget(self.zoom_btn); toolbar.addWidget(self.pan_btn); toolbar.addWidget(self.reset_view_btn); toolbar.addWidget(self.auto_y_btn); toolbar.addWidget(wheel_note)
        toolbar.addSpacing(8); toolbar.addWidget(self.add_overlay_btn); toolbar.addWidget(self.overlay_toggle_btn); toolbar.addWidget(self.lower_panel_btn); toolbar.addStretch(1); toolbar.addWidget(self.plot_settings_btn); toolbar.addWidget(self.export_qt_btn); toolbar.addWidget(self.export_plot_btn)
        p_layout.addLayout(toolbar)

        self.view_box = IntensityScaleViewBox()
        self.view_box.reset_callback = self._reset_plot_view
        self.view_box.region_drag_callback = self._update_rt_region_drag
        self.plot = pg.PlotWidget(background="w", viewBox=self.view_box,
                                  axisItems={"bottom": ControlledAxisItem("bottom"),
                                             "left": ControlledAxisItem("left")})
        self.plot.showGrid(x=False,y=False); self.plot.getAxis("left").setTextPen("k"); self.plot.getAxis("bottom").setTextPen("k")
        self.plot.setLabel("bottom","m/z"); self.plot.setLabel("left","Intensity"); self.plot.setClipToView(True); self.view_box.setMouseMode(pg.ViewBox.RectMode)
        try:self.plot.setDownsampling(auto=True, mode="peak")
        except Exception:pass
        self.plot.setToolTip("Double-click resets the view. General Plot: wheel zooms X and Y around the pointer; MS: wheel changes intensity scale.")
        self.plot_stack = QtWidgets.QStackedWidget()
        self.plot_stack.addWidget(self.plot)
        self.hplc_graphics = pg.GraphicsLayoutWidget()
        _set_graphics_widget_background(self.hplc_graphics, "w")
        self.hplc_graphics.setToolTip("LC/DAD: Ctrl+click defines a chromatographic peak. Drag RT selection when enabled. Double-click resets all synchronized plots.")
        self.plot_stack.addWidget(self.hplc_graphics)
        p_layout.addWidget(self.plot_stack,1); right_split.addWidget(plot_wrap)
        # Replace the pyqtgraph version-dependent context menu exporter with
        # our own high-DPI PNG / vector-SVG path for both Qt plot containers.
        for export_view in (self.plot, self.hplc_graphics):
            export_view.viewport().installEventFilter(self)
        self._refresh_export_buttons()
        self.plot.getViewBox().sigRangeChanged.connect(lambda *_: self._schedule_auto_peak_labels())
        self.hplc_graphics.scene().sigMouseClicked.connect(self._hplc_mouse_clicked)

        self.tabs = QtWidgets.QTabWidget()

        # OligoHunter results with column visibility controls.
        self.results_page = QtWidgets.QWidget(); results_page=self.results_page; rv = QtWidgets.QVBoxLayout(results_page); rv.setContentsMargins(4,4,4,4)
        rc = QtWidgets.QHBoxLayout()
        self.column_preset_combo = ScrollSafeComboBox(); self.column_preset_combo.addItems(["Basic", "Quantitation", "Isotope", "Full", "Custom"])
        self.choose_columns_btn = QtWidgets.QPushButton("Choose columns…")
        self.annotate_oligo_btn = QtWidgets.QPushButton("Annotate selected targets")
        self.export_visible_check = QtWidgets.QCheckBox("Export visible columns only")
        rc.addWidget(QtWidgets.QLabel("Table view:")); rc.addWidget(self.column_preset_combo); rc.addWidget(self.choose_columns_btn); rc.addWidget(self.annotate_oligo_btn); rc.addStretch(1); rc.addWidget(self.export_visible_check)
        rv.addLayout(rc)
        self.results_table = QtWidgets.QTableWidget(); self.results_table.setAlternatingRowColors(True); self.results_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows); self.results_table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection); self.results_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        rv.addWidget(self.results_table,1); self.tabs.addTab(results_page,"OligoHunter results")

        # Dedicated sub-tabs keep the results table usable on laptop displays.
        # The previous stacked peak + annotation + auto-label tables each got
        # only a few visible rows when the upper MS plot was large.
        self.annotation_page = QtWidgets.QWidget()
        av = QtWidgets.QVBoxLayout(self.annotation_page)
        av.setContentsMargins(4, 4, 4, 4)
        self.ms_annotation_sections = QtWidgets.QTabWidget()
        av.addWidget(self.ms_annotation_sections, 1)

        # The frequently used manual annotations get the entire lower panel.
        ann_page = QtWidgets.QWidget()
        annv = QtWidgets.QVBoxLayout(ann_page)
        annv.setContentsMargins(3, 5, 3, 3)
        ah = QtWidgets.QHBoxLayout()
        self.add_annotation_btn = QtWidgets.QPushButton("Annotate by m/z…")
        self.edit_annotation_btn = QtWidgets.QPushButton("Edit selected…")
        self.remove_annotation_btn = QtWidgets.QPushButton("Remove selected")
        self.clear_annotations_btn = QtWidgets.QPushButton("Clear annotations")
        for button in (self.add_annotation_btn, self.edit_annotation_btn,
                       self.remove_annotation_btn, self.clear_annotations_btn):
            ah.addWidget(button)
        ah.addStretch(1)
        annv.addLayout(ah)
        self.annotation_table = QtWidgets.QTableWidget(0, 9)
        self.annotation_table.setHorizontalHeaderLabels([
            "Visible", "Label", "m/z", "Intensity", "Assignment", "Notes",
            "Show label", "Marker", "Color"])
        self.annotation_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.annotation_table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.annotation_table.setAlternatingRowColors(True)
        annv.addWidget(self.annotation_table, 1)
        marker_row = QtWidgets.QHBoxLayout()
        marker_row.addWidget(QtWidgets.QLabel("Marker style:"))
        self.ms_marker_style_combo = ScrollSafeComboBox()
        for display, value in (("Circle", "circle"), ("Vertical line", "line"), ("None", "none")):
            self.ms_marker_style_combo.addItem(display, value)
        self.ms_marker_style_combo.setCurrentIndex(1)  # Existing default: vertical line
        self.ms_marker_style_combo.setToolTip("Default marker for new MS annotations; apply to selected or all current-run annotations")
        self.ms_marker_selected_btn = QtWidgets.QPushButton("Apply to selected")
        self.ms_marker_all_btn = QtWidgets.QPushButton("Apply to this run")
        marker_row.addWidget(self.ms_marker_style_combo)
        marker_row.addWidget(self.ms_marker_selected_btn)
        marker_row.addWidget(self.ms_marker_all_btn)
        marker_row.addStretch(1)
        annv.addLayout(marker_row)
        move_row = QtWidgets.QHBoxLayout()
        self.drag_ms_annotations_check = QtWidgets.QCheckBox("Drag annotation text")
        self.drag_ms_annotations_check.setChecked(True)
        self.drag_ms_annotations_check.setToolTip("Left-drag a red label; peak marker and measured m/z stay fixed. Positions save in .hplcms sessions.")
        self.reset_ms_annotation_pos_btn = QtWidgets.QPushButton("Reset selected label position")
        move_row.addWidget(self.drag_ms_annotations_check)
        move_row.addWidget(self.reset_ms_annotation_pos_btn)
        move_row.addStretch(1)
        annv.addLayout(move_row)
        self.ms_annotation_sections.addTab(ann_page, "Manual annotations")

        auto_page = QtWidgets.QWidget()
        auto_layout = QtWidgets.QVBoxLayout(auto_page)
        auto_layout.setContentsMargins(3, 5, 3, 3)
        auto_note = QtWidgets.QLabel("Uncheck an m/z to hide its automatic label. Choices persist in analysis sessions.")
        auto_note.setWordWrap(True)
        auto_layout.addWidget(auto_note)
        self.auto_peak_list = QtWidgets.QTableWidget(0, 3)
        self.auto_peak_list.setHorizontalHeaderLabels(["Show", "m/z", "Intensity"])
        self.auto_peak_list.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.auto_peak_list.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        auto_layout.addWidget(self.auto_peak_list, 1)
        auto_buttons = QtWidgets.QHBoxLayout()
        self.auto_peak_show_all_btn = QtWidgets.QPushButton("Show all in view")
        self.auto_peak_hide_all_btn = QtWidgets.QPushButton("Hide all in view")
        auto_buttons.addWidget(self.auto_peak_show_all_btn)
        auto_buttons.addWidget(self.auto_peak_hide_all_btn)
        auto_buttons.addStretch(1)
        auto_layout.addLayout(auto_buttons)
        self.ms_annotation_sections.addTab(auto_page, "Automatic m/z labels")

        defined_page = QtWidgets.QWidget()
        pv = QtWidgets.QVBoxLayout(defined_page)
        pv.setContentsMargins(3, 5, 3, 3)
        ph = QtWidgets.QHBoxLayout()
        self.define_peak_btn = QtWidgets.QPushButton("Define peak by m/z…")
        self.annotate_defined_btn = QtWidgets.QPushButton("Annotate selected peaks")
        self.remove_defined_btn = QtWidgets.QPushButton("Remove defined")
        self.clear_defined_btn = QtWidgets.QPushButton("Clear defined")
        for button in (self.define_peak_btn, self.annotate_defined_btn,
                       self.remove_defined_btn, self.clear_defined_btn):
            ph.addWidget(button)
        ph.addStretch(1)
        pv.addLayout(ph)
        pv.addWidget(QtWidgets.QLabel("Ctrl+click on the spectrum to define a peak."))
        self.defined_peak_table = QtWidgets.QTableWidget(0, 4)
        self.defined_peak_table.setHorizontalHeaderLabels(["Selected", "m/z", "Intensity", "Visible"])
        self.defined_peak_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.defined_peak_table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.defined_peak_table.setAlternatingRowColors(True)
        pv.addWidget(self.defined_peak_table, 1)
        self.ms_annotation_sections.addTab(defined_page, "Defined peaks")
        self.tabs.addTab(self.annotation_page, "MS peaks & annotations")

        # Chromatographic peak definition/annotation is channel-aware and kept
        # separate from MS annotations.
        self.chrom_annotation_page=QtWidgets.QWidget(); cav=QtWidgets.QVBoxLayout(self.chrom_annotation_page);cav.setContentsMargins(4,4,4,4)
        cpbox=QtWidgets.QGroupBox("Defined LC peaks");cpv=QtWidgets.QVBoxLayout(cpbox)
        cph=QtWidgets.QHBoxLayout();self.chrom_define_peak_btn=QtWidgets.QPushButton("Define peak by RT…");self.chrom_annotate_defined_btn=QtWidgets.QPushButton("Annotate selected peaks");self.chrom_remove_defined_btn=QtWidgets.QPushButton("Remove defined");self.chrom_clear_defined_btn=QtWidgets.QPushButton("Clear defined")
        cph.addWidget(self.chrom_define_peak_btn);cph.addWidget(self.chrom_annotate_defined_btn);cph.addWidget(self.chrom_remove_defined_btn);cph.addWidget(self.chrom_clear_defined_btn);cph.addStretch(1);cph.addWidget(QtWidgets.QLabel("Ctrl+click chromatogram to define"));cpv.addLayout(cph)
        self.chrom_defined_table=QtWidgets.QTableWidget(0,5);self.chrom_defined_table.setHorizontalHeaderLabels(["Selected","RT (min)","Signal","Channel","Visible"]);self.chrom_defined_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows);self.chrom_defined_table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection);self.chrom_defined_table.setAlternatingRowColors(True);cpv.addWidget(self.chrom_defined_table);cav.addWidget(cpbox)
        cabox=QtWidgets.QGroupBox("LC annotations");cavv=QtWidgets.QVBoxLayout(cabox)
        cah=QtWidgets.QHBoxLayout();self.chrom_add_annotation_btn=QtWidgets.QPushButton("Annotate by RT…");self.chrom_edit_annotation_btn=QtWidgets.QPushButton("Edit selected…");self.chrom_remove_annotation_btn=QtWidgets.QPushButton("Remove selected");self.chrom_clear_annotations_btn=QtWidgets.QPushButton("Clear annotations")
        cah.addWidget(self.chrom_add_annotation_btn);cah.addWidget(self.chrom_edit_annotation_btn);cah.addWidget(self.chrom_remove_annotation_btn);cah.addWidget(self.chrom_clear_annotations_btn);cah.addStretch(1);cavv.addLayout(cah)
        self.chrom_annotation_table=QtWidgets.QTableWidget(0,10);self.chrom_annotation_table.setHorizontalHeaderLabels(["Visible","Label","RT (min)","Signal","Channel","Assignment","Notes","Show label","Marker","Color"]);self.chrom_annotation_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows);self.chrom_annotation_table.setAlternatingRowColors(True);cavv.addWidget(self.chrom_annotation_table,1);cav.addWidget(cabox,1)
        self.tabs.addTab(self.chrom_annotation_page,"LC peaks & annotations")

        # Overlay manager for MS spectra and HPLC chromatograms.
        self.overlay_page = QtWidgets.QWidget(); overlay_page=self.overlay_page; ov = QtWidgets.QVBoxLayout(overlay_page); ov.setContentsMargins(4,4,4,4)
        oh = QtWidgets.QHBoxLayout(); self.overlay_norm_combo = ScrollSafeComboBox(); self.overlay_norm_combo.addItems(["Raw", "Each to 100%"]); self.overlay_offset_spin = ScrollSafeDoubleSpinBox(); self.overlay_offset_spin.setRange(0,1e12); self.overlay_offset_spin.setDecimals(3); self.overlay_offset_spin.setValue(0.0); self.overlay_remove_btn = QtWidgets.QPushButton("Remove selected"); self.overlay_clear_btn = QtWidgets.QPushButton("Clear")
        oh.addWidget(QtWidgets.QLabel("Normalization")); oh.addWidget(self.overlay_norm_combo); oh.addWidget(QtWidgets.QLabel("Vertical offset")); oh.addWidget(self.overlay_offset_spin); oh.addWidget(self.overlay_remove_btn); oh.addWidget(self.overlay_clear_btn); oh.addStretch(1); ov.addLayout(oh)
        self.overlay_edit_btn = QtWidgets.QPushButton("Edit selected trace…"); oh.insertWidget(6, self.overlay_edit_btn)
        self.overlay_table = QtWidgets.QTableWidget(0,8); self.overlay_table.setHorizontalHeaderLabels(["Visible","Label","Type","Color","Width","Style","Opacity","Own offset"]); self.overlay_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows); self.overlay_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.DoubleClicked | QtWidgets.QAbstractItemView.EditTrigger.EditKeyPressed); self.overlay_table.setAlternatingRowColors(True); ov.addWidget(self.overlay_table,1)
        self.tabs.addTab(overlay_page,"Overlay manager")

        self.metadata_text = QtWidgets.QPlainTextEdit(); self.metadata_text.setReadOnly(True); self.tabs.addTab(self.metadata_text,"Metadata")
        self.oligo_help_text = QtWidgets.QTextBrowser(); self.oligo_help_text.setHtml(self._oligohunter_help_html()); self.tabs.addTab(self.oligo_help_text,"OligoHunter guide")
        right_split.addWidget(self.tabs)
        right_split.setStretchFactor(0, 5)
        right_split.setStretchFactor(1, 2)
        right_split.setSizes([700, 270])
        self.lower_panel_btn.toggled.connect(self._set_lower_panel_visible)
        self.ms_marker_style_combo.currentIndexChanged.connect(self._ms_marker_default_changed)
        self.ms_marker_selected_btn.clicked.connect(lambda: self._apply_ms_marker_style(selected_only=True))
        self.ms_marker_all_btn.clicked.connect(lambda: self._apply_ms_marker_style(selected_only=False))

        self.open_data_btn.clicked.connect(self._open_data_files); self.open_folder_btn.clicked.connect(self._open_folder)
        self.open_general_btn.clicked.connect(self._open_general_files)
        self.general_dataset_combo.currentIndexChanged.connect(self._general_dataset_changed); self.general_x_combo.currentIndexChanged.connect(self._general_columns_changed)
        self.general_add_y_btn.clicked.connect(self._general_add_checked_y); self.general_trace_list.itemChanged.connect(self._general_trace_item_changed)
        self.general_display_combo.currentIndexChanged.connect(self._draw_general); self.general_normalize_combo.currentIndexChanged.connect(self._draw_general); self.general_global_offset.valueChanged.connect(self._draw_general)
        self.general_subtract_btn.clicked.connect(self._general_subtract); self.general_smooth_btn.clicked.connect(self._general_smooth); self.general_baseline_button.clicked.connect(self._general_correct_baseline); self.general_baseline_export_btn.clicked.connect(self._general_export_trace_csv)
        self.general_composition_btn.clicked.connect(self._open_composition_dialog); self.general_remove_trace_btn.clicked.connect(self._general_remove_selected); self.general_edit_trace_btn.clicked.connect(self._general_edit_selected_trace); self.general_error_btn.clicked.connect(self._general_configure_errors); self.general_clear_btn.clicked.connect(self._general_clear_workspace)
        self.injection_list.currentRowChanged.connect(self._select_injection); self.signal_view_combo.currentIndexChanged.connect(self._switch_signal_view); self.polarity_combo.currentTextChanged.connect(self._refresh_spectrum); self.aggregate_combo.currentTextChanged.connect(self._refresh_spectrum)
        self.hplc_detector_combo.currentIndexChanged.connect(self._select_hplc_dataset); self.hplc_channel_combo.currentIndexChanged.connect(self._refresh_chromatogram)
        self.hplc_trace_list.itemChanged.connect(self._refresh_hplc_visibility); self.hplc_display_combo.currentIndexChanged.connect(self._refresh_hplc_visibility)
        self.region_select_btn.toggled.connect(self._toggle_rt_region_selection); self.region_show_ms_btn.clicked.connect(self._show_ms_from_rt_region); self.region_clear_btn.clicked.connect(self._clear_rt_region)
        self.full_run_check.toggled.connect(self._toggle_scan_range); self.time_start_spin.valueChanged.connect(self._refresh_spectrum); self.time_end_spin.valueChanged.connect(self._refresh_spectrum)
        self.auto_peak_labels_check.toggled.connect(self._redraw_auto_peak_labels); self.auto_peak_count_spin.valueChanged.connect(self._redraw_auto_peak_labels); self.auto_peak_threshold_spin.valueChanged.connect(self._redraw_auto_peak_labels)
        self.input_mode_combo.currentIndexChanged.connect(self._update_input_mode); self.mass_spin.valueChanged.connect(self._update_manual_mass); self.manual_name.textChanged.connect(self._update_manual_mass)
        self.formula_apply_btn.clicked.connect(self._apply_formula); self.aa_combo.currentIndexChanged.connect(self._select_amino_acid); self.aa_amide_combo.currentIndexChanged.connect(self._select_amino_acid_amide); self.add_custom_aa_btn.clicked.connect(self._add_custom_amino_acid)
        self.seq_add_btn.clicked.connect(self._append_sequence_aa); self.seq_clear_btn.clicked.connect(lambda: self.sequence_edit.clear()); self.sequence_calc_btn.clicked.connect(self._apply_sequence); self.sequence_edit.returnPressed.connect(self._apply_sequence)
        self.chemdraw_btn.clicked.connect(self._load_chemdraw)
        self.run_oligo_btn.clicked.connect(self._run_oligohunter); self.oligo_help_btn.clicked.connect(lambda: self.tabs.setCurrentWidget(self.oligo_help_text)); self.export_results_btn.clicked.connect(self._export_results)
        self.terminal_groups_btn.clicked.connect(self._configure_terminal_groups)
        self.plot_settings_btn.clicked.connect(self._edit_plot_settings); self.export_qt_btn.clicked.connect(self._export_default_plot); self.export_plot_btn.clicked.connect(self._export_alternate_plot); self.zoom_btn.clicked.connect(self._activate_zoom_mode); self.pan_btn.clicked.connect(self._activate_pan_mode); self.reset_view_btn.clicked.connect(self._reset_plot_view); self.auto_y_btn.clicked.connect(self._auto_y_visible)
        self.add_overlay_btn.clicked.connect(self._add_current_to_overlay); self.overlay_toggle_btn.toggled.connect(self._toggle_overlay); self.overlay_norm_combo.currentIndexChanged.connect(self._redraw_if_overlay); self.overlay_offset_spin.valueChanged.connect(self._redraw_if_overlay); self.overlay_remove_btn.clicked.connect(self._remove_overlay_selected); self.overlay_clear_btn.clicked.connect(self._clear_overlay); self.overlay_edit_btn.clicked.connect(self._edit_selected_overlay_trace); self.overlay_table.itemChanged.connect(self._overlay_item_changed); self.overlay_table.cellDoubleClicked.connect(self._overlay_cell_double_clicked)
        self.results_table.itemSelectionChanged.connect(self._highlight_selected_oligomer); self.column_preset_combo.currentTextChanged.connect(self._apply_column_preset); self.choose_columns_btn.clicked.connect(self._choose_result_columns); self.annotate_oligo_btn.clicked.connect(self._annotate_selected_oligomers)
        self.define_peak_btn.clicked.connect(self._define_peak_by_dialog); self.annotate_defined_btn.clicked.connect(self._annotate_selected_defined_peaks); self.remove_defined_btn.clicked.connect(self._remove_selected_defined_peaks); self.clear_defined_btn.clicked.connect(self._clear_defined_peaks); self.defined_peak_table.itemChanged.connect(self._defined_peak_item_changed)
        self.add_annotation_btn.clicked.connect(self._add_annotation_by_dialog); self.edit_annotation_btn.clicked.connect(self._edit_selected_annotation); self.remove_annotation_btn.clicked.connect(self._remove_selected_annotations); self.clear_annotations_btn.clicked.connect(self._clear_annotations); self.annotation_table.itemChanged.connect(self._annotation_item_changed); self.annotation_table.cellDoubleClicked.connect(self._annotation_cell_double_clicked)
        self.reset_ms_annotation_pos_btn.clicked.connect(self._reset_selected_ms_label_positions)
        self.auto_peak_list.itemChanged.connect(self._auto_peak_item_changed)
        self.auto_peak_show_all_btn.clicked.connect(lambda:self._set_all_auto_label_visibility(True))
        self.auto_peak_hide_all_btn.clicked.connect(lambda:self._set_all_auto_label_visibility(False))
        self.chrom_define_peak_btn.clicked.connect(self._define_chrom_peak_by_dialog); self.chrom_annotate_defined_btn.clicked.connect(self._annotate_selected_chrom_peaks); self.chrom_remove_defined_btn.clicked.connect(self._remove_selected_chrom_peaks); self.chrom_clear_defined_btn.clicked.connect(self._clear_chrom_defined_peaks); self.chrom_defined_table.itemChanged.connect(self._chrom_defined_item_changed)
        self.chrom_add_annotation_btn.clicked.connect(self._add_chrom_annotation_by_dialog); self.chrom_edit_annotation_btn.clicked.connect(self._edit_selected_chrom_annotation); self.chrom_remove_annotation_btn.clicked.connect(self._remove_selected_chrom_annotations); self.chrom_clear_annotations_btn.clicked.connect(self._clear_chrom_annotations); self.chrom_annotation_table.itemChanged.connect(self._chrom_annotation_item_changed); self.chrom_annotation_table.cellDoubleClicked.connect(self._chrom_annotation_cell_double_clicked)
        self.plot.scene().sigMouseClicked.connect(self._plot_mouse_clicked)

        file_menu = self.menuBar().insertMenu(self.menuBar().actions()[0], "File") if self.menuBar().actions() else self.menuBar().addMenu("File")
        open_session_action = file_menu.addAction("Open analysis session…")
        save_session_action = file_menu.addAction("Save session")
        save_as_session_action = file_menu.addAction("Save session as…")
        save_standalone_action = file_menu.addAction("Export self-contained session snapshot…")
        save_portable_action = file_menu.addAction("Export portable session with original files…")
        save_session_action.setShortcut(QtGui.QKeySequence.StandardKey.Save)
        open_session_action.setShortcut(QtGui.QKeySequence.StandardKey.Open)
        save_session_action.triggered.connect(self._save_session)
        save_as_session_action.triggered.connect(lambda:self._save_session_as(portable=False))
        save_standalone_action.triggered.connect(lambda:self._save_session_as(standalone=True))
        save_portable_action.triggered.connect(lambda:self._save_session_as(portable=True))
        open_session_action.triggered.connect(self._open_session)
        # Track meaningful user edits for autosave and the unsaved marker. The
        # save routine records the *whole* workspace, not just these controls.
        for signal in (self.general_trace_list.itemChanged, self.general_display_combo.currentIndexChanged,
                       self.general_normalize_combo.currentIndexChanged, self.general_global_offset.valueChanged,
                       self.overlay_table.itemChanged, self.annotation_table.itemChanged,
                       self.chrom_annotation_table.itemChanged, self.results_table.itemChanged):
            signal.connect(self._mark_session_dirty)
        for widget in (self.general_error_btn,self.general_add_y_btn,self.general_subtract_btn,
                       self.general_smooth_btn,self.general_baseline_button,self.general_remove_trace_btn,
                       self.general_edit_trace_btn,self.run_oligo_btn,self.add_annotation_btn,
                       self.define_peak_btn,self.chrom_add_annotation_btn,self.chrom_define_peak_btn,
                       self.add_overlay_btn,self.overlay_clear_btn,self.clear_defined_btn,
                       self.clear_annotations_btn,self.chrom_clear_annotations_btn):
            widget.clicked.connect(self._mark_session_dirty)

        for signal in (self.polarity_combo.currentTextChanged,self.aggregate_combo.currentTextChanged,
                       self.nmin_spin.valueChanged,self.nmax_spin.valueChanged,
                       self.tolerance_spin.valueChanged,self.tolerance_unit_combo.currentTextChanged,
                       self.isotope_check.toggled,self.auto_peak_labels_check.toggled,
                       self.auto_peak_count_spin.valueChanged,self.auto_peak_threshold_spin.valueChanged,
                       self.hplc_display_combo.currentIndexChanged,self.general_dataset_combo.currentIndexChanged,
                       self.overlay_toggle_btn.toggled,self.signal_view_combo.currentIndexChanged):
            signal.connect(self._mark_session_dirty)
        self.plot_settings_btn.clicked.connect(self._mark_session_dirty)

        help_menu = self.menuBar().addMenu("Help")
        self.diagnostics_action = help_menu.addAction("System diagnostics…")
        self.diagnostics_action.triggered.connect(self._show_system_diagnostics)

    def _oligohunter_help_html(self):
        rows = "".join(f"<tr><td><b>{k}</b></td><td>{v}</td></tr>" for k,v in OLIGOHUNTER_STATUS_GUIDE.items())
        return f"""
        <html><body style='font-family:sans-serif'>
        <h2>OligoHunter interpretation guide</h2>
        <p><b>Important:</b> {OLIGOHUNTER_INTERPRETATION_NOTES}</p>
        <h3>Mass-series chemistry</h3>
        <p>For a molecular unit of neutral mass <i>x</i>, the standard condensation series is M<sub>n</sub> = n·x − (n−1)·18.010565 Da. When a formula is available, OligoHunter performs the same subtraction at the elemental-composition level and recalculates the exact mass from the resulting formula.</p>
        <h3>Evidence classes</h3><table border='1' cellspacing='0' cellpadding='5'>{rows}</table>
        <h3>Isotope evidence</h3>
        <p>Isotope matching is <b>optional supporting evidence</b>. It never removes a mass-window result. With a formula available, OligoHunter calculates an M/M+1/M+2… envelope from natural isotope abundances, searches each expected isotope using the same tolerance, and reports a pattern score plus the number of informative isotope peaks matched.</p>
        <ul><li><b>Pattern supported:</b> at least two informative isotope peaks matched and score ≥70/100.</li><li><b>Partial support:</b> at least one informative isotope peak matched but the full criterion was not met.</li><li><b>No supporting isotopes:</b> isotope evidence is weak/absent; this is not a rejection.</li></ul>
        <h3>Target inputs</h3>
        <ul><li><b>Manual mass:</b> mass-only search; formula isotope matching is unavailable.</li><li><b>Molecular formula:</b> calculates monoisotopic exact mass and average molar mass.</li><li><b>Amino acid library:</b> the 20 canonical proteinogenic amino acids plus saved custom entries.</li><li><b>Amino-acid sequence:</b> e.g. Gly-Ala-Gly; internal peptide-bond formation automatically subtracts water.</li><li><b>ChemDraw:</b> .cdxml/.cdx structures are parsed with RDKit; review counterions/disconnected fragments before searching.</li><li><b>Mixed AA compositions:</b> generates unique compositions. Sequence permutations with the same MS1 formula/mass are collapsed and the number of possible ordered sequences is reported.</li></ul>
        <h3>Amino-acid amides (NH₃ exchange)</h3><p>Choose <b>Amino-acid amides (−NH₃)</b> to convert the selected amino acid's α-carboxylic acid to α-CONH₂. Every peptide bond consumes two monomers with loss of one NH₃, resulting in a C-terminally amidated chain. Gly₂–NH₂ and Gly₃–NH₂ are distinct from Gly₂/Gly₃ free acids. Mixed AA amide compositions support combinations of amidated α-amino acid monomers. Side-chain coupling and amidation/hydrolysis alternatives require separate identification.</p>
        <h3>Terminal initiators and end caps</h3><p>N-terminal acid initiator blocks such as pGlu form an additional H₂O-loss bond to an amino acid amide chain; a C-terminal free-amine building block attaches by NH₃ loss. Direct methyl-ester caps on an amide chain convert CONH₂ into COOMe (not merely +CH₂). Unmodified amino-acid series continue using H₂O loss. Formula-based targets support isotope predictions; mass-only custom modifiers do not.</p>
        <h3>CSV spectra</h3><p>Pre-aggregated CSV/text exports can be searched, but scan persistence is unavailable. The supplied Agilent-style UTF-16/tab-delimited headerless spectra are detected automatically.</p>
        <h3>Mouse wheel</h3><p>The mouse wheel changes only the <b>displayed intensity scale</b>. It does not change m/z limits or numerical intensities. Use box Zoom for an m/z region, Pan to move it, Auto Y to fit visible peaks, and Reset view for the full spectrum.</p>
        </body></html>"""

    def _refresh_amino_acid_widgets(self):
        library = amino_acid_library()
        for combo in (self.aa_combo, self.seq_aa_combo, self.aa_amide_combo):
            combo.blockSignals(True); combo.clear()
            for aa in library:
                combo.addItem(f"{aa.name} ({aa.three}, {aa.one or '—'})", aa)
            combo.blockSignals(False)
        for widget in (self.mix_list,self.mix_amide_list):
            widget.clear()
            for aa in library:
                item = QtWidgets.QListWidgetItem(f"{aa.name} ({aa.three})")
                item.setData(QtCore.Qt.ItemDataRole.UserRole,aa.three)
                item.setFlags(item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(QtCore.Qt.CheckState.Unchecked)
                widget.addItem(item)

    def _update_input_mode(self):
        idx = self.input_mode_combo.currentIndex(); self.input_stack.setCurrentIndex(max(0,idx))
        if hasattr(self,'terminal_summary_label'):self._update_terminal_summary()
        mixed = idx in (5, 7)
        self.nmin_spin.setToolTip("Composition length" if mixed else "Oligomer repeat number. Set n=1 to search the defined molecule/sequence itself.")
        self.nmax_spin.setToolTip(self.nmin_spin.toolTip())
        if idx == 0: self._update_manual_mass()
        elif idx == 1: self.molecule_summary.setText("Enter a formula and click Calculate from formula.")
        elif idx == 2: self._select_amino_acid()
        elif idx == 3: self.molecule_summary.setText("Build or type a sequence, then click Calculate sequence. Set n=1 to hunt the sequence itself.")
        elif idx == 4: self._show_molecule_summary(self.chemdraw_molecule)
        elif idx == 6: self._select_amino_acid_amide()
        elif idx == 7: self.molecule_summary.setText(
            "Select amino-acid amides. For every amide-exchange bond OligoHunter removes NH₃. "
            "The product has one final C-terminal –CONH₂ group.")
        else: self.molecule_summary.setText("Select two or more amino acids. OligoHunter will generate unique compositions across the length range below.")

    def _show_molecule_summary(self, mol):
        self.current_molecule = mol
        if mol is None:
            self.molecule_summary.setText("No molecule defined."); return
        avg = "—" if mol.average_mass is None else f"{mol.average_mass:.5f} g/mol"
        formula = mol.formula or "—"
        extra = ""
        if mol.metadata.get("fragment_count") and mol.metadata.get("fragment_count") != "1": extra = f"<br><b>Warning:</b> {mol.metadata['fragment_count']} disconnected fragments detected."
        self.molecule_summary.setText(f"<b>{mol.name}</b><br>Formula: {formula}<br>Monoisotopic exact mass: {mol.exact_mass:.6f} Da<br>Average molar mass: {avg}<br>Source: {mol.source}{extra}")

    def _update_manual_mass(self):
        if self.input_mode_combo.currentIndex() == 0:
            self._show_molecule_summary(molecule_from_mass(self.mass_spin.value(), name=self.manual_name.text().strip() or "Monomer"))

    def _apply_formula(self):
        try: self._show_molecule_summary(molecule_from_formula(self.formula_edit.text(), name=self.formula_edit.text().strip(), source="manual formula"))
        except Exception as exc: self._show_error(exc)

    def _select_amino_acid(self):
        aa = self.aa_combo.currentData()
        if aa is None: return
        try: self._show_molecule_summary(molecule_from_formula(aa.formula, name=aa.name, source=f"amino acid library ({aa.three})"))
        except Exception as exc: self._show_error(exc)

    def _select_amino_acid_amide(self):
        aa=self.aa_amide_combo.currentData()
        if aa is None:return
        try:self._show_molecule_summary(amide_molecule(aa))
        except Exception as exc:self._show_error(exc)

    def _add_custom_amino_acid(self):
        dlg = QtWidgets.QDialog(self); dlg.setWindowTitle("Add custom amino acid"); form = QtWidgets.QFormLayout(dlg)
        name=QtWidgets.QLineEdit(); three=QtWidgets.QLineEdit(); one=QtWidgets.QLineEdit(); formula=QtWidgets.QLineEdit()
        form.addRow("Name",name); form.addRow("Short code",three); form.addRow("One-letter code (optional)",one); form.addRow("Free amino-acid formula",formula)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok|QtWidgets.QDialogButtonBox.StandardButton.Cancel); buttons.accepted.connect(dlg.accept); buttons.rejected.connect(dlg.reject); form.addRow(buttons)
        if dlg.exec()!=QtWidgets.QDialog.DialogCode.Accepted: return
        try:
            mol=molecule_from_formula(formula.text()); aa=AminoAcid(name.text().strip(),three.text().strip(),one.text().strip(),mol.formula,custom=True)
            if not aa.name or not aa.three: raise ValueError("Name and short code are required")
            save_custom_amino_acid(aa); self._refresh_amino_acid_widgets(); self.statusBar().showMessage(f"Saved custom amino acid {aa.name}")
        except Exception as exc: self._show_error(exc)

    def _append_sequence_aa(self):
        aa = self.seq_aa_combo.currentData()
        if aa is None: return
        current=self.sequence_edit.text().strip(); self.sequence_edit.setText((current+"-" if current else "")+aa.three)

    def _apply_sequence(self):
        try: self._show_molecule_summary(sequence_molecule(self.sequence_edit.text()))
        except Exception as exc: self._show_error(exc)

    def _load_chemdraw(self):
        path,_=QtWidgets.QFileDialog.getOpenFileName(self,"Open ChemDraw structure","","ChemDraw (*.cdxml *.CDXML *.cdx *.CDX)")
        if not path: return
        try:
            mols=read_chemdraw(path)
            if len(mols)==1: chosen=mols[0]
            else:
                dlg=ChemDrawSelectionDialog(mols,self)
                if dlg.exec()!=QtWidgets.QDialog.DialogCode.Accepted: return
                chosen=dlg.selected_molecule()
            self.chemdraw_molecule=chosen; self.chemdraw_label.setText(f"{Path(path).name}: {chosen.name} — {chosen.formula}, exact {chosen.exact_mass:.6f} Da"); self._show_molecule_summary(chosen)
        except Exception as exc: self._show_error(exc)

    def _open_general_files(self):
        paths,_=QtWidgets.QFileDialog.getOpenFileNames(self,"Open general tabular data","","Tables (*.csv *.CSV *.tsv *.TSV *.txt *.TXT *.dpt *.DPT *.dat *.DAT *.xy *.XY *.wdf *.WDF);;All files (*)")
        if not paths:return
        if self._loading:return
        self._set_loading(True,"Loading tabular data in background…")
        worker=_FunctionWorker(load_tabular_files,paths);self._workers.append(worker)
        worker.signals.result.connect(self._populate_general_tables)
        worker.signals.error.connect(lambda tb:self._show_error(RuntimeError(tb)))
        worker.signals.finished.connect(lambda w=worker:self._load_worker_finished(w))
        self.thread_pool.start(worker)

    def _populate_general_tables(self,datasets):
        """Append newly loaded tables to the persistent General Plot workspace.

        Earlier releases replaced the workspace on every load.  Keeping a
        registry of every loaded dataset makes one-dialog multi-file loading,
        cross-file subtraction, and incremental additions behave consistently.
        """
        incoming=list(datasets)
        existing={str(Path(ds.source_path).resolve()) for ds in self.general_datasets}
        added=[]
        for ds in incoming:
            key=str(Path(ds.source_path).resolve())
            if key in existing:
                continue
            self.general_datasets.append(ds); existing.add(key); added.append(ds)

        old_sequence=self.sequence
        if old_sequence is not None:
            try:cleanup_sequence(old_sequence)
            except Exception:pass
        self.sequence=None;self.injection=None;self.channel=None;self.spectrum=None;self.chrom_trace=None;self.chrom_dataset=None
        self.data_mode="GENERAL";self.overlay_active=False;self._refresh_export_buttons();self.overlay_toggle_btn.blockSignals(True);self.overlay_toggle_btn.setChecked(False);self.overlay_toggle_btn.blockSignals(False)
        self.injection_list.blockSignals(True);self.injection_list.clear()
        for ds in self.general_datasets:self.injection_list.addItem(f"{ds.name}   [general table]")
        self.injection_list.blockSignals(False)
        self.signal_view_combo.blockSignals(True);self.signal_view_combo.clear();self.signal_view_combo.addItem("General Plot","GENERAL");self.signal_view_combo.setCurrentIndex(0);self.signal_view_combo.blockSignals(False)
        self.ms_controls.setVisible(False);self.hplc_controls.setVisible(False);self.oligo_box.setVisible(False);self.export_results_btn.setVisible(False);self.general_controls.setVisible(True)
        self.general_dataset_combo.blockSignals(True);self.general_dataset_combo.clear()
        for ds in self.general_datasets:self.general_dataset_combo.addItem(ds.name,ds)
        self.general_dataset_combo.blockSignals(False)

        # Auto-create traces for every newly loaded unambiguous two-column file,
        # not only whichever dataset happens to be first in the combo box.
        for ds in added:
            nums=ds.numeric_columns
            if len(nums)==2:
                self._general_add_trace(ds,nums[0],nums[1],draw=False)

        if self.general_datasets:
            target=self.general_datasets.index(added[0]) if added else max(0,self.general_dataset_combo.currentIndex())
            self.general_dataset_combo.setCurrentIndex(target);self._general_dataset_changed(target)
            self.injection_list.setCurrentRow(target)
        self._refresh_general_trace_list();self._draw_general(reset_view=True)
        self.tabs.setCurrentWidget(self.metadata_text)
        if added:self.statusBar().showMessage(f"Added {len(added)} table(s); workspace now contains {len(self.general_datasets)} dataset(s) and {len(self.general_traces)} trace(s)")
        else:self.statusBar().showMessage("Those table(s) are already loaded in the General Plot workspace")
        if added:self._mark_session_dirty()

    def _general_add_trace(self,ds,xcol,ycol,*,draw=True):
        x=pd.to_numeric(ds.frame[xcol],errors="coerce").to_numpy(float);y=pd.to_numeric(ds.frame[ycol],errors="coerce").to_numpy(float);mask=np.isfinite(x)
        if np.count_nonzero(np.isfinite(y[mask]))<2:return None
        wanted=f"{ds.name} — {ycol}"
        source=str(Path(ds.source_path).resolve())
        if any(tr.name==wanted and str(Path(tr.source).resolve())==source for tr in self.general_traces if tr.source):return None
        first=not self.general_traces
        tr=GeneralTrace(name=wanted,x=x[mask],y=y[mask],x_label=xcol,y_label=ycol,source=source,color=self._general_next_color(),line_width=self.plot_settings.line_width,line_style=self.plot_settings.line_style,opacity=self.plot_settings.opacity)
        self.general_traces.append(tr)
        if first:
            self._assign_source_plot_title(Path(ds.source_path).stem);self.plot_settings.xlabel=str(xcol);self.plot_settings.ylabel=str(ycol)
        if draw:
            self._refresh_general_trace_list();self._draw_general(reset_view=True)
        return tr

    def _general_dataset_changed(self,index):
        if index<0 or index>=len(self.general_datasets):return
        ds=self.general_datasets[index]; nums=ds.numeric_columns
        self.general_x_combo.blockSignals(True);self.general_x_combo.clear();self.general_x_combo.addItems(nums)
        if nums:self.general_x_combo.setCurrentIndex(0)
        self.general_x_combo.blockSignals(False)
        self._general_refresh_y_choices(auto_add_simple=True)
        self.metadata_text.setPlainText(f"General table: {ds.name}\nSource: {ds.source_path}\nEncoding: {ds.encoding}\nDelimiter: {repr(ds.delimiter)}\nRows: {len(ds.frame)}\nColumns: {', '.join(map(str,ds.frame.columns))}")

    def _general_refresh_y_choices(self, auto_add_simple=False):
        """Refresh available Y columns for the active X column.

        Headerless two-column traces are extremely common (.DPT, exported XY,
        simple instrument text files).  In that case the user's intent is
        unambiguous enough to create the trace immediately.  Wider tables
        remain explicit so opening a large table does not create dozens of
        accidental traces.
        """
        idx=self.general_dataset_combo.currentIndex()
        if idx<0 or idx>=len(self.general_datasets):return
        ds=self.general_datasets[idx];xcol=self.general_x_combo.currentText();ys=[c for c in ds.numeric_columns if c!=xcol]
        self.general_y_list.blockSignals(True);self.general_y_list.clear()
        for col in ys:
            item=QtWidgets.QListWidgetItem(col);item.setFlags(item.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);item.setCheckState(QtCore.Qt.CheckState.Unchecked);self.general_y_list.addItem(item)
        self.general_y_list.blockSignals(False)
        if auto_add_simple and len(ds.numeric_columns)==2 and len(ys)==1:
            if self._general_add_trace(ds,xcol,ys[0],draw=False) is not None:
                self._refresh_general_trace_list();self._draw_general(reset_view=True)

    def _general_columns_changed(self,*_args):
        # Existing traces remain, but Y choices follow the newly selected X.
        self._general_refresh_y_choices(auto_add_simple=False)

    def _general_next_color(self):
        return self._general_colors[len(self.general_traces)%len(self._general_colors)]

    def _general_add_checked_y(self):
        idx=self.general_dataset_combo.currentIndex()
        if idx<0 or idx>=len(self.general_datasets):return
        ds=self.general_datasets[idx];xcol=self.general_x_combo.currentText()
        if not xcol:return
        added=0
        for i in range(self.general_y_list.count()):
            item=self.general_y_list.item(i)
            if item.checkState()!=QtCore.Qt.CheckState.Checked:continue
            if self._general_add_trace(ds,xcol,item.text(),draw=False) is not None:added+=1
        self._refresh_general_trace_list();self._draw_general(reset_view=True)
        self.statusBar().showMessage(f"Added {added} general plot trace(s)")

    def _refresh_general_trace_list(self):
        self.general_trace_list.blockSignals(True);self.general_trace_list.clear()
        for n,tr in enumerate(self.general_traces):
            item=QtWidgets.QListWidgetItem(("[derived] " if tr.derived else "")+tr.name+("  [± " + tr.error_origin.split(" (")[0] + "]" if tr.error_display!="None" else ""));item.setFlags(item.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);item.setCheckState(QtCore.Qt.CheckState.Checked if tr.visible else QtCore.Qt.CheckState.Unchecked);item.setData(QtCore.Qt.ItemDataRole.UserRole,n);item.setForeground(QtGui.QColor(tr.color));self.general_trace_list.addItem(item)
        self.general_trace_list.blockSignals(False);self.general_reference_combo.blockSignals(True);self.general_reference_combo.clear()
        for n,tr in enumerate(self.general_traces):self.general_reference_combo.addItem(tr.name,n)
        self.general_reference_combo.blockSignals(False)

    def _general_trace_item_changed(self,item):
        n=item.data(QtCore.Qt.ItemDataRole.UserRole)
        if isinstance(n,int) and 0<=n<len(self.general_traces):self.general_traces[n].visible=item.checkState()==QtCore.Qt.CheckState.Checked;self._draw_general(reset_view=False)

    def _selected_general_indices(self):
        return sorted({i.data(QtCore.Qt.ItemDataRole.UserRole) for i in self.general_trace_list.selectedItems() if isinstance(i.data(QtCore.Qt.ItemDataRole.UserRole),int)})

    def _general_subtract(self):
        selected=self._selected_general_indices();refidx=self.general_reference_combo.currentData()
        if not selected or not isinstance(refidx,int):return
        reference=self.general_traces[refidx];created=[]
        for i in selected:
            if i==refidx:continue
            try:created.append(subtract_trace(self.general_traces[i],reference))
            except Exception as exc:self._show_error(exc);return
        for tr in created:tr.color=self._general_next_color();self.general_traces.append(tr)
        self._refresh_general_trace_list();self._draw_general(reset_view=True)

    def _general_smooth(self):
        selected=self._selected_general_indices()
        if not selected:return
        created=[]
        try:
            for i in selected:
                tr=smooth_trace(self.general_traces[i],self.general_smooth_combo.currentText(),window=self.general_smooth_window.value(),polyorder=self.general_smooth_poly.value());tr.color=self._general_next_color();created.append(tr)
        except Exception as exc:self._show_error(exc);return
        self.general_traces.extend(created);self._refresh_general_trace_list();self._draw_general(reset_view=True)

    def _general_correct_baseline(self):
        selected = self._selected_general_indices()
        if not selected:
            QtWidgets.QMessageBox.information(self,"Select a trace","Select one or more traces in the General Plot trace list first.")
            return
        created=[]
        try:
            for i in selected:
                base, corrected = correct_baseline(
                    self.general_traces[i], method=self.general_baseline_method.currentText(),
                    lam=10 ** self.general_baseline_loglam.value(),
                    asymmetry=self.general_baseline_p.value(),
                    window=self.general_baseline_window.value())
                created.extend((base,corrected))
        except Exception as exc:
            self._show_error(exc); return
        # Only the corrected spectra remain visible by default. All originals
        # and baselines remain in the trace registry and can be checked again.
        for i in selected:self.general_traces[i].visible=False
        self.general_traces.extend(created)
        self._refresh_general_trace_list();self._draw_general(reset_view=True)
        self.statusBar().showMessage(f"Baseline-corrected {len(selected)} trace(s). Raw traces and fitted baselines are retained; check them to compare.")

    def _open_composition_dialog(self):
        """Create figure from already-loaded tables; persist builder choices in .hplcms."""
        if not self.general_datasets:
            QtWidgets.QMessageBox.information(
                self, "Composition plots", "First load a wide-format Cycle + species CSV/TSV using General Plot: CSV / TXT / WDF…")
            return
        from lcms_toolkit.gui.composition_dialog import CompositionDialog
        dialog = CompositionDialog(self.general_datasets, self._composition_state, parent=self)
        dialog.exec()
        new_state = dialog.settings()
        if new_state != self._composition_state:
            self._composition_state = new_state
            self._mark_session_dirty()

    def _general_export_trace_csv(self):
        selected=self._selected_general_indices()
        if len(selected)!=1:
            QtWidgets.QMessageBox.information(self,"Select one trace","Select exactly one trace in the General Plot trace list to export its numerical values.")
            return
        tr=self.general_traces[selected[0]]
        default=self._export_default_file(tr.name, ".csv")
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,"Export numeric trace CSV",default,"CSV (*.csv)")
        if not path:return
        try:
            import json
            values={tr.x_label or "X":tr.x,tr.y_label or "Y":tr.y}
            for attr in ("y_error_low","y_error_high","x_error_low","x_error_high"):
                if getattr(tr,attr) is not None:values[attr]=getattr(tr,attr)
            pd.DataFrame(values).to_csv(path,index=False)
            metadata={"trace":tr.name,"source":tr.source,"x_label":tr.x_label,
                      "y_label":tr.y_label,"derived":tr.derived,
                      "processing":list(tr.processing),"points":len(tr.x),"error_display":tr.error_display,"error_origin":tr.error_origin}
            Path(path).with_suffix('.metadata.json').write_text(
                json.dumps(metadata,indent=2,ensure_ascii=False),encoding='utf-8')
            self._remember_export_directory(path)
            self.statusBar().showMessage(f"Exported {len(tr.x)} numeric points and processing metadata to {path}")
        except Exception as exc:self._show_error(exc)

    def _general_remove_selected(self):
        for i in reversed(self._selected_general_indices()):self.general_traces.pop(i)
        self._refresh_general_trace_list();self._draw_general(reset_view=True)

    def _general_clear_workspace(self):
        if not self.general_datasets and not self.general_traces:return
        answer=QtWidgets.QMessageBox.question(self,"Clear General Plot workspace","Remove all loaded General Plot datasets and derived traces from this session?")
        if answer!=QtWidgets.QMessageBox.StandardButton.Yes:return
        self.general_datasets.clear();self.general_traces.clear();self.general_dataset_combo.clear();self.general_x_combo.clear();self.general_y_list.clear();self.injection_list.clear();self._refresh_general_trace_list();self.plot.clear();self.hplc_graphics.clear();self.statusBar().showMessage("General Plot workspace cleared")

    def _general_edit_selected_trace(self):
        selected = self._selected_general_indices()
        if not selected:
            return
        tr = self.general_traces[selected[0]]
        ps = self.plot_settings
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle("General trace appearance")
        f = QtWidgets.QFormLayout(dlg)
        label = QtWidgets.QLineEdit(tr.name)
        width = ScrollSafeDoubleSpinBox(); width.setRange(.1, 12); width.setValue(tr.line_width)
        style = ScrollSafeComboBox(); style.addItems(["Solid", "Dash", "Dot", "Dash-dot"]); style.setCurrentText(tr.line_style)
        opacity = ScrollSafeDoubleSpinBox(); opacity.setRange(0, 1); opacity.setSingleStep(.05); opacity.setValue(tr.opacity)
        offset = ScrollSafeDoubleSpinBox(); offset.setRange(-1e12, 1e12); offset.setDecimals(4); offset.setValue(tr.vertical_offset)
        color = QtWidgets.QPushButton(tr.color)
        chosen = {"v": tr.color}
        auto_color = QtWidgets.QCheckBox("Use publication-style color cycle"); auto_color.setChecked(tr.auto_color)
        def pick_color():
            c = QtWidgets.QColorDialog.getColor(QtGui.QColor(chosen["v"]), dlg)
            if c.isValid():
                chosen["v"] = c.name(); color.setText(c.name()); auto_color.setChecked(False)
        color.clicked.connect(pick_color)
        f.addRow("Label", label); f.addRow("Manual color", color); f.addRow(auto_color)
        f.addRow("Line width", width); f.addRow("Line style", style); f.addRow("Opacity", opacity); f.addRow("Vertical offset", offset)

        override = QtWidgets.QCheckBox("Override global point / marker settings for this trace")
        override.setChecked(tr.marker_shape is not None or tr.trace_mode is not None)
        mode = ScrollSafeComboBox(); mode.addItems(["Points only", "Lines + points", "Lines only"])
        mode.setCurrentText(tr.trace_mode or ps.general_trace_mode)
        shape = ScrollSafeComboBox(); shape.addItems(list(MARKERS))
        shape.setCurrentText(tr.marker_shape or ps.general_marker_shape)
        size = ScrollSafeDoubleSpinBox(); size.setRange(1, 40); size.setDecimals(1); size.setValue(tr.marker_size if tr.marker_size is not None else ps.general_marker_size)
        filled = QtWidgets.QCheckBox("Filled symbols"); filled.setChecked(tr.marker_filled if tr.marker_filled is not None else ps.general_marker_filled)
        edge_width = ScrollSafeDoubleSpinBox(); edge_width.setRange(0, 8); edge_width.setSingleStep(.2); edge_width.setValue(tr.marker_edge_width if tr.marker_edge_width is not None else ps.general_marker_edge_width)
        edge_color = QtWidgets.QPushButton(tr.marker_edge_color or "Match trace color")
        edge_choice = {"v": tr.marker_edge_color}
        def pick_edge():
            c = QtWidgets.QColorDialog.getColor(QtGui.QColor(edge_choice["v"] or chosen["v"]), dlg)
            if c.isValid():
                edge_choice["v"] = c.name(); edge_color.setText(c.name())
        def reset_edge():
            edge_choice["v"] = None; edge_color.setText("Match trace color")
        edge_color.clicked.connect(pick_edge)
        reset_edge_btn = QtWidgets.QPushButton("Auto")
        reset_edge_btn.clicked.connect(reset_edge)
        edge_row = QtWidgets.QHBoxLayout(); edge_row.addWidget(edge_color); edge_row.addWidget(reset_edge_btn)
        f.addRow(override); f.addRow("Display", mode); f.addRow("Symbol", shape)
        f.addRow("Point size", size); f.addRow(filled); f.addRow("Marker edge width", edge_width); f.addRow("Marker edge color", edge_row)
        for widget in (mode, shape, size, filled, edge_width, edge_color, reset_edge_btn):
            widget.setEnabled(override.isChecked()); override.toggled.connect(widget.setEnabled)
        buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(dlg.accept); buttons.rejected.connect(dlg.reject); f.addRow(buttons)
        if dlg.exec() == QtWidgets.QDialog.DialogCode.Accepted:
            tr.name = label.text().strip() or tr.name
            tr.color = chosen["v"]; tr.auto_color = auto_color.isChecked()
            tr.line_width = width.value(); tr.line_style = style.currentText()
            tr.opacity = opacity.value(); tr.vertical_offset = offset.value()
            tr.trace_mode = mode.currentText() if override.isChecked() else None
            tr.marker_shape = shape.currentText() if override.isChecked() else None
            tr.marker_size = size.value() if override.isChecked() else None
            tr.marker_filled = filled.isChecked() if override.isChecked() else None
            tr.marker_edge_color = edge_choice["v"] if override.isChecked() else None
            tr.marker_edge_width = edge_width.value() if override.isChecked() else None
            self._refresh_general_trace_list(); self._draw_general(reset_view=False)

    def _general_configure_errors(self):
        """Assign actual uncertainty columns, assumed bounds, or replicate estimates."""
        selected=self._selected_general_indices()
        if not selected:
            QtWidgets.QMessageBox.information(self,"Select traces","Select one trace for error columns / fixed errors, or multiple independent replicate traces.")
            return
        tr=self.general_traces[selected[0]]
        dataset=next((d for d in self.general_datasets if str(d.source_path)==tr.source),None)
        dlg=QtWidgets.QDialog(self);dlg.setWindowTitle("Configure uncertainty for selected trace(s)")
        dlg.resize(430,380); form=QtWidgets.QFormLayout(dlg)
        method=ScrollSafeComboBox();method.addItems(["Y column(s)","Fixed absolute", "Percentage of |Y|", "Replicate statistics", "Remove error bars"])
        visual=ScrollSafeComboBox();visual.addItems(["Bars","Band"])
        if tr.error_display in {"Bars","Band"}:visual.setCurrentText(tr.error_display)
        err_val=ScrollSafeDoubleSpinBox();err_val.setRange(0,1e12);err_val.setDecimals(5);err_val.setValue(5);err_val.setSuffix(" units or %")
        stats=ScrollSafeComboBox();stats.addItems(["SD","SEM","95% CI","Range"])
        columns=dataset.numeric_columns if dataset is not None else []
        low=ScrollSafeComboBox();low.addItems(["— select —"]+columns)
        high=ScrollSafeComboBox();high.addItems(["Same as lower"]+columns)
        xlow=ScrollSafeComboBox();xlow.addItems(["No X error"]+columns)
        xhigh=ScrollSafeComboBox();xhigh.addItems(["Same as X lower"]+columns)
        note=QtWidgets.QLabel("Replicates must be independent measurements at matching X values, not successive reaction timepoints.")
        note.setWordWrap(True)
        form.addRow("Source",method);form.addRow("Plot as",visual)
        form.addRow("Fixed or percent value",err_val)
        form.addRow("Y error (lower / ±)",low);form.addRow("Y upper error",high)
        form.addRow("X error (lower / ±)",xlow);form.addRow("X upper error",xhigh)
        form.addRow("Replicate statistic",stats);form.addRow(note)
        def update(*_args):
            label=method.currentText()
            for widget in (low,high,xlow,xhigh):widget.setEnabled(label=="Y column(s)" and dataset is not None)
            err_val.setEnabled(label in {"Fixed absolute","Percentage of |Y|"})
            stats.setEnabled(label=="Replicate statistics")
            visual.setEnabled(label!="Remove error bars")
        method.currentTextChanged.connect(update);update()
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(dlg.accept);buttons.rejected.connect(dlg.reject);form.addRow(buttons)
        if dlg.exec()!=QtWidgets.QDialog.DialogCode.Accepted:return
        kind=method.currentText()
        try:
            if kind=="Replicate statistics":
                if len(selected)<2:raise ValueError("Select at least two independent replicate traces before computing uncertainty")
                output=from_replicates([self.general_traces[i] for i in selected],statistic=stats.currentText(),display=visual.currentText())
                output.color=self._general_next_color();self.general_traces.append(output)
            elif kind=="Remove error bars":
                from dataclasses import replace
                self.general_traces[selected[0]]=replace(tr,y_error_low=None,y_error_high=None,x_error_low=None,x_error_high=None,error_display="None",error_origin="")
            elif kind in {"Fixed absolute","Percentage of |Y|"}:
                self.general_traces[selected[0]]=constant_errors(tr,err_val.value(),kind="Percent" if kind.startswith("Percentage") else "Absolute",display=visual.currentText())
            else:
                if dataset is None:raise ValueError("Original table is not loaded. Use fixed error or choose replicate traces.")
                frame=dataset.frame
                if tr.x_label not in frame.columns:raise ValueError("Cannot align uncertainty columns to the trace's original X column")
                x0=pd.to_numeric(frame[tr.x_label],errors="coerce").to_numpy(float)
                mask=np.isfinite(x0)
                if not np.array_equal(x0[mask],tr.x,equal_nan=True):
                    raise ValueError("Trace X coordinates differ from the table. Supply a matching table or use fixed/replicate uncertainty.")
                def getval(combo,empty):
                    if combo.currentIndex()==0:return None
                    if combo.currentText() not in frame:raise ValueError("Invalid error column")
                    return pd.to_numeric(frame[combo.currentText()],errors="coerce").to_numpy(float)[mask]
                ylo=getval(low,"— select —")
                yhi=getval(high,"Same as lower") if high.currentIndex()>0 else ylo
                xlo=getval(xlow,"No X error")
                xhi=getval(xhigh,"Same as X lower") if xhigh.currentIndex()>0 else xlo
                if ylo is None and xlo is None:raise ValueError("Choose at least one numerical uncertainty column")
                columns_info=f"Y={low.currentText()},upper={high.currentText()},X={xlow.currentText()},upper={xhigh.currentText()}"
                self.general_traces[selected[0]]=with_errors(tr,y_low=ylo,y_high=yhi,x_low=xlo,x_high=xhi,
                          display=visual.currentText() if ylo is not None else "Bars",origin=f"Measured error columns ({columns_info})")
            self._refresh_general_trace_list();self._draw_general(reset_view=False)
            self.statusBar().showMessage("Uncertainty updated. Raw measurements and original traces were not modified.",12000)
        except Exception as exc:self._show_error(exc)

    def _prepared_general_traces(self):
        visible=[tr for tr in self.general_traces if tr.visible];mode=self.general_normalize_combo.currentText();gap=self.general_global_offset.value();out=[]
        for n,tr in enumerate(visible):
            y=normalize_trace(tr.y,mode,x=tr.x)+tr.vertical_offset+n*gap
            out.append((tr,y))
        return out

    def _general_theme(self):
        """Read the selected Matplotlib/SciencePlots style for the Qt preview.

        Plot visuals remain pyqtgraph-native for performance. Matplotlib is used
        for file exports; we map its palette/typography to the live preview.
        """
        ps = self.plot_settings
        theme = {"background": ps.background_color, "foreground": "#111111",
                 "grid_color": "#888888", "grid_alpha": .25, "line_scale": 1.0,
                 "palette": [], "style_found": True}
        if ps.science_style == "Toolkit default":
            return theme
        try:
            import matplotlib as mpl
            import scienceplots  # noqa: F401 – registers the named styles
            with mpl.style.context(scienceplot_styles(ps.science_style, ps.use_no_latex)):
                rc = mpl.rcParams
                def col(v, fallback):
                    try:
                        from matplotlib.colors import to_hex
                        return to_hex(v)
                    except Exception:
                        return fallback
                theme.update(background=col(rc["axes.facecolor"], ps.background_color),
                             foreground=col(rc["text.color"], "#111111"),
                             grid_color=col(rc["grid.color"], "#888888"),
                             grid_alpha=float(rc["grid.alpha"]),
                             line_scale=max(.1,float(rc["lines.linewidth"])/1.2),
                             palette=list(rc["axes.prop_cycle"].by_key().get("color",[])))
                if ps.background_color.lower() not in ("#ffffff","white"):
                    theme["background"] = ps.background_color
        except Exception:
            # Do not crash or silently claim full SciencePlots support.
            theme["style_found"] = False
        return theme

    def _general_appearance(self, plot, xlabel, ylabel, title, theme):
        ps = self.plot_settings
        fg = theme["foreground"]
        plot.setTitle(title, color=fg, size=f"{ps.title_font_size}pt")
        plot.setLabel("bottom", xlabel, color=fg, **{"font-size": f"{ps.font_size}pt"})
        plot.setLabel("left", ylabel, color=fg, **{"font-size": f"{ps.font_size}pt"})
        plot.showGrid(x=ps.show_grid, y=ps.show_grid, alpha=theme["grid_alpha"])
        try:
            plot.setBackground(theme["background"])
        except (AttributeError, TypeError):
            try:plot.getViewBox().setBackgroundColor(theme["background"])
            except (AttributeError, TypeError):pass
        for orientation in ("left", "bottom", "top", "right"):
            axis=plot.getAxis(orientation)
            axis.setTextPen(pg.mkPen(fg))
            axis.setPen(pg.mkPen(fg, width=ps.spine_width))
            font=QtGui.QFont(); font.setPointSize(ps.tick_font_size); axis.setTickFont(font)
            if hasattr(axis, "set_tick_policy"):
                axis.set_tick_policy(ps.x_tick_mode if orientation in ("bottom","top") else ps.y_tick_mode,
                                     ps.x_tick_step if orientation in ("bottom","top") else ps.y_tick_step)
        for direction, shown in (("top",ps.show_top_spine),("right",ps.show_right_spine),
                                 ("left",ps.show_left_spine),("bottom",ps.show_bottom_spine)):
            plot.showAxis(direction,shown)

    def _general_display_color(self, tr, theme):
        if self.plot_settings.science_style!="Toolkit default" and tr.auto_color and theme["palette"]:
            index=next((i for i,v in enumerate(self.general_traces) if v is tr),0)
            return theme["palette"][index%len(theme["palette"])]
        return tr.color

    def _general_plot_curve(self, plot, x, y, tr, theme):
        ps = self.plot_settings
        color = self._general_display_color(tr, theme)
        marker = resolve_marker(ps, tr, color)
        # The raw measurements are unchanged; decimation is preview-only.
        xdisp, ydisp = minmax_decimate(x, y, max_points=16000 if marker.points else 20000)
        pen = (pg.mkPen(color, width=tr.line_width * theme["line_scale"],
                        style=self._qt_line_style(tr.line_style)) if marker.lines else None)
        item = plot.plot(
            xdisp, ydisp, pen=pen,
            symbol=MARKERS[marker.shape][0] if marker.points else None,
            symbolSize=marker.size,
            symbolPen=pg.mkPen(marker.edge_color, width=marker.edge_width),
            symbolBrush=pg.mkBrush(color) if marker.filled else pg.mkBrush(None),
            name=tr.name,
        )
        item.setOpacity(tr.opacity)
        if tr.error_display != "None":
            try:
                self._general_draw_errors(plot, x, y, tr, color)
            except Exception as exc:
                self.statusBar().showMessage(f"Uncertainty rendering skipped: {exc}",10000)
        return item

    def _general_draw_errors(self, plot, x, y, tr, color):
        err=present_errors(tr,self.general_normalize_combo.currentText())
        if err['x_low'] is None and err['y_low'] is None:return
        # Keep the Qt viewport responsive on dense spectra; publication export
        # and all underlying arrays retain every point.
        stride=max(1,int(np.ceil(len(x)/3500)))
        select=np.arange(0,len(x),stride)
        select=select[np.isfinite(x[select])&np.isfinite(y[select])]
        for key in ('x_low','x_high','y_low','y_high'):
            if err[key] is not None:select=select[np.isfinite(err[key][select])]
        if not len(select):return
        xs=x[select];ys=y[select]
        if tr.error_display=="Band" and err['y_low'] is not None:
            lower=pg.PlotCurveItem(xs,ys-err['y_low'][select],pen=None)
            upper=pg.PlotCurveItem(xs,ys+err['y_high'][select],pen=None)
            plot.addItem(lower);plot.addItem(upper)
            fill=pg.FillBetweenItem(lower,upper,brush=pg.mkBrush(QtGui.QColor(color)))
            fill.setOpacity(.18);fill.setZValue(-10);plot.addItem(fill)
        top=err['y_high'][select] if err['y_high'] is not None and tr.error_display!='Band' else None
        bottom=err['y_low'][select] if err['y_low'] is not None and tr.error_display!='Band' else None
        left=err['x_low'][select] if err['x_low'] is not None else None
        right=err['x_high'][select] if err['x_high'] is not None else None
        if any(v is not None for v in (top,bottom,left,right)):
            kw={k:v for k,v in dict(top=top,bottom=bottom,left=left,right=right).items() if v is not None}
            bars=pg.ErrorBarItem(x=xs,y=ys,beam=0.0,pen=pg.mkPen(color,width=1),**kw)
            bars.setOpacity(.75);bars.setZValue(-1);plot.addItem(bars)

    def _general_apply_limits(self, plot, reset_view):
        ps=self.plot_settings
        if reset_view:
            self._reset_plot_view()
        if ps.x_limits is not None:
            plot.getViewBox().setXRange(*ps.x_limits, padding=0.0)
        if ps.y_limits is not None:
            plot.getViewBox().setYRange(*ps.y_limits, padding=0.0)

    def _draw_general(self,*_args,reset_view=False):
        if self.data_mode!="GENERAL":return
        self.overlay_active=False
        self.view_box.xy_wheel_zoom=True
        traces=self._prepared_general_traces()
        if not traces:
            self.plot.clear();self.hplc_graphics.clear();self._general_plots=[];self._general_plot_meta=[];return
        theme=self._general_theme();ps=self.plot_settings
        separate=self.general_display_combo.currentText().startswith("Separate") and len(traces)>1
        if separate:
            prior=[p.getViewBox().viewRange() for p in self._general_plots] if not reset_view else []
            self.plot_stack.setCurrentWidget(self.hplc_graphics)
            self.hplc_graphics.clear();self._general_plots=[];self._general_plot_meta=[]
            _set_graphics_widget_background(self.hplc_graphics,theme["background"])
            first=None
            for n,(tr,y) in enumerate(traces):
                vb=IntensityScaleViewBox();vb.xy_wheel_zoom=True
                vb.reset_callback=self._reset_plot_view
                vb.setMouseMode(pg.ViewBox.RectMode if self.zoom_btn.isChecked() else pg.ViewBox.PanMode)
                plot=self.hplc_graphics.addPlot(row=n,col=0,viewBox=vb,
                    axisItems={"bottom":ControlledAxisItem("bottom"),"left":ControlledAxisItem("left")})
                if first is None:first=plot
                else:plot.setXLink(first)
                self._general_plot_curve(plot,tr.x,y,tr,theme)
                self._general_appearance(plot,ps.xlabel or tr.x_label if n==len(traces)-1 else "",
                                         ps.ylabel or tr.y_label,tr.name,theme)
                if n!=len(traces)-1:
                    try:plot.getAxis("bottom").setStyle(showValues=False)
                    except Exception:pass
                self._general_plots.append(plot);self._general_plot_meta.append(tr)
                if n<len(prior):
                    plot.getViewBox().setRange(xRange=prior[n][0],yRange=prior[n][1],padding=0.0,disableAutoRange=True)
            if reset_view or not prior:self._reset_plot_view()
            # Honor explicit limits after automatically fitting or restoring.
            if ps.x_limits is not None:
                first.getViewBox().setXRange(*ps.x_limits,padding=0.0)
            if ps.y_limits is not None:
                for plot in self._general_plots:plot.getViewBox().setYRange(*ps.y_limits,padding=0.0)
        else:
            # Never leave stale stacked axes behind after switching to an overlay
            # or hiding all but one trace; reset/Auto Y must use the visible plot.
            self._general_plots=[];self._general_plot_meta=[]
            self.plot_stack.setCurrentWidget(self.plot)
            previous=self.view_box.viewRange() if not reset_view else None
            self.plot.clear();self._clear_plot_legend()
            legend=self.plot.addLegend(offset=(10,10));self._plot_legend=legend
            for tr,y in traces:self._general_plot_curve(self.plot,tr.x,y,tr,theme)
            legend.setVisible(ps.legend_visible)
            self._general_appearance(self.plot,self.plot_settings.xlabel or traces[0][0].x_label,
                                     self.plot_settings.ylabel or traces[0][0].y_label,
                                     ps.title or "General plot",theme)
            if reset_view:self._reset_plot_view()
            elif previous:self.view_box.setRange(xRange=previous[0],yRange=previous[1],padding=0.0,disableAutoRange=True)
            if ps.x_limits is not None:self.view_box.setXRange(*ps.x_limits,padding=0.0)
            if ps.y_limits is not None:self.view_box.setYRange(*ps.y_limits,padding=0.0)
        if ps.science_style!="Toolkit default" and not theme["style_found"]:
            self.statusBar().showMessage("SciencePlots NOT LOADED: preview is fallback; activate environment and run python -m pip install SciencePlots",15000)

    def closeEvent(self,event):
        # A background worker can still emit a queued callback referencing
        # this window. Deleting Qt objects while it runs can terminate the
        # entire Spyder kernel, not merely close a Python window.
        if self._session_save_worker is not None:
            self._pending_close_after_save=True
            self.statusBar().showMessage("Finishing the session save before closing the window.",12000)
            event.ignore();return
        if self._loading or self._workers:
            self.statusBar().showMessage("A data import is still active; close after the import completes.", 12000)
            event.ignore();return
        if self._session_dirty and (self.sequence is not None or self.general_traces or self.general_datasets):
            choice=QtWidgets.QMessageBox.question(self,"Unsaved analysis progress",
                "Save your current analysis session before closing?",
                QtWidgets.QMessageBox.StandardButton.Save | QtWidgets.QMessageBox.StandardButton.Discard | QtWidgets.QMessageBox.StandardButton.Cancel,
                QtWidgets.QMessageBox.StandardButton.Save)
            if choice==QtWidgets.QMessageBox.StandardButton.Cancel:
                event.ignore();return
            if choice==QtWidgets.QMessageBox.StandardButton.Save:
                if not self._save_session():event.ignore();return
                if self._session_save_worker is not None:
                    self._pending_close_after_save=True
                    event.ignore();return
        self._autosave_timer.stop()
        self._auto_peak_timer.stop()
        if self.sequence: cleanup_sequence(self.sequence)
        if self._session_temporary:self._session_temporary.cleanup();self._session_temporary=None
        super().closeEvent(event)

    def _mark_session_dirty(self, *_args):
        if self._session_restoring:return
        self._session_revision += 1
        self._session_dirty = True
        self._session_update_title()

    def _session_update_title(self):
        suffix=f" — {self._session_path.name}" if self._session_path else " — unsaved session"
        self.setWindowTitle("HPLC / LC-MS Toolkit v6.3.0"+suffix+(" *" if self._session_dirty else ""))

    def _session_ui_state(self):
        ranges = None
        try:ranges=self.view_box.viewRange()
        except Exception:pass
        general_ranges=[]
        for plot in self._general_plots:
            try:general_ranges.append(plot.getViewBox().viewRange())
            except Exception:pass
        return dict(data_mode=self.data_mode,selected_injection=self.injection_list.currentRow(),
             signal_view=self.signal_view_combo.currentData(),polarity=self.polarity_combo.currentText(),
             aggregate=self.aggregate_combo.currentText(),full_run=self.full_run_check.isChecked(),
             start=self.time_start_spin.value(),end=self.time_end_spin.value(),
             rt_region=self._rt_region,plot_range=ranges,general_ranges=general_ranges,
             general_dataset=self.general_dataset_combo.currentIndex(),
             general_display=self.general_display_combo.currentText(),
             general_normalize=self.general_normalize_combo.currentText(),
             general_offset=self.general_global_offset.value(),
             composition_state=self._composition_state,
             hplc_detector=self.hplc_detector_combo.currentData(),
             hplc_display=self.hplc_display_combo.currentText(),
             hplc_active_channel=self.hplc_channel_combo.currentData(),
             hplc_visible=[[self.hplc_trace_list.item(i).data(QtCore.Qt.ItemDataRole.UserRole)[0],
                            self.hplc_trace_list.item(i).data(QtCore.Qt.ItemDataRole.UserRole)[1]]
                            for i in range(self.hplc_trace_list.count())
                            if self.hplc_trace_list.item(i).checkState()==QtCore.Qt.CheckState.Checked
                            and self.hplc_trace_list.item(i).data(QtCore.Qt.ItemDataRole.UserRole)],
             overlay_active=self.overlay_active,
             overlay_norm=self.overlay_norm_combo.currentText(),
             overlay_offset=self.overlay_offset_spin.value(),
             visible_result_columns=sorted(self._visible_result_columns),
             active_tab=self.tabs.currentIndex(),
             ms_annotation_subtab=self.ms_annotation_sections.currentIndex(),
             lower_panel_visible=self.lower_panel_btn.isChecked(),
             ms_marker_default=self.ms_marker_style_combo.currentData(),
             input_mode=self.input_mode_combo.currentText(),
             amide_aa_selection=self.aa_amide_combo.currentText(),
             mixed_amide_codes=[self.mix_amide_list.item(i).data(QtCore.Qt.ItemDataRole.UserRole)
                 for i in range(self.mix_amide_list.count())
                 if self.mix_amide_list.item(i).checkState()==QtCore.Qt.CheckState.Checked],
             terminal_config=self._terminal_config,
             oligo_sequence=self.sequence_edit.text(),
             manual_name=self.manual_name.text(),manual_mass=self.mass_spin.value(),
             auto_peaks=self.auto_peak_labels_check.isChecked(),
             auto_peak_count=self.auto_peak_count_spin.value(),
             auto_peak_minimum=self.auto_peak_threshold_spin.value(),
             hidden_auto_mz=as_json(self._hidden_auto_mz),
             drag_ms_annotation_labels=self.drag_ms_annotations_check.isChecked(),
             oligo_n_min=self.nmin_spin.value(),oligo_n_max=self.nmax_spin.value(),
             oligo_charge=self.charge_spin.value(),oligo_tolerance=self.tolerance_spin.value(),
             oligo_tolerance_unit=self.tolerance_unit_combo.currentText(),
             oligo_isotope=self.isotope_check.isChecked(),oligo_max_isotope=self.isotope_max_spin.value(),
             formula_text=self.formula_edit.text(),aa_selection=self.aa_combo.currentText(),
             mixed_aa_codes=[self.mix_list.item(i).data(QtCore.Qt.ItemDataRole.UserRole)
                              for i in range(self.mix_list.count()) if self.mix_list.item(i).checkState()==QtCore.Qt.CheckState.Checked])

    def _capture_session_snapshot(self):
        """Collect Qt control values on the GUI thread; move disk work off-thread.

        Numerical arrays and already-parsed MS scans are treated as immutable
        and are kept by reference; small mutable UI metadata is copied. Data
        transformations in this toolkit produce new traces instead of writing
        into imported arrays. This prevents a 500 MB copy in the UI thread.
        """
        if self._loading or self._workers:
            raise RuntimeError("Finish the current data import before saving")
        datasets=[copy.copy(ds) for ds in self.general_datasets]
        traces=[]
        for tr in self.general_traces:
            clone=copy.copy(tr)
            clone.processing=list(tr.processing)
            traces.append(clone)
        seq=self.sequence
        if seq is not None:
            seq=copy.copy(seq)
            seq.injections=[]
            for original in self.sequence.injections:
                clone=copy.copy(original)
                clone.channels=dict(original.channels)
                clone.chromatograms=dict(original.chromatograms)
                clone.metadata=dict(original.metadata)
                seq.injections.append(clone)
        return dict(general_traces=traces,general_datasets=datasets,sequence=seq,
            overlay_traces=[copy.copy(v) for v in self.overlay_traces],
            annotations=copy.deepcopy(self.annotations),
            chrom_annotations=copy.deepcopy(self.chrom_annotations),
            defined_peaks=copy.deepcopy(self.defined_peaks),
            chrom_defined_peaks=copy.deepcopy(self.chrom_defined_peaks),
            plot_settings=copy.copy(self.plot_settings),
            ui_state=copy.deepcopy(self._session_ui_state()),
            results_df=self._results_df.copy(deep=True),
            molecule=copy.deepcopy(self.current_molecule),
            oligo_result=copy.deepcopy(self.oligo_result),
            chemdraw_molecule=copy.deepcopy(self.chemdraw_molecule))

    def _session_worker_success(self, written):
        """Runs in the UI thread after an atomic background save succeeds."""
        kind=self._session_save_kind
        if kind=="manual":
            self._autosaved_revision=self._session_save_revision
            self._session_path=Path(written)
            self._session_storage_mode=self._session_save_new_storage
            self._session_dirty=(self._session_revision != self._session_save_revision)
            self._session_update_title()
            self._remember_export_directory(written)
            self.statusBar().showMessage(f"Saved analysis session: {written}",12000)
        elif kind=="copy":
            # Exporting a portable copy must not silently replace the active
            # linked session. Otherwise the next Ctrl+S could turn the
            # portable project back into a linked one without warning.
            self._remember_export_directory(written)
            self.statusBar().showMessage(f"Exported self-contained session copy: {written}",12000)
        else:
            self._autosaved_revision=self._session_save_revision
            self.statusBar().showMessage("Session recovery checkpoint saved",4000)

    def _session_worker_error(self, error):
        self._session_save_failure=error
        if self._session_save_kind=="autosave":
            self.statusBar().showMessage(f"Session autosave failed: {error}",12000)
        else:
            self._show_error(RuntimeError(error))

    def _session_worker_finished(self):
        worker=self._session_save_worker
        if worker is not None:
            try:self._workers.remove(worker)
            except ValueError:pass
        self._session_save_worker=None
        self._session_save_kind=None
        self._session_save_target=None
        for btn in (self.open_data_btn,self.open_folder_btn,self.open_general_btn):
            btn.setEnabled(not self._loading)
        if self._pending_close_after_save:
            self._pending_close_after_save=False
            # A failed save or edits made during the save must prompt again.
            QtCore.QTimer.singleShot(0,self.close)

    def _write_session(self, path, *, portable=False, standalone=False, autosave=False):
        if self._loading or self._session_save_worker is not None:
            if not autosave:
                self.statusBar().showMessage("A data load/save is already active.",10000)
            return False
        try:
            snapshot=self._capture_session_snapshot()
            path=Path(path).expanduser().resolve()
            if path.suffix.lower()!=EXTENSION:path=path.with_suffix(EXTENSION)
            # For daily Save/Autosave: a lightweight manifest plus the same
            # content-addressed .assets directory. For an explicit exported
            # copy: old-compatible self-contained v1 format, optionally with
            # original .D files (which can be very large).
            # If the user explicitly opened a legacy self-contained session,
            # Ctrl+S must keep it self-contained rather than silently turning
            # a shareable single file into a linked, two-part project. Save As
            # creates a new optimized linked session instead.
            preserve_old=(not autosave and not portable and not standalone
                          and self._session_path is not None
                          and path==self._session_path
                          and self._session_storage_mode=="embedded")
            incremental=not (portable or standalone or preserve_old)
            asset_session=self._session_path if autosave and self._session_path else path
            assets=asset_session.with_suffix(".assets") if incremental else None
            self._session_save_target=path
            self._session_save_kind=("autosave" if autosave else "copy" if (portable or standalone) else "manual")
            self._session_save_new_storage="incremental" if incremental else "embedded"
            self._session_save_revision=self._session_revision
            self._session_save_failure=None
            worker=_FunctionWorker(save_project,path,**snapshot,
                                   storage="incremental" if incremental else "embedded",
                                   asset_root=assets,include_originals=portable)
            self._session_save_worker=worker
            self._workers.append(worker)
            worker.signals.result.connect(self._session_worker_success)
            worker.signals.error.connect(self._session_worker_error)
            worker.signals.finished.connect(self._session_worker_finished)
            for btn in (self.open_data_btn,self.open_folder_btn,self.open_general_btn):
                btn.setEnabled(False)  # Do not replace source data mid-snapshot.
            self.thread_pool.start(worker)
            if not autosave:
                self.statusBar().showMessage(f"Saving session without blocking the plot: {path.name}",6000)
            return True
        except Exception as exc:
            if not autosave:self._show_error(exc)
            else:self.statusBar().showMessage(f"Session autosave failed: {exc}",12000)
            return False

    def _save_session(self,*_args):
        if self._session_path:return self._write_session(self._session_path)
        return self._save_session_as(portable=False)

    def _save_session_as(self,*,portable=False,standalone=False):
        if not (self.sequence or self.general_traces or self.general_datasets):
            QtWidgets.QMessageBox.information(self,"Empty session","Load and analyze data before saving a session.")
            return False
        previous=self._export_default_file(
            self._session_path.stem if self._session_path else
            (self._plot_export_basename() + "_session"), ".hplcms")
        title=("Export portable session (includes original instrument files)" if portable
               else "Export standalone snapshot" if standalone else "Save analysis session")
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,title,previous,"HPLC/LC-MS sessions (*.hplcms)")
        return self._write_session(path,portable=portable,standalone=standalone) if path else False

    def _autosave_session(self):
        if (self._session_path is not None and self._session_dirty
                and not self._loading and self._session_save_worker is None
                and self._session_revision > self._autosaved_revision):
            dest=self._session_path.with_name(self._session_path.stem+".autosave.hplcms")
            self._write_session(dest,autosave=True)

    def _open_session(self):
        if self._loading:
            QtWidgets.QMessageBox.warning(self,"Busy","Complete the running import before opening a saved session.")
            return
        if self._session_dirty and (self.general_traces or self.general_datasets or self.sequence):
            choice=QtWidgets.QMessageBox.question(self,"Unsaved progress",
                "Discard unsaved changes and load another session?",
                QtWidgets.QMessageBox.StandardButton.Yes | QtWidgets.QMessageBox.StandardButton.No,
                QtWidgets.QMessageBox.StandardButton.No)
            if choice!=QtWidgets.QMessageBox.StandardButton.Yes:return
        path,_=QtWidgets.QFileDialog.getOpenFileName(self,"Open analysis session",str(self._session_path or Path.home()),"HPLC/LC-MS sessions (*.hplcms)")
        if not path:return
        source=Path(path);recovery=source.with_name(source.stem+".autosave.hplcms")
        selected=source
        if recovery.exists() and recovery.stat().st_mtime>source.stat().st_mtime:
            answer=QtWidgets.QMessageBox.question(self,"Recover newer autosave",
                "A newer autosave checkpoint exists. Open the recovery copy?",
                QtWidgets.QMessageBox.StandardButton.Yes | QtWidgets.QMessageBox.StandardButton.No,
                QtWidgets.QMessageBox.StandardButton.Yes)
            if answer==QtWidgets.QMessageBox.StandardButton.Yes:selected=recovery
        self._set_loading(True,"Loading numerical session data in background…")
        self._session_open_source=source
        self._session_open_selected=selected
        worker=_FunctionWorker(load_project,selected)
        self._session_load_worker=worker
        self._workers.append(worker)
        # Direct QObject-bound slots guarantee Qt delivers UI changes on the
        # MainWindow's thread rather than invoking a free lambda in a worker.
        worker.signals.result.connect(self._session_load_ready)
        worker.signals.error.connect(self._session_load_error)
        worker.signals.finished.connect(self._session_load_finished)
        self.thread_pool.start(worker)

    @QtCore.Slot(object)
    def _session_load_ready(self, project):
        self._loaded_session_ready(project,self._session_open_source,self._session_open_selected)

    @QtCore.Slot(str)
    def _session_load_error(self, tb):
        self._show_error(RuntimeError(tb))

    @QtCore.Slot()
    def _session_load_finished(self):
        worker=self._session_load_worker
        self._session_load_worker=None
        self._session_open_source=None
        self._session_open_selected=None
        if worker is not None:self._load_worker_finished(worker)

    def _loaded_session_ready(self, project, source, selected):
        """Qt-thread restore; disk reads and array decompression are completed."""
        try:
            self._restore_session(project)
            self._session_path=source
            self._session_storage_mode=project.storage_mode
            self._session_dirty=(selected!=source)
            self._session_revision+=1
            self._autosaved_revision=(self._session_revision-1 if self._session_dirty else self._session_revision)
            self._session_update_title()
            self.statusBar().showMessage(f"Loaded analysis: {selected}",12000)
            if project.warnings:
                QtWidgets.QMessageBox.warning(self,"Session source warnings","\n".join(project.warnings[:8]))
        except Exception as exc:
            if project.extraction_directory is not self._session_temporary:
                project.cleanup()
            self._show_error(exc)

    def _restore_session(self, project):
        """Rebind widget state to restored numerical data without reimporting."""
        self._session_restoring=True
        old_temp=self._session_temporary
        try:
            self.general_datasets=[];self.general_traces=[]
            self.overlay_traces=[];self.annotations=[];self.chrom_annotations=[]
            self.defined_peaks=[];self.chrom_defined_peaks=[]
            self._results_df=pd.DataFrame();self._visible_result_columns=set()
            if project.sequence is not None:
                self._populate_loaded_sequence(project.sequence,"session","Restored MS/HPLC session")
            elif project.general_datasets:
                self._populate_general_tables(project.general_datasets)
            else:
                if self.sequence:cleanup_sequence(self.sequence)
                self.sequence=None;self.injection=None
                self.data_mode="GENERAL"
                self.ms_controls.setVisible(False);self.hplc_controls.setVisible(False);self.general_controls.setVisible(True)
            self.plot_settings=project.plot_settings
            # Sessions from older releases may still store the generic
            # "Mass spectrum" title. Use the restored source name unless
            # a user-authored plot title was saved intentionally.
            self._previous_automatic_title=None
            if project.sequence is not None and self.injection is not None:
                self._assign_source_plot_title(source_title_for_injection(self.injection))
            elif project.general_datasets:
                self._assign_source_plot_title(Path(project.general_datasets[0].source_path).stem)
            self.general_traces=project.general_traces
            self.general_datasets=project.general_datasets
            self.overlay_traces=project.overlay_traces
            self.annotations=project.annotations;self.chrom_annotations=project.chrom_annotations
            self.defined_peaks=project.defined_peaks;self.chrom_defined_peaks=project.chrom_defined_peaks
            self.current_molecule=project.molecule;self.chemdraw_molecule=project.chemdraw_molecule
            self.oligo_result=project.oligo_result
            self.export_results_btn.setEnabled(project.oligo_result is not None)
            if self.current_molecule is not None:self._show_molecule_summary(self.current_molecule)
            st=project.ui_state
            self._composition_state = dict(st.get("composition_state", {}))
            self._hidden_auto_mz = from_json(st.get("hidden_auto_mz", {}))
            self.drag_ms_annotations_check.setChecked(bool(st.get("drag_ms_annotation_labels", True)))
            default_marker = st.get("ms_marker_default", "line")
            chosen_marker = self.ms_marker_style_combo.findData(default_marker)
            if chosen_marker >= 0:
                self.ms_marker_style_combo.setCurrentIndex(chosen_marker)
            self.general_display_combo.setCurrentText(st.get("general_display","Overlay selected traces"))
            self.general_normalize_combo.setCurrentText(st.get("general_normalize","None"))
            self.general_global_offset.setValue(float(st.get("general_offset",0)))
            self.overlay_norm_combo.setCurrentText(st.get("overlay_norm","Raw"))
            self.overlay_offset_spin.setValue(float(st.get("overlay_offset",0)))
            self.auto_peak_labels_check.setChecked(bool(st.get("auto_peaks",True)))
            self.auto_peak_count_spin.setValue(int(st.get("auto_peak_count",12)))
            self.auto_peak_threshold_spin.setValue(float(st.get("auto_peak_minimum",2)))
            self.input_mode_combo.setCurrentText(st.get("input_mode",self.input_mode_combo.currentText()))
            cfg=st.get('terminal_config')
            if isinstance(cfg,dict):
                self._terminal_config=cfg
            self._update_terminal_summary()
            self.sequence_edit.setText(st.get("oligo_sequence",""))
            self.formula_edit.setText(st.get("formula_text",""))
            if st.get("aa_selection"):self.aa_combo.setCurrentText(st["aa_selection"])
            if st.get("amide_aa_selection"):
                self.aa_amide_combo.setCurrentText(st["amide_aa_selection"])
            amide_checked=set(st.get("mixed_amide_codes",[]))
            for i in range(self.mix_amide_list.count()):
                item=self.mix_amide_list.item(i)
                item.setCheckState(QtCore.Qt.CheckState.Checked if item.data(QtCore.Qt.ItemDataRole.UserRole) in amide_checked else QtCore.Qt.CheckState.Unchecked)
            self.nmin_spin.setValue(int(st.get("oligo_n_min",2)))
            self.nmax_spin.setValue(int(st.get("oligo_n_max",12)))
            self.charge_spin.setValue(int(st.get("oligo_charge",1)))
            self.tolerance_spin.setValue(float(st.get("oligo_tolerance",.3)))
            self.tolerance_unit_combo.setCurrentText(st.get("oligo_tolerance_unit","Da"))
            self.isotope_check.setChecked(bool(st.get("oligo_isotope",False)))
            self.isotope_max_spin.setValue(int(st.get("oligo_max_isotope",4)))
            self.manual_name.setText(st.get("manual_name",""))
            self.mass_spin.setValue(float(st.get("manual_mass",self.mass_spin.value())))
            checked=set(st.get("mixed_aa_codes",[]))
            for i in range(self.mix_list.count()):
                item=self.mix_list.item(i)
                item.setCheckState(QtCore.Qt.CheckState.Checked if item.data(QtCore.Qt.ItemDataRole.UserRole) in checked else QtCore.Qt.CheckState.Unchecked)
            # Combo changes above can recompute the active molecule. Reinstate
            # the saved exact definition only after all source selectors settle.
            self.current_molecule=project.molecule
            if self.current_molecule is not None:self._show_molecule_summary(self.current_molecule)
            if project.sequence is not None:
                row=int(st.get("selected_injection",0))
                if 0<=row<len(project.sequence.injections):self.injection_list.setCurrentRow(row)
                self.aggregate_combo.setCurrentText(st.get("aggregate","mean"))
                if st.get("polarity"):self.polarity_combo.setCurrentText(st["polarity"])
                self.full_run_check.setChecked(bool(st.get("full_run",True)))
                self.time_start_spin.setValue(float(st.get("start",self.time_start_spin.value())))
                self.time_end_spin.setValue(float(st.get("end",self.time_end_spin.value())))
                if st.get("signal_view")=="HPLC":
                    idx=self.signal_view_combo.findData("HPLC")
                    if idx>=0:self.signal_view_combo.setCurrentIndex(idx)
                    self.hplc_display_combo.setCurrentText(st.get("hplc_display",self.hplc_display_combo.currentText()))
                    idx=self.hplc_detector_combo.findData(st.get("hplc_detector"))
                    if idx>=0:self.hplc_detector_combo.setCurrentIndex(idx)
                    active=self.hplc_channel_combo.findData(st.get("hplc_active_channel"))
                    if active>=0:self.hplc_channel_combo.setCurrentIndex(active)
                    if "hplc_visible" in st:
                        selected={tuple(x) for x in st["hplc_visible"]}
                        self.hplc_trace_list.blockSignals(True)
                        for i in range(self.hplc_trace_list.count()):
                            item=self.hplc_trace_list.item(i)
                            item.setCheckState(QtCore.Qt.CheckState.Checked if item.data(QtCore.Qt.ItemDataRole.UserRole) in selected else QtCore.Qt.CheckState.Unchecked)
                        self.hplc_trace_list.blockSignals(False)
                self._rt_region=tuple(st["rt_region"]) if st.get("rt_region") else None
                if self._rt_region is not None:self.region_label.setText(f"RT {self._rt_region[0]:.4f} – {self._rt_region[1]:.4f} min")
                if self.data_mode=="HPLC":
                    self._draw_chromatogram(reset_view=False)
                elif self.data_mode=="MS" and self.spectrum is not None:
                    self._draw_spectrum(reset_view=False)
                self._refresh_annotation_table();self._refresh_chrom_annotation_table()
                self._refresh_defined_peak_table();self._refresh_chrom_defined_table()
            else:
                if self.general_datasets:
                    i=min(max(0,int(st.get("general_dataset",0))),len(self.general_datasets)-1)
                    self.general_dataset_combo.setCurrentIndex(i)
                self._refresh_general_trace_list()
                self._draw_general(reset_view=True)
            if not project.results_df.empty:
                self._show_dataframe(project.results_df)
                self._visible_result_columns=set(st.get("visible_result_columns",self._visible_result_columns))
                self._apply_result_column_visibility()
            self._refresh_overlay_table()
            if st.get("overlay_active") and self.overlay_traces:
                self.overlay_toggle_btn.setChecked(True)
            else:
                self.overlay_toggle_btn.setChecked(False)
            plot_ranges=st.get("plot_range")
            if plot_ranges and self.plot_stack.currentWidget() is self.plot:
                self.view_box.setRange(xRange=plot_ranges[0],yRange=plot_ranges[1],padding=0.0,disableAutoRange=True)
            for pl,ranges in zip(self._general_plots,st.get("general_ranges",[])):
                pl.getViewBox().setRange(xRange=ranges[0],yRange=ranges[1],padding=0.0,disableAutoRange=True)
            tab=int(st.get("active_tab",0))
            if 0<=tab<self.tabs.count():self.tabs.setCurrentIndex(tab)
            subtab=int(st.get("ms_annotation_subtab", 0))
            if 0<=subtab<self.ms_annotation_sections.count():
                self.ms_annotation_sections.setCurrentIndex(subtab)
            self.lower_panel_btn.setChecked(bool(st.get("lower_panel_visible", True)))
            self._redraw_auto_peak_labels()
            self._session_temporary=project.extraction_directory
            if old_temp:old_temp.cleanup()
        finally:self._session_restoring=False


    def _open_data_files(self):
        paths,_=QtWidgets.QFileDialog.getOpenFileNames(
            self,
            "Open data",
            "",
            "Supported data (*.zip *.ZIP *.csv *.CSV *.txt *.TXT *.tsv *.TSV);;Agilent ZIP (*.zip *.ZIP);;MS spectra (*.csv *.CSV *.txt *.TXT *.tsv *.TSV);;All files (*)",
        )
        if not paths:
            return
        suffixes={Path(p).suffix.lower() for p in paths}
        if suffixes <= {".csv", ".txt", ".tsv"}:
            overrides={}
            for path in paths:
                if infer_polarity_from_filename(path) is None:
                    choice,ok=QtWidgets.QInputDialog.getItem(
                        self,"Choose spectrum polarity",
                        f"Polarity could not be inferred from {Path(path).name}.\nChoose the polarity for this spectrum:",
                        ["positive","negative"],0,False,
                    )
                    if not ok:return
                    overrides[str(Path(path).expanduser().resolve())]=choice
            self._load_csv(paths,overrides)
            return
        if len(paths) != 1:
            self._show_error(ValueError("Open one Agilent ZIP at a time, or select multiple CSV/TXT spectra."))
            return
        self._load_agilent(paths[0])

    def _open_folder(self):
        path=QtWidgets.QFileDialog.getExistingDirectory(self,"Open Agilent sequence or .D folder")
        if path:self._load_agilent(path)

    def _set_loading(self, loading: bool, message: str = ""):
        self._loading = bool(loading)
        self.open_data_btn.setEnabled(not loading); self.open_folder_btn.setEnabled(not loading); self.open_general_btn.setEnabled(not loading)
        if message:self.statusBar().showMessage(message)

    def _populate_loaded_sequence(self, sequence, source_kind: str, detail: str = ""):
        self.general_controls.setVisible(False)
        old = self.sequence
        self.sequence = sequence
        if old is not None and old is not sequence:
            cleanup_sequence(old)
        clear_aggregation_cache(); self._aggregate_result_cache.clear(); self._chrom_trace_cache.clear()
        self.injection_list.clear()
        for inj in self.sequence.injections:
            sig=[]
            if inj.channels:sig.append("MS:"+"/".join(sorted(inj.channels)))
            if inj.chromatograms:sig.append(f"LC/DAD:{len(inj.chromatograms)}")
            elif getattr(inj,"chromatography_available",False):sig.append("LC/DAD:available")
            suffix = f"   {' | '.join(sig)}" if sig else ""
            self.injection_list.addItem(f"{inj.sample_name}   [{inj.name}]{suffix}")
        self.statusBar().showMessage(detail or f"Loaded {len(self.sequence.injections)} injection(s)")
        if self.sequence.injections:self.injection_list.setCurrentRow(0)
        self._mark_session_dirty()

    def _start_load_worker(self, fn, *args, success_message: str):
        if self._loading:return
        self._set_loading(True, "Loading and parsing data in background…")
        worker=_FunctionWorker(fn,*args); self._workers.append(worker)
        worker.signals.result.connect(lambda seq: self._populate_loaded_sequence(seq,"data",success_message.format(sequence=seq)))
        def on_error(tb):
            self._show_error(RuntimeError(tb))
        worker.signals.error.connect(on_error)
        worker.signals.finished.connect(lambda w=worker: self._load_worker_finished(w))
        self.thread_pool.start(worker)

    def _load_worker_finished(self,worker):
        try:self._workers.remove(worker)
        except ValueError:pass
        self._set_loading(False)

    def _load_csv(self,paths,overrides=None):
        resolved=list(paths); ov=dict(overrides or {})
        self._start_load_worker(
            lambda: load_csv_spectra(resolved, polarity_overrides=ov),
            success_message=f"Loaded {len(resolved)} exported spectrum file(s)"
        )

    def _load_agilent(self,path):
        self._start_load_worker(
            load_agilent_run, path,
            success_message="Loaded {sequence.name}; all supported MS and chromatographic signals discovered"
        )

    def _select_injection(self,row):
        if self.data_mode=="GENERAL" and self.general_datasets:
            if 0<=row<len(self.general_datasets):self.general_dataset_combo.setCurrentIndex(row)
            return
        if not self.sequence or row<0:return
        self.injection=self.sequence.injections[row]
        self._assign_source_plot_title(source_title_for_injection(self.injection))
        self.channel=None; self.spectrum=None; self.chrom_dataset=None; self.chrom_trace=None; self._spectrum_curve=None; self._spectrum_plot_signature=None; self._hplc_plot_signature=None
        self.hplc_trace_list.clear(); self._hplc_plots=[]; self._hplc_plot_meta=[]; self._hplc_region_items=[]; self._hplc_controls_injection_id=None
        self._rt_region=None; self._rt_region_item=None; self.region_label.setText("No RT region selected")
        self.overlay_active=False;self.overlay_toggle_btn.blockSignals(True);self.overlay_toggle_btn.setChecked(False);self.overlay_toggle_btn.blockSignals(False)

        self.signal_view_combo.blockSignals(True);self.signal_view_combo.clear()
        if self.injection.channels:self.signal_view_combo.addItem("Mass spectrum","MS")
        if self.injection.chromatograms or getattr(self.injection,"chromatography_available",False):self.signal_view_combo.addItem("Chromatogram / DAD","HPLC")
        self.signal_view_combo.blockSignals(False)

        lines=[]
        if self.injection.channels:
            lines.append("MS channels:")
            for key,ch in self.injection.channels.items():
                if ch.metadata.get("pre_aggregated","false").lower()=="true":
                    norm=ch.metadata.get("intensity_normalized_to_100","false").lower()=="true"
                    lines.append(f"  {key}: exported spectrum, {ch.metadata.get('point_count','?')} points, m/z {ch.metadata.get('mz_min','?')}–{ch.metadata.get('mz_max','?')}"+("; max intensity = 100 (appears normalized)" if norm else ""))
                else:lines.append(f"  {key}: {ch.scan_count} scans, time {ch.time_range}")
        if self.injection.chromatograms:
            lines.append("Chromatographic/detector channels:")
            for key,d in self.injection.chromatograms.items():
                lines.append(f"  {key}: detector={d.detector}, unit={d.unit}, time={d.time_range}, channels={d.channel_count}")
        elif getattr(self.injection,"chromatography_available",False):
            lines.append("Chromatographic/detector channels: available (lazy; loaded when first viewed)")
        warn=self.injection.metadata.get("chromatography_load_warning")
        if warn:lines.append(f"Chromatography warning: {warn}")
        self.metadata_text.setPlainText(
            f"Sample: {self.injection.sample_name}\nInjection: {self.injection.name}\nVial: {self.injection.vial}\nMethod/source: {self.injection.method}\nPath: {self.injection.path}\n\n"+"\n".join(lines)
        )

        # Prefer MS when present. This is intentional for direct-inject runs,
        # which may also carry UV/DAD traces that are not scientifically useful.
        if self.injection.channels:
            idx=self.signal_view_combo.findData("MS")
        else:
            idx=self.signal_view_combo.findData("HPLC")
        if idx>=0:
            self.signal_view_combo.blockSignals(True);self.signal_view_combo.setCurrentIndex(idx);self.signal_view_combo.blockSignals(False);self._switch_signal_view(idx)

    def _switch_signal_view(self,index):
        if self.data_mode=="GENERAL":return
        if not self.injection or index<0:return
        mode=self.signal_view_combo.itemData(index)
        self.view_box.region_selection_enabled=False
        if mode=="HPLC":
            self.data_mode="HPLC";self._refresh_export_buttons();self.general_controls.setVisible(False);self.ms_controls.setVisible(False);self.hplc_controls.setVisible(True);self.oligo_box.setVisible(False);self.export_results_btn.setVisible(False)
            if getattr(self.injection,"chromatography_available",False) and not getattr(self.injection,"chromatography_loaded",False):
                self._load_chromatography_lazy(self.injection)
                return
            self._show_hplc_view_ready()
            return

        self.data_mode="MS";self._refresh_export_buttons();self.general_controls.setVisible(False);self.ms_controls.setVisible(True);self.hplc_controls.setVisible(False);self.oligo_box.setVisible(True);self.export_results_btn.setVisible(True)
        self.plot_stack.setCurrentWidget(self.plot)
        available=list(self.injection.channels);self.polarity_combo.blockSignals(True);self.polarity_combo.clear();self.polarity_combo.addItems(available)
        if available:
            target=0
            if self.channel is not None and self.channel.polarity in available:
                found=self.polarity_combo.findText(self.channel.polarity);target=found if found>=0 else 0
            self.polarity_combo.setCurrentIndex(target)
        self.polarity_combo.blockSignals(False)
        if available:self._refresh_spectrum(reset_view=False)

    def _load_chromatography_lazy(self, injection):
        if self._loading:return
        self._set_loading(True, f"Loading chromatograms for {injection.sample_name}…")
        worker=_FunctionWorker(load_agilent_chromatography_for_injection,injection); self._workers.append(worker)
        def apply_result(result, inj=injection):
            if inj is not self.injection and self.sequence is None:return
            inj.chromatograms=dict(result.get("chromatograms",{})); inj.chromatography_loaded=True; inj.chromatography_available=bool(inj.chromatograms)
            inj.metadata.update({str(k):str(v) for k,v in result.get("metadata",{}).items()})
            inj.sample_name=result.get("sample_name",inj.sample_name); inj.method=result.get("method",inj.method); inj.vial=result.get("vial",inj.vial)
            if inj is self.injection:
                self._show_hplc_view_ready()
                self.statusBar().showMessage(f"Loaded {len(inj.chromatograms)} chromatographic dataset(s) for {inj.sample_name}; subsequent view switches reuse the cache")
        worker.signals.result.connect(apply_result)
        worker.signals.error.connect(lambda tb:self._show_error(RuntimeError(tb)))
        worker.signals.finished.connect(lambda w=worker:self._load_worker_finished(w))
        self.thread_pool.start(worker)

    def _show_hplc_view_ready(self):
        if not self.injection:return
        if not self.injection.chromatograms:
            self.hplc_detector_combo.clear(); self.hplc_channel_combo.clear(); self.hplc_trace_list.clear(); self.hplc_graphics.clear(); self.plot_stack.setCurrentWidget(self.hplc_graphics)
            self.statusBar().showMessage("No supported chromatographic detector traces found in this injection")
            return
        same_controls=(self._hplc_controls_injection_id==id(self.injection) and self.hplc_detector_combo.count()>0 and self.hplc_trace_list.count()>0)
        if not same_controls:
            self.hplc_detector_combo.blockSignals(True);self.hplc_detector_combo.clear()
            for key,dataset in self.injection.chromatograms.items():self.hplc_detector_combo.addItem(f"{dataset.name} [{dataset.detector}]",key)
            if self.hplc_detector_combo.count():self.hplc_detector_combo.setCurrentIndex(0)
            self.hplc_detector_combo.blockSignals(False)
            self.region_polarity_combo.clear(); self.region_polarity_combo.addItems(list(self.injection.channels)); self.region_controls.setEnabled(bool(self.injection.channels))
            if not self.injection.channels:self.region_label.setText("No MS channel available in this injection")
            elif self._rt_region is None:self.region_label.setText("No RT region selected")
            self._populate_hplc_trace_list();self._hplc_controls_injection_id=id(self.injection)
            if self.hplc_detector_combo.count():self._select_hplc_dataset(0)
        self.plot_stack.setCurrentWidget(self.hplc_graphics)
        self._refresh_chrom_defined_table();self._refresh_chrom_annotation_table()
        if same_controls:self._draw_chromatogram(reset_view=False)

    def _populate_hplc_trace_list(self):
        self.hplc_trace_list.blockSignals(True); self.hplc_trace_list.clear()
        first=True
        if self.injection:
            for key,dataset in self.injection.chromatograms.items():
                for i,label in enumerate(dataset.channel_labels):
                    text=str(label)
                    try:
                        val=float(label); text=f"{val:g} nm" if dataset.detector.upper()=="UV" else f"{val:g}"
                    except Exception:pass
                    item=QtWidgets.QListWidgetItem(f"{dataset.name} — {text}")
                    item.setFlags(item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                    item.setCheckState(QtCore.Qt.CheckState.Checked if first else QtCore.Qt.CheckState.Unchecked)
                    item.setData(QtCore.Qt.ItemDataRole.UserRole,(key,i)); self.hplc_trace_list.addItem(item); first=False
        self.hplc_trace_list.blockSignals(False)

    def _visible_chromatogram_traces(self):
        out=[]
        if not self.injection:return out
        for row in range(self.hplc_trace_list.count()):
            item=self.hplc_trace_list.item(row)
            if item.checkState()!=QtCore.Qt.CheckState.Checked:continue
            payload=item.data(QtCore.Qt.ItemDataRole.UserRole)
            if not payload:continue
            key,idx=payload
            dataset=self.injection.chromatograms.get(key)
            if dataset is None:continue
            try:
                cache_key=(id(dataset),int(idx));tr=self._chrom_trace_cache.get(cache_key)
                if tr is None:tr=dataset.trace(int(idx));self._chrom_trace_cache[cache_key]=tr
                out.append((key,int(idx),tr))
            except Exception:continue
        if not out and self.chrom_trace is not None:
            out.append(("active",0,self.chrom_trace))
        return out

    def _refresh_hplc_visibility(self,*_args):
        if self.data_mode=="HPLC":self._draw_chromatogram(reset_view=False)

    def _select_hplc_dataset(self,index):
        if self.data_mode!="HPLC" or not self.injection or index<0:return
        key=self.hplc_detector_combo.itemData(index)
        if key not in self.injection.chromatograms:return
        self.chrom_dataset=self.injection.chromatograms[key]
        self.hplc_channel_combo.blockSignals(True); self.hplc_channel_combo.clear()
        for i,label in enumerate(self.chrom_dataset.channel_labels):
            text=str(label)
            try:
                val=float(label); text=f"{val:g} nm" if self.chrom_dataset.detector.upper()=="UV" else f"{val:g}"
            except Exception: pass
            self.hplc_channel_combo.addItem(text,i)
        if self.hplc_channel_combo.count():self.hplc_channel_combo.setCurrentIndex(0)
        self.hplc_channel_combo.blockSignals(False)
        if self.hplc_channel_combo.count():self._refresh_chromatogram()

    def _refresh_chromatogram(self,*_args):
        if self.data_mode!="HPLC" or self.chrom_dataset is None:return
        idx=self.hplc_channel_combo.currentData()
        if idx is None: idx=0
        try:
            cache_key=(id(self.chrom_dataset),int(idx));self.chrom_trace=self._chrom_trace_cache.get(cache_key)
            if self.chrom_trace is None:self.chrom_trace=self.chrom_dataset.trace(int(idx));self._chrom_trace_cache[cache_key]=self.chrom_trace
            active_key=self.hplc_detector_combo.currentData()
            self.hplc_trace_list.blockSignals(True)
            for row in range(self.hplc_trace_list.count()):
                item=self.hplc_trace_list.item(row)
                if item.data(QtCore.Qt.ItemDataRole.UserRole)==(active_key,int(idx)):
                    item.setCheckState(QtCore.Qt.CheckState.Checked); break
            self.hplc_trace_list.blockSignals(False)
            self._refresh_chrom_defined_table(); self._refresh_chrom_annotation_table(); self._draw_chromatogram(reset_view=True)
            visible=len(self._visible_chromatogram_traces())
            self.statusBar().showMessage(f"{self.injection.sample_name} — {visible} chromatogram trace(s) visible; active: {self.chrom_trace.name}")
        except Exception as exc:self._show_error(exc)

    def _toggle_rt_region_selection(self,checked):
        enabled=bool(checked and self.data_mode=="HPLC" and self.injection and self.injection.channels)
        for vb in self._active_hplc_viewboxes():vb.region_selection_enabled=enabled
        if enabled:
            self.zoom_btn.setChecked(False); self.pan_btn.setChecked(False)
            self.statusBar().showMessage("RT selection: drag across any chromatogram; the selected band is synchronized across all DAD panels")
        else:self._activate_zoom_mode()

    def _active_hplc_viewboxes(self):
        if self.data_mode=="GENERAL":return [plot.getViewBox() for plot in self._general_plots]
        return [plot.getViewBox() for plot in self._hplc_plots]

    def _ensure_rt_region_items(self):
        self._hplc_region_items=[]
        if self.data_mode!="HPLC" or self._rt_region is None:return
        for plot in self._hplc_plots:
            item=pg.LinearRegionItem(values=self._rt_region,orientation="vertical",movable=True,brush=pg.mkBrush(100,100,180,45),pen=pg.mkPen(90,90,150,180))
            item.setZValue(20); plot.addItem(item); item.sigRegionChanged.connect(lambda item=item:self._rt_region_moved_from(item)); self._hplc_region_items.append(item)
        self._rt_region_item=self._hplc_region_items[0] if self._hplc_region_items else None

    def _update_rt_region_drag(self,start_x,current_x,finished=False):
        if self.data_mode!="HPLC":return
        lo,hi=sorted((float(start_x),float(current_x)))
        traces=self._visible_chromatogram_traces()
        if traces:
            lo=max(lo,min(float(tr.time_min[0]) for _,_,tr in traces if tr.time_min.size)); hi=min(hi,max(float(tr.time_min[-1]) for _,_,tr in traces if tr.time_min.size))
        self._rt_region=(lo,hi); self.region_label.setText(f"RT {lo:.4f} – {hi:.4f} min")
        if not self._hplc_region_items:self._ensure_rt_region_items()
        for item in self._hplc_region_items:
            item.blockSignals(True); item.setRegion((lo,hi)); item.blockSignals(False)
        if finished:
            for vb in self._active_hplc_viewboxes():vb.region_selection_enabled=False
            self.region_select_btn.blockSignals(True); self.region_select_btn.setChecked(False); self.region_select_btn.blockSignals(False)
            self._activate_zoom_mode(); self.statusBar().showMessage(f"Selected LC-MS RT window {lo:.4f}–{hi:.4f} min; choose Show MS from region")

    def _rt_region_moved_from(self,source_item):
        lo,hi=sorted(map(float,source_item.getRegion())); self._rt_region=(lo,hi); self.region_label.setText(f"RT {lo:.4f} – {hi:.4f} min")
        for item in self._hplc_region_items:
            if item is source_item:continue
            item.blockSignals(True); item.setRegion((lo,hi)); item.blockSignals(False)

    def _rt_region_moved(self):
        if self._rt_region_item is not None:self._rt_region_moved_from(self._rt_region_item)

    def _clear_rt_region(self):
        self._rt_region=None; self.region_label.setText("No RT region selected")
        for vb in self._active_hplc_viewboxes():vb.region_selection_enabled=False
        self.region_select_btn.blockSignals(True); self.region_select_btn.setChecked(False); self.region_select_btn.blockSignals(False)
        for item,plot in zip(self._hplc_region_items,self._hplc_plots):
            try:plot.removeItem(item)
            except Exception:pass
        self._hplc_region_items=[]; self._rt_region_item=None

    def _show_ms_from_rt_region(self):
        if not self.injection or not self.injection.channels:
            self._show_error(ValueError("This injection has no MS data")); return
        if self._rt_region is None:
            self._show_error(ValueError("Drag an RT region on the chromatogram first")); return
        lo,hi=self._rt_region
        ms_index=self.signal_view_combo.findData("MS")
        if ms_index<0:return
        self.signal_view_combo.setCurrentIndex(ms_index)
        pol=self.region_polarity_combo.currentText()
        if pol:
            idx=self.polarity_combo.findText(pol)
            if idx>=0:self.polarity_combo.setCurrentIndex(idx)
        agg=self.region_aggregate_combo.currentText(); idx=self.aggregate_combo.findText(agg)
        if idx>=0:self.aggregate_combo.setCurrentIndex(idx)
        self.full_run_check.blockSignals(True); self.full_run_check.setChecked(False); self.full_run_check.blockSignals(False)
        self.time_start_spin.blockSignals(True); self.time_end_spin.blockSignals(True); self.time_start_spin.setValue(lo); self.time_end_spin.setValue(hi); self.time_start_spin.blockSignals(False); self.time_end_spin.blockSignals(False)
        self._refresh_spectrum()
        self.statusBar().showMessage(f"MS aggregated from chromatographic RT region {lo:.4f}–{hi:.4f} min ({agg})")

    def _toggle_scan_range(self,checked):
        pre=bool(self.channel and self.channel.metadata.get("pre_aggregated","false").lower()=="true"); self.time_start_spin.setEnabled((not checked) and not pre); self.time_end_spin.setEnabled((not checked) and not pre); self._refresh_spectrum()

    def _set_time_controls_from_channel(self):
        if not self.channel or not self.channel.time_range:return
        start,end=self.channel.time_range; self.time_start_spin.blockSignals(True); self.time_end_spin.blockSignals(True); self.time_start_spin.setValue(start); self.time_end_spin.setValue(end); self.time_start_spin.blockSignals(False); self.time_end_spin.blockSignals(False)

    def _aggregate_cached(self,channel,method,tmin,tmax):
        key=(id(channel),str(method).lower(),None if tmin is None else round(float(tmin),6),None if tmax is None else round(float(tmax),6))
        cached=self._aggregate_result_cache.get(key)
        if cached is not None:return cached
        spec=aggregate_channel(channel,method,time_min=tmin,time_max=tmax)
        self._aggregate_result_cache[key]=spec
        if len(self._aggregate_result_cache)>64:
            self._aggregate_result_cache.pop(next(iter(self._aggregate_result_cache)))
        return spec

    def _refresh_spectrum(self,*_args,reset_view=True):
        if self.data_mode!="MS" or not self.injection or not self.polarity_combo.currentText():return
        try:
            new=self.injection.get_channel(self.polarity_combo.currentText())
            if self.channel is not new:self.channel=new; self._set_time_controls_from_channel()
            else:self.channel=new
            pre=self.channel.metadata.get("pre_aggregated","false").lower()=="true"; self.aggregate_combo.setEnabled(not pre); self.full_run_check.setEnabled(not pre)
            if pre:
                self.time_start_spin.setEnabled(False); self.time_end_spin.setEnabled(False); scan=self.channel.scans[0]; self.spectrum=AggregatedSpectrum(scan.mz,scan.intensity,"exported spectrum",1,(scan.time_min,scan.time_min))
            else:
                self.time_start_spin.setEnabled(not self.full_run_check.isChecked()); self.time_end_spin.setEnabled(not self.full_run_check.isChecked()); tmin=None if self.full_run_check.isChecked() else self.time_start_spin.value(); tmax=None if self.full_run_check.isChecked() else self.time_end_spin.value()
                if tmin is not None and tmax is not None and tmin>tmax:raise ValueError("Start time must not exceed end time")
                self.spectrum=self._aggregate_cached(self.channel,self.aggregate_combo.currentText(),tmin,tmax)
            self._refresh_defined_peak_table(); self._refresh_annotation_table()
            sig=(id(self.channel),self.spectrum.method,self.spectrum.scan_count,round(self.spectrum.time_range[0],6),round(self.spectrum.time_range[1],6),self.plot_settings.log_y)
            needs_redraw = sig != self._spectrum_plot_signature or self._spectrum_curve is None
            self._spectrum_plot_signature=sig
            if needs_redraw:self._draw_spectrum(reset_view=reset_view)
            else:self._redraw_auto_peak_labels()
            self.statusBar().showMessage(f"{self.injection.sample_name} — {self.channel.polarity}, "+(f"exported spectrum ({self.channel.metadata.get('point_count','?')} points; persistence unavailable)" if pre else f"{self.spectrum.scan_count} scans ({self.spectrum.method})"))
        except Exception as exc:self._show_error(exc)

    def _activate_zoom_mode(self):
        self.zoom_btn.setChecked(True); self.pan_btn.setChecked(False); self.view_box.setMouseMode(pg.ViewBox.RectMode)
        for vb in self._active_hplc_viewboxes():vb.setMouseMode(pg.ViewBox.RectMode)
        self.statusBar().showMessage("Zoom: drag a rectangle; in General Plot the wheel zooms X and Y around the cursor")

    def _activate_pan_mode(self):
        self.pan_btn.setChecked(True); self.zoom_btn.setChecked(False); self.view_box.setMouseMode(pg.ViewBox.PanMode)
        for vb in self._active_hplc_viewboxes():vb.setMouseMode(pg.ViewBox.PanMode)
        self.statusBar().showMessage("Pan: left-drag the plot; in General Plot the wheel zooms X and Y")

    def _display_y(self):
        if self.spectrum is None:return None
        y=self.spectrum.intensity.copy()
        if self.plot_settings.log_y:y=np.log10(np.maximum(y,1.0))
        return y

    def _overlay_prepared(self):
        norm="maximum" if self.overlay_norm_combo.currentText()=="Each to 100%" else "none"
        return overlay_display_traces(self.overlay_traces,normalize=norm,vertical_offset=self.overlay_offset_spin.value())

    def _current_xy(self):
        # Overlay is an independent plotting state. Check it before the
        # underlying data mode: otherwise a General Plot overlay can be
        # rejected when the current source-table selection is empty, even
        # though visible overlay traces are present.
        if self.overlay_active:
            traces=self._overlay_prepared()
            if not traces:return None
            x=np.concatenate([t.x for t in traces]); y=np.concatenate([t.y for t in traces]); return x,y,traces[0].kind
        if self.data_mode=="GENERAL":
            traces=self._prepared_general_traces()
            if not traces:return None
            return np.concatenate([tr.x for tr,_y in traces]),np.concatenate([y for _tr,y in traces]),"GENERAL"
        if self.data_mode=="HPLC":
            traces=self._visible_chromatogram_traces()
            if traces:
                x=np.concatenate([tr.time_min for _,_,tr in traces]); y=np.concatenate([tr.signal for _,_,tr in traces]); return x,y,"HPLC"
        if self.spectrum is not None:return self.spectrum.mz,self._display_y(),"MS"
        return None

    def _reset_plot_view(self):
        if self.data_mode=="GENERAL" and self.plot_stack.currentWidget() is self.hplc_graphics and self._general_plots:
            # Linked X axes must be reset once to the UNION of all trace
            # domains. Repeated setXRange calls would leave the last trace's
            # range active and could silently clip earlier datasets.
            xs=[tr.x for tr in self._general_plot_meta if tr.x.size]
            if xs:
                xmin=min(float(np.nanmin(x)) for x in xs)
                xmax=max(float(np.nanmax(x)) for x in xs)
                self._general_plots[0].getViewBox().setXRange(xmin,xmax,padding=.02)
            self._auto_y_visible();return
        if self.data_mode=="HPLC" and not self.overlay_active and self._hplc_plots:
            traces=self._visible_chromatogram_traces()
            if not traces:return
            xmin=min(float(tr.time_min[0]) for _,_,tr in traces if tr.time_min.size);xmax=max(float(tr.time_min[-1]) for _,_,tr in traces if tr.time_min.size)
            for plot,meta in zip(self._hplc_plots,self._hplc_plot_meta if len(self._hplc_plots)>1 else [self._hplc_plot_meta[0]]):
                vb=plot.getViewBox();vb.setXRange(xmin,xmax,padding=0.02)
            self._auto_y_visible();return
        cur=self._current_xy()
        if cur is None:return
        x,y,_=cur
        if x.size:self.view_box.setXRange(float(np.nanmin(x)),float(np.nanmax(x)),padding=0.02)
        self._auto_y_visible()

    def _auto_y_visible(self):
        if self.data_mode=="GENERAL" and self.plot_stack.currentWidget() is self.hplc_graphics and self._general_plots:
            prep=self._prepared_general_traces()
            for plot,(tr,y) in zip(self._general_plots,prep):
                xr=plot.getViewBox().viewRange()[0];m=(tr.x>=xr[0])&(tr.x<=xr[1]);vals=y[m] if np.any(m) else y;vals=vals[np.isfinite(vals)]
                if vals.size:
                    lo=float(np.nanmin(vals));hi=float(np.nanmax(vals));span=max(hi-lo,1e-12);plot.getViewBox().setYRange(lo-.05*span,hi+.05*span,padding=0.0)
            return
        if self.data_mode=="HPLC" and not self.overlay_active and self._hplc_plots:
            if len(self._hplc_plots)==1 and self.hplc_display_combo.currentText().startswith("Overlay"):
                traces=self._visible_chromatogram_traces();plot=self._hplc_plots[0];xr=plot.getViewBox().viewRange()[0]
                vals=[]
                for _,_,tr in traces:
                    m=(tr.time_min>=xr[0])&(tr.time_min<=xr[1]);vals.append(tr.signal[m] if np.any(m) else tr.signal)
                if vals:
                    y=np.concatenate(vals);y=y[np.isfinite(y)]
                    if y.size:
                        lo=float(np.nanmin(y));hi=float(np.nanmax(y));span=max(hi-lo,1e-12);plot.getViewBox().setYRange(lo-.05*span,hi+.05*span,padding=0.0)
                return
            for plot,(_key,_idx,tr) in zip(self._hplc_plots,self._hplc_plot_meta):
                xr=plot.getViewBox().viewRange()[0];m=(tr.time_min>=xr[0])&(tr.time_min<=xr[1]);vals=tr.signal[m] if np.any(m) else tr.signal;vals=vals[np.isfinite(vals)]
                if vals.size:
                    lo=float(np.nanmin(vals));hi=float(np.nanmax(vals));span=max(hi-lo,1e-12);plot.getViewBox().setYRange(lo-.05*span,hi+.05*span,padding=0.0)
            return
        cur=self._current_xy()
        if cur is None:return
        x,y,kind=cur; xr=self.view_box.viewRange()[0]; mask=(x>=xr[0])&(x<=xr[1]); vals=y[mask] if np.any(mask) else y; vals=vals[np.isfinite(vals)]
        if not vals.size:return
        ymin=float(np.nanmin(vals)); ymax=float(np.nanmax(vals)); span=max(ymax-ymin,1e-12)
        if kind=="MS" and ymin>=0:self.view_box.setYRange(0.0,max(ymax*1.05,1.0),padding=0.0)
        else:self.view_box.setYRange(ymin-0.05*span,ymax+0.05*span,padding=0.0)

    def _set_highlight(self,mz=None):
        if self._highlight_line is not None:
            try:self.plot.removeItem(self._highlight_line)
            except Exception:pass
            self._highlight_line=None
        if mz is not None and not self.overlay_active and self.data_mode=="MS":
            self._highlight_line=pg.InfiniteLine(pos=float(mz),angle=90,pen=pg.mkPen("#D62728",width=1.4,style=QtCore.Qt.PenStyle.DashLine),movable=False); self.plot.addItem(self._highlight_line)

    def _clear_plot_legend(self):
        if self._plot_legend is not None:
            try:
                scene=self._plot_legend.scene()
                if scene is not None:scene.removeItem(self._plot_legend)
            except Exception:pass
            self._plot_legend=None

    def _qt_line_style(self,name):
        return {"Solid":QtCore.Qt.PenStyle.SolidLine,"Dash":QtCore.Qt.PenStyle.DashLine,"Dot":QtCore.Qt.PenStyle.DotLine,"Dash-dot":QtCore.Qt.PenStyle.DashDotLine}.get(name,QtCore.Qt.PenStyle.SolidLine)

    def _apply_plot_labels(self,xlabel,ylabel,title=None):
        ps=self.plot_settings
        self.plot.setTitle(title if title is not None else ps.title,color="k",size=f"{ps.title_font_size}pt")
        self.plot.setLabel("bottom",xlabel);self.plot.setLabel("left",ylabel);self.plot.showGrid(x=ps.show_grid,y=ps.show_grid,alpha=0.25)
        self.plot.setBackground(ps.background_color)
        for axis_name in ("left","bottom","top","right"):
            axis=self.plot.getAxis(axis_name);axis.setTextPen("k");axis.setPen(pg.mkPen("k",width=ps.spine_width));font=QtGui.QFont();font.setPointSize(ps.tick_font_size);axis.setTickFont(font)
        self.plot.showAxis("top",ps.show_top_spine);self.plot.showAxis("right",ps.show_right_spine);self.plot.showAxis("left",ps.show_left_spine);self.plot.showAxis("bottom",ps.show_bottom_spine)

    def _draw_spectrum(self,*,reset_view=False):
        self.view_box.xy_wheel_zoom=False
        if self.overlay_active:return self._draw_overlay(reset_view=reset_view)
        self.plot_stack.setCurrentWidget(self.plot)
        if self.spectrum is None:
            self.plot.clear();self._spectrum_curve=None;self._highlight_line=None
            self._refresh_auto_peak_list([])
            return
        previous=self.view_box.viewRange() if not reset_view and self._spectrum_curve is not None else None
        self._clear_plot_legend(); self.plot.clear(); self._spectrum_curve=None; self._highlight_line=None; self._annotation_graphics.clear();self._annotation_callout_stems.clear();self._defined_peak_graphics.clear(); self._rt_region_item=None
        y=self._display_y(); x_disp,y_disp=minmax_decimate(self.spectrum.mz,y,max_points=20000)
        pen=pg.mkPen(self.plot_settings.color,width=self.plot_settings.line_width,style=self._qt_line_style(self.plot_settings.line_style)); pen.setColor(QtGui.QColor(self.plot_settings.color)); self._spectrum_curve=self.plot.plot(x_disp,y_disp,pen=pen); self._spectrum_curve.setOpacity(self.plot_settings.opacity)
        self._apply_plot_labels(self.plot_settings.xlabel,self.plot_settings.ylabel+(" (log10)" if self.plot_settings.log_y else ""))
        self._redraw_annotations();self._redraw_defined_peaks()
        if reset_view:self._reset_plot_view()
        elif previous:self.view_box.setRange(xRange=previous[0],yRange=previous[1],padding=0.0,disableAutoRange=True)
        self._schedule_auto_peak_labels()

    def _style_hplc_plot(self,plot,tr,is_bottom):
        ps=self.plot_settings
        plot.showGrid(x=ps.show_grid,y=ps.show_grid,alpha=0.25); plot.setClipToView(True)
        plot.setLabel("left",tr.unit or "Detector response")
        if is_bottom:plot.setLabel("bottom","Retention time (min)")
        else:
            try:plot.getAxis("bottom").setStyle(showValues=False)
            except Exception:pass
        plot.setTitle(tr.name,color="k",size=f"{max(8,ps.font_size)}pt")
        for axis_name in ("left","bottom","top","right"):
            axis=plot.getAxis(axis_name);axis.setTextPen("k");axis.setPen(pg.mkPen("k",width=ps.spine_width));font=QtGui.QFont();font.setPointSize(ps.tick_font_size);axis.setTickFont(font)
        plot.showAxis("top",ps.show_top_spine);plot.showAxis("right",ps.show_right_spine);plot.showAxis("left",ps.show_left_spine);plot.showAxis("bottom",True if is_bottom else ps.show_bottom_spine)

    def _draw_chromatogram(self,*,reset_view=False):
        self._clear_auto_peak_labels()
        if self.overlay_active:return self._draw_overlay(reset_view=reset_view)
        traces=self._visible_chromatogram_traces()
        if not traces:
            self.hplc_graphics.clear();self._hplc_plots=[];self._hplc_plot_meta=[];return
        self.plot_stack.setCurrentWidget(self.hplc_graphics)
        separate=self.hplc_display_combo.currentText().startswith("Separate")
        signature=(id(self.injection),tuple((k,i) for k,i,_tr in traces),separate,self.plot_settings.show_grid,self.plot_settings.line_width,self.plot_settings.line_style,self.plot_settings.opacity,self.plot_settings.background_color)
        if signature==self._hplc_plot_signature and self._hplc_plots:
            self._ensure_rt_region_items() if self._rt_region and not self._hplc_region_items else None
            return
        previous_x=None
        if self._hplc_plots:
            try:previous_x=self._hplc_plots[0].getViewBox().viewRange()[0]
            except Exception:pass
        self.hplc_graphics.clear();self._hplc_plots=[];self._hplc_plot_meta=[];self._chrom_curves=[];self._hplc_region_items=[];self._rt_region_item=None
        _set_graphics_widget_background(self.hplc_graphics, self.plot_settings.background_color)
        if separate:
            first_plot=None
            for n,(key,idx,tr) in enumerate(traces):
                vb=IntensityScaleViewBox();vb.reset_callback=self._reset_plot_view;vb.region_drag_callback=self._update_rt_region_drag;vb.setMouseMode(pg.ViewBox.RectMode)
                plot=self.hplc_graphics.addPlot(row=n,col=0,viewBox=vb)
                if first_plot is None:first_plot=plot
                else:plot.setXLink(first_plot)
                x_disp,y_disp=minmax_decimate(tr.time_min,tr.signal,max_points=12000)
                color=self.plot_settings.color if n==0 else self._hplc_colors[n%len(self._hplc_colors)]
                curve=plot.plot(x_disp,y_disp,pen=pg.mkPen(color,width=self.plot_settings.line_width,style=self._qt_line_style(self.plot_settings.line_style)));curve.setOpacity(self.plot_settings.opacity)
                self._style_hplc_plot(plot,tr,n==len(traces)-1);self._hplc_plots.append(plot);self._hplc_plot_meta.append((key,idx,tr));self._chrom_curves.append(curve)
        else:
            vb=IntensityScaleViewBox();vb.reset_callback=self._reset_plot_view;vb.region_drag_callback=self._update_rt_region_drag;vb.setMouseMode(pg.ViewBox.RectMode)
            plot=self.hplc_graphics.addPlot(row=0,col=0,viewBox=vb); self._hplc_plots=[plot]
            units={tr.unit or "Detector response" for _,_,tr in traces}
            for n,(key,idx,tr) in enumerate(traces):
                color=self.plot_settings.color if n==0 else self._hplc_colors[n%len(self._hplc_colors)];x_disp,y_disp=minmax_decimate(tr.time_min,tr.signal,max_points=12000)
                curve=plot.plot(x_disp,y_disp,pen=pg.mkPen(color,width=self.plot_settings.line_width,style=self._qt_line_style(self.plot_settings.line_style)),name=tr.name);curve.setOpacity(self.plot_settings.opacity);self._chrom_curves.append(curve);self._hplc_plot_meta.append((key,idx,tr))
            plot.setLabel("bottom","Retention time (min)");plot.setLabel("left",next(iter(units)) if len(units)==1 else "Detector response")
            plot.showGrid(x=self.plot_settings.show_grid,y=self.plot_settings.show_grid,alpha=0.25)
            legend=plot.addLegend(offset=(10,10));legend.setVisible(self.plot_settings.legend_visible);self._plot_legend=legend
            try:
                legend.clear()
                for curve,(_,_,tr) in zip(self._chrom_curves,traces):legend.addItem(curve,tr.name)
            except Exception:pass
        self._hplc_plot_signature=signature;self._ensure_rt_region_items();self._redraw_chromatogram_defined_peaks();self._redraw_chromatogram_annotations()
        if reset_view or previous_x is None:self._reset_plot_view()
        else:
            for plot in self._hplc_plots:plot.getViewBox().setXRange(previous_x[0],previous_x[1],padding=0.0)

    def _draw_overlay(self,*,reset_view=False):
        self.view_box.xy_wheel_zoom=False
        self.plot_stack.setCurrentWidget(self.plot); self._clear_auto_peak_labels()
        try: traces=self._overlay_prepared()
        except Exception as exc:
            self.overlay_active=False; self.overlay_toggle_btn.blockSignals(True); self.overlay_toggle_btn.setChecked(False); self.overlay_toggle_btn.blockSignals(False); self._show_error(exc); return
        if not traces:
            self.plot.clear();return
        previous=self.view_box.viewRange() if not reset_view else None
        self._clear_plot_legend(); self.plot.clear(); self._spectrum_curve=None; self._highlight_line=None; self._annotation_graphics.clear();self._annotation_callout_stems.clear();self._defined_peak_graphics.clear()
        for trace in traces:
            item=self.plot.plot(trace.x,trace.y,pen=pg.mkPen(trace.color,width=trace.line_width,style=self._qt_line_style(trace.line_style)),name=trace.name);item.setOpacity(trace.opacity)
        legend=self.plot.addLegend(offset=(10,10)); self._plot_legend=legend; legend.setVisible(self.plot_settings.legend_visible)
        # addLegend after curves misses existing items in some pyqtgraph versions; rebuild if needed
        try:
            legend.clear()
            for item,trace in zip(self.plot.listDataItems(),traces):legend.addItem(item,trace.name)
        except Exception:pass
        default_ylabel="Relative intensity (%)" if self.overlay_norm_combo.currentText()=="Each to 100%" else traces[0].ylabel
        self._apply_plot_labels(self.plot_settings.xlabel or traces[0].xlabel,self.plot_settings.ylabel or default_ylabel,title=self.plot_settings.title or "Overlay")
        if reset_view:self._reset_plot_view()
        elif previous:self.view_box.setRange(xRange=previous[0],yRange=previous[1],padding=0.0,disableAutoRange=True)


    def _clear_auto_peak_labels(self):
        for item in self._auto_peak_labels:
            try:self.plot.removeItem(item)
            except Exception:pass
        self._auto_peak_labels=[]

    def _schedule_auto_peak_labels(self):
        if hasattr(self,"_auto_peak_timer"):
            self._auto_peak_timer.start()

    def _auto_peak_selection(self):
        """Use the same candidates in the plot, UI and export."""
        if self.data_mode!="MS" or self.overlay_active or self.spectrum is None:
            return []
        xr=self.view_box.viewRange()[0]
        return strongest_local_peaks(
            self.spectrum.mz,self.spectrum.intensity,x_min=xr[0],x_max=xr[1],
            top_n=self.auto_peak_count_spin.value(),
            min_relative_pct=self.auto_peak_threshold_spin.value())

    def _is_auto_label_hidden(self, mz):
        return is_hidden(self._hidden_auto_mz,self._current_annotation_source(),mz)

    def _refresh_auto_peak_list(self, candidates):
        self._auto_peak_candidates=list(candidates)
        table=self.auto_peak_list
        table.blockSignals(True)
        try:
            table.setRowCount(len(candidates))
            for row,(mz,intensity) in enumerate(sorted(candidates,key=lambda a:a[0])):
                toggle=QtWidgets.QTableWidgetItem()
                toggle.setFlags(QtCore.Qt.ItemFlag.ItemIsEnabled | QtCore.Qt.ItemFlag.ItemIsSelectable | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                toggle.setCheckState(QtCore.Qt.CheckState.Unchecked if self._is_auto_label_hidden(mz) else QtCore.Qt.CheckState.Checked)
                toggle.setData(QtCore.Qt.ItemDataRole.UserRole,mz_token(mz))
                table.setItem(row,0,toggle)
                table.setItem(row,1,QtWidgets.QTableWidgetItem(f"{mz:.4f}"))
                table.setItem(row,2,QtWidgets.QTableWidgetItem(f"{intensity:.6g}"))
            table.resizeColumnsToContents()
        finally:
            table.blockSignals(False)

    def _auto_peak_item_changed(self,item):
        if item.column()!=0:return
        mz=item.data(QtCore.Qt.ItemDataRole.UserRole)
        if mz is None:return
        set_hidden(self._hidden_auto_mz,self._current_annotation_source(),float(mz),
                   item.checkState()!=QtCore.Qt.CheckState.Checked)
        self._mark_session_dirty()
        self._redraw_auto_peak_labels()

    def _set_all_auto_label_visibility(self,show: bool):
        if not self._auto_peak_candidates:return
        for mz,_ in self._auto_peak_candidates:
            set_hidden(self._hidden_auto_mz,self._current_annotation_source(),mz,not show)
        self._mark_session_dirty()
        self._redraw_auto_peak_labels()

    def _redraw_auto_peak_labels(self,*_args):
        self._clear_auto_peak_labels()
        candidates=self._auto_peak_selection()
        self._refresh_auto_peak_list(candidates)
        if not self.auto_peak_labels_check.isChecked():
            self._layout_ms_labels()
            return
        try:
            # The list is the source of truth; never silently reposition a
            # user annotation or negate a user's explicit hide selection.
            persistent=[a.mz for a in self.annotations
                        if a.source_key==self._current_annotation_source()
                        and a.visible and a.label_visible]
            for mz,inten in candidates:
                if self._is_auto_label_hidden(mz):continue
                if any(abs(float(mz)-float(other))<1e-4 for other in persistent):
                    continue
                y=float(np.log10(max(inten,1.0))) if self.plot_settings.log_y else float(inten)
                text=pg.TextItem(f"{mz:.4f}",color=QtGui.QColor("#444444"),anchor=(0.5,1))
                text.setPos(float(mz),y)
                text._lcms_peak=(float(mz),float(y))
                text.setZValue(30)
                self.plot.addItem(text,ignoreBounds=True)
                self._auto_peak_labels.append(text)
            self._layout_ms_labels()
        except (RuntimeError, ValueError, TypeError, AttributeError):
            self._clear_auto_peak_labels()

    @staticmethod
    def _ms_offset_y(view_box, x: float, y: float, above_pixels: float) -> float:
        """Convert a vertical *screen-pixel* offset to a data-space Y value."""
        point = view_box.mapViewToScene(QtCore.QPointF(float(x), float(y)))
        return float(view_box.mapSceneToView(
            QtCore.QPointF(point.x(), point.y() - float(above_pixels))).y())

    def _update_ms_annotation_leader(self, ann):
        """Connect real peak to ring and ring to draggable text in scene coords.

        Scene pixel conversion keeps the leader short across zoom and export;
        the label may be moved freely in X/Y without changing the measured peak.
        """
        stem=self._annotation_callout_stems.get(ann.annotation_id)
        if stem is None:return
        from lcms_toolkit.plotting.annotation_callouts import RING_LIFT_PX,RING_RADIUS_PX
        vb=self.view_box
        y=float(np.log10(max(ann.intensity,1.0))) if self.plot_settings.log_y else float(ann.intensity)
        peak=vb.mapViewToScene(QtCore.QPointF(float(ann.mz),y))
        ring=QtCore.QPointF(float(peak.x()),float(peak.y())-RING_LIFT_PX)
        # The ring interior is not crossed by a leader.
        segments=[]
        if ann.marker=="circle":
            segments.append((peak,QtCore.QPointF(ring.x(),ring.y()+RING_RADIUS_PX+1)))
        item=self._annotation_graphics.get(ann.annotation_id,(None,None))[1]
        if item is not None and item.isVisible():
            bbox=item.sceneBoundingRect()
            if bbox.isValid() and bbox.width()>0 and bbox.height()>0:
                origin=ring if ann.marker=="circle" else peak
                dest=QtCore.QPointF(max(bbox.left(),min(origin.x(),bbox.right())),
                                     max(bbox.top(),min(origin.y(),bbox.bottom())))
                # A manually dragged label requires an explicit pointer, not
                # another unlabeled circle floating over an unrelated peak.
                dx=float(dest.x()-origin.x());dy=float(dest.y()-origin.y())
                distance=float(np.hypot(dx,dy))
                gap=RING_RADIUS_PX+1 if ann.marker=="circle" else 2.0
                if distance>gap+2:
                    start=QtCore.QPointF(origin.x()+dx*gap/distance,origin.y()+dy*gap/distance)
                    segments.append((start,dest))
        xs=[];ys=[]
        for first,last in segments:
            if xs:xs.append(float('nan'));ys.append(float('nan'))
            for scene_point in (first,last):
                p=vb.mapSceneToView(scene_point)
                xs.append(float(p.x()));ys.append(float(p.y()))
        stem.setData(x=xs,y=ys,connect="finite")

    def _layout_ms_labels(self):
        """Only default positions track peaks. Explicitly dragged labels never move.

        Automatic labels may be suppressed independently in the peak list;
        there is no algorithm that moves the annotation to a different m/z.
        """
        if self.data_mode!="MS" or self.overlay_active or self.spectrum is None:return
        from lcms_toolkit.plotting.annotation_callouts import RING_LIFT_PX,RING_RADIUS_PX,TEXT_GAP_PX
        vb=self.view_box
        key=self._current_annotation_source()
        for ann in self.annotations:
            if ann.source_key!=key or not ann.visible:continue
            marker,text=self._annotation_graphics.get(ann.annotation_id,(None,None))
            y=float(np.log10(max(ann.intensity,1.0))) if self.plot_settings.log_y else float(ann.intensity)
            if ann.marker=="circle" and marker is not None:
                marker_y=self._ms_offset_y(vb,ann.mz,y,RING_LIFT_PX)
                marker.setData(x=[ann.mz],y=[marker_y])
            if text is not None:
                if ann.label_x is None or ann.label_y is None:
                    auto_y=self._ms_offset_y(vb,ann.mz,y,
                                                RING_LIFT_PX+RING_RADIUS_PX+TEXT_GAP_PX+2
                                                if ann.marker=="circle" else 10.0)
                    text.setPos(float(ann.mz) if ann.label_x is None else float(ann.label_x),
                                auto_y if ann.label_y is None else float(ann.label_y))
                # Explicit label coordinates are NEVER changed by the layout.
            self._update_ms_annotation_leader(ann)
        for label in self._auto_peak_labels:
            mz,y=label._lcms_peak
            label.setPos(mz,self._ms_offset_y(vb,mz,y,8.0))
            # This layer is entirely controlled by Show/Hide checkboxes.
            # No implicit overlap algorithm may silently override Show.
            label.show()

    def _select_ms_annotation_item(self, annotation_id):
        for row in range(self.annotation_table.rowCount()):
            item=self.annotation_table.item(row,0)
            if item is not None and item.data(QtCore.Qt.ItemDataRole.UserRole)==annotation_id:
                self.annotation_table.selectRow(row)
                break

    def _annotation_label_dragged(self, annotation_id, x, y, finished=False):
        ann=next((a for a in self.annotations if a.annotation_id==annotation_id),None)
        if ann is None:return
        ann.label_x=float(x);ann.label_y=float(y)
        self._update_ms_annotation_leader(ann)
        if finished:
            self._mark_session_dirty()
            self.statusBar().showMessage(f"Moved label for m/z {ann.mz:.4f}. Save session to keep its position.",7500)

    def _reset_selected_ms_label_positions(self):
        rows=sorted({idx.row() for idx in self.annotation_table.selectionModel().selectedRows()})
        if not rows:return
        for row in rows:
            ann=self._annotation_for_row(row)
            if ann is None:continue
            ann.label_x=None;ann.label_y=None
        self._layout_ms_labels()
        self._mark_session_dirty()

    def _resolve_regular_molecule(self):
        idx=self.input_mode_combo.currentIndex()
        if idx==0:return molecule_from_mass(self.mass_spin.value(),name=self.manual_name.text().strip() or "Monomer")
        if idx==1:return molecule_from_formula(self.formula_edit.text(),name=self.formula_edit.text().strip(),source="manual formula")
        if idx==2:
            aa=self.aa_combo.currentData();
            if aa is None:raise ValueError("Choose an amino acid")
            return molecule_from_formula(aa.formula,name=aa.name,source=f"amino acid library ({aa.three})")
        if idx==3:return sequence_molecule(self.sequence_edit.text())
        if idx==4:
            if self.chemdraw_molecule is None:raise ValueError("Load a ChemDraw structure first")
            return self.chemdraw_molecule
        if idx==6:
            aa=self.aa_amide_combo.currentData()
            if aa is None:raise ValueError("Choose an alpha-amino acid amide")
            return amide_molecule(aa)
        raise ValueError("Mixed-composition mode uses a generated target list")

    def _selected_mix_codes(self):
        codes=[]
        widget=self.mix_amide_list if self.input_mode_combo.currentIndex()==7 else self.mix_list
        for i in range(widget.count()):
            item=widget.item(i)
            if item.checkState()==QtCore.Qt.CheckState.Checked:codes.append(item.data(QtCore.Qt.ItemDataRole.UserRole))
        return codes

    def _selected_terminal_group(self, position: str):
        """Resolve validated chemistry only when previewing or searching."""
        row = dict(self._terminal_config.get(position) or {'key':'none'})
        key = str(row.get('key','none'))
        if key == 'none':
            return None
        if key in {'custom_block','custom_cap'}:
            return custom_group(
                name=str(row.get('name','')).strip(),
                label=str(row.get('label','')).strip(),
                position=position,
                kind='block' if key=='custom_block' else 'cap',
                formula=str(row.get('formula','')).strip(),
                exact_mass=float(row.get('mass',0)),
            )
        catalog=terminal_catalogue(position)
        if key not in catalog:
            raise ValueError(f"Unknown {position}-terminal preset: {key}")
        return catalog[key]

    def _update_terminal_summary(self):
        try:
            ng=self._selected_terminal_group('N')
            cg=self._selected_terminal_group('C')
            desc=[]
            if ng:desc.append(f'N: {ng.label} ({"added unit" if ng.kind=="block" else "end cap"})')
            if cg:desc.append(f'C: {cg.label} ({"added unit" if cg.kind=="block" else "end cap"})')
            if self._terminal_config.get('include_unmodified') and (ng or cg):
                desc.append('also search unmodified oligomers')
            self.terminal_summary_label.setText(' | '.join(desc) if desc else ('C-terminal amide; −NH₃/bond; no initiator' if self.input_mode_combo.currentIndex() in (6,7) else 'Standard free ends; no initiator'))
        except (ValueError,KeyError) as exc:
            self.terminal_summary_label.setText(f'Terminal configuration invalid: {exc}')

    def _configure_terminal_groups(self):
        """Two genuinely distinct options: another *unit* vs an end *delta*."""
        dialog=QtWidgets.QDialog(self)
        dialog.setWindowTitle('OligoHunter — terminal initiators and end caps')
        dialog.resize(550,460)
        main=QtWidgets.QVBoxLayout(dialog)
        amide_mode=self.input_mode_combo.currentIndex() in (6,7)
        explanation=QtWidgets.QLabel(
            ('For an amino-acid amide chain: an N-terminal acid initiator block forms a −H₂O bond, '
             'and a C-terminal free-amine block forms a −NH₃ bond. Existing caps are composition '
             'changes, not additional residues. The built-in methyl ester cap converts CONH₂ to COOMe. '
             if amide_mode else
             'A terminal building block adds one extra complete molecule and peptide bond (−H₂O). '
             'An end cap modifies the existing terminus without another condensation. ')
             + 'Choose at most one N-terminal and one C-terminal modifier.')
        explanation.setWordWrap(True);main.addWidget(explanation)
        groups={}
        for position,heading in [('N','N terminus / initiating block'),('C','C terminus / terminating block')]:
            area=QtWidgets.QGroupBox(heading);form=QtWidgets.QFormLayout(area)
            combo=ScrollSafeComboBox();combo.addItem('None (unmodified)', 'none')
            for key,group in terminal_catalogue(position).items():
                human=(f'Extra terminal residue; −{"H₂O" if position=="N" or not amide_mode else "NH₃"}'
                       if group.kind=='block' else 'End cap; formula delta')
                combo.addItem(f'{group.name} — {human}',key)
            combo.addItem(f'Custom full terminal building block (−{"H₂O" if position=="N" or not amide_mode else "NH₃"})', 'custom_block')
            combo.addItem('Custom additive end cap (no H₂O loss)', 'custom_cap')
            prior=dict(self._terminal_config.get(position) or {})
            ix=combo.findData(prior.get('key','none'))
            combo.setCurrentIndex(max(ix,0))
            custom_name=QtWidgets.QLineEdit(str(prior.get('name','')))
            custom_label=QtWidgets.QLineEdit(str(prior.get('label','')))
            custom_formula=QtWidgets.QLineEdit(str(prior.get('formula','')))
            custom_formula.setPlaceholderText('e.g. C5H7NO3; full group or additive delta')
            custom_mass=ScrollSafeDoubleSpinBox();custom_mass.setDecimals(6)
            custom_mass.setRange(0,1e6);custom_mass.setValue(float(prior.get('mass',0)))
            custom_mass.setSpecialValueText('calculate from formula')
            custom_mass.setToolTip('For mass-only groups, enter exact neutral mass in Da; isotope matching is unavailable.')
            form.addRow('Selection',combo)
            form.addRow('Custom name',custom_name)
            form.addRow('Custom plot label',custom_label)
            form.addRow('Custom formula',custom_formula)
            form.addRow('Custom exact mass (Da)',custom_mass)
            def toggle(_=None,c=combo,fields=(custom_name,custom_label,custom_formula,custom_mass)):
                active=str(c.currentData()).startswith('custom_')
                for w in fields:w.setEnabled(active)
            combo.currentIndexChanged.connect(toggle);toggle()
            main.addWidget(area)
            groups[position]=(combo,custom_name,custom_label,custom_formula,custom_mass)
        also=QtWidgets.QCheckBox('Also search without end modifiers (same monomer chemistry)' if amide_mode else 'Also search the unmodified oligomer series')
        also.setChecked(bool(self._terminal_config.get('include_unmodified',False)))
        main.addWidget(also)
        note=QtWidgets.QLabel(
            ('Example: pGlu–Ala₂–NH₂ retains the C-terminal amide and adds a pGlu residue. '
             'Amide exchange and acid initiation lose different neutral molecules. ' if amide_mode else
             'Example: pGlu–Ala₂ contains two alanine units PLUS one pGlu end residue. '
             'Ac–Ala₂ is an acetylated di-alanine. ')
            + 'Confirm the proposed functional groups and coupling chemistry independently.')
        note.setWordWrap(True);main.addWidget(note)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok|QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        main.addWidget(buttons)
        buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject)
        if dialog.exec()!=QtWidgets.QDialog.DialogCode.Accepted:return
        config={'include_unmodified':also.isChecked()}
        for position,(choice,name,label,formula,mass) in groups.items():
            config[position]={'key':choice.currentData(), 'name':name.text().strip(),
                              'label':label.text().strip(),'formula':formula.text().strip(),
                              'mass':mass.value()}
        old=self._terminal_config
        self._terminal_config=config
        try:
            self._selected_terminal_group('N');self._selected_terminal_group('C')
        except Exception as exc:
            self._terminal_config=old
            self._show_error(exc)
            return
        self._update_terminal_summary()
        if hasattr(self,'_mark_session_dirty'):self._mark_session_dirty()

    def _run_oligohunter(self):
        if self.spectrum is None or self.channel is None:return
        try:
            if self.nmin_spin.value()>self.nmax_spin.value():raise ValueError("Minimum n/length cannot exceed maximum")
            nterm=self._selected_terminal_group('N')
            cterm=self._selected_terminal_group('C')
            include_bare=bool(self._terminal_config.get('include_unmodified',False))
            amide_mode=self.input_mode_combo.currentIndex() in (6,7)
            bond_loss="NH3" if amide_mode else "H2O"
            if self.input_mode_combo.currentIndex() in (5,7):
                comps=(mixed_amide_composition_molecules if amide_mode else mixed_composition_molecules)(
                    self._selected_mix_codes(),self.nmin_spin.value(),self.nmax_spin.value())
                if len(comps)>5000:raise ValueError(f"This selection generates {len(comps)} compositions. Reduce the amino-acid set or maximum length (limit 5000).")
                targets=[]
                for length,label,mol,seq_count in comps:
                    base=SearchTarget(label=label,neutral_mass=mol.exact_mass,formula=mol.formula,
                                      n=length,composition=label,possible_sequences=seq_count,
                                      total_residues=length)
                    modified=nterm is not None or cterm is not None
                    if modified:
                        targets.append(add_terminals_to_target(base,n_terminal=nterm,c_terminal=cterm,bond_loss_formula=bond_loss))
                    if not modified or include_bare:
                        targets.append(base)
                if len(targets)>5000:
                    raise ValueError(f'This search generates {len(targets)} targets; reduce the AA set or chain range (limit 5000).')
                result=search_targets(self.spectrum,self.channel,targets,polarity=self.channel.polarity,charge=self.charge_spin.value(),tolerance=self.tolerance_spin.value(),tolerance_unit=self.tolerance_unit_combo.currentText(),isotope_matching=self.isotope_check.isChecked(),isotope_max_index=self.isotope_max_spin.value(),search_mode=("mixed amino-acid amide terminal compositions" if (nterm or cterm) else "mixed amino-acid amide compositions") if amide_mode else ("mixed amino-acid terminal compositions" if nterm or cterm else "mixed amino-acid compositions"),monomer_name="Mixed amino-acid amides" if amide_mode else "Mixed AA composition",n_min=self.nmin_spin.value(),n_max=self.nmax_spin.value(),bond_loss_formula=bond_loss)
                if amide_mode:
                    result.bond_loss_formula="NH3"
                    result.bond_loss_mass=AMMONIA_MASS
                    result.settings.update({"monomer_chemistry":"alpha-amino acid carboxamides (CONH2)",
                        "condensation_loss_formula":"NH3",
                        "condensation_loss_exact_mass":f"{AMMONIA_MASS:.9f}"})
            else:
                mol=self._resolve_regular_molecule(); self._show_molecule_summary(mol)
                result=run_oligohunter(self.spectrum,self.channel,monomer_mass=mol.exact_mass,monomer_formula=mol.formula,monomer_name=mol.name,n_min=self.nmin_spin.value(),n_max=self.nmax_spin.value(),polarity=self.channel.polarity,charge=self.charge_spin.value(),tolerance=self.tolerance_spin.value(),tolerance_unit=self.tolerance_unit_combo.currentText(),isotope_matching=self.isotope_check.isChecked(),isotope_max_index=self.isotope_max_spin.value(),n_terminal=nterm,c_terminal=cterm,
                                       include_unmodified=include_bare,bond_loss_formula=bond_loss)
                result.settings["molecule_source"]=mol.source
            if nterm or cterm:
                import json
                result.settings['terminal_config']=json.dumps(self._terminal_config,sort_keys=True)
                result.settings['terminal_length_definition']='n counts repeat units only; terminal building blocks add one residue each'
            self.oligo_result=result; self._show_dataframe(result.dataframe()); self.export_results_btn.setEnabled(True); self.tabs.setCurrentWidget(self.results_page); self.statusBar().showMessage(f"OligoHunter completed: {len(result.hits)} targets, ±{result.tolerance:g} {result.tolerance_unit}")
        except Exception as exc:self._show_error(exc)

    def _result_preset_columns(self,name):
        terminal_info=(['n_terminal','c_terminal','total_residues','formula']
            if self.oligo_result is not None and any(
                h.n_terminal is not None or h.c_terminal is not None for h in self.oligo_result.hits)
            else [])
        presets={
            "Basic":["target","n",*terminal_info,"expected_mz","observed_mz","relative_intensity","status"],
            "Quantitation":["target","n","expected_mz","observed_mz","intensity","window_sum","relative_intensity","persistence_pct","local_background","signal_to_background","status","evidence_basis"],
            "Isotope":["target","n","formula","expected_mz","observed_mz","error_ppm","relative_intensity","isotope_support","isotope_score","isotope_peaks_matched","isotope_note","status"],
            "Full":list(self._result_raw_columns),
        }
        return [c for c in presets.get(name,[]) if c in self._result_raw_columns]

    def _show_dataframe(self,df):
        self._results_df=df.copy(); self._result_raw_columns=list(df.columns)
        display=df.copy(); display.columns=[c.replace("_"," ").title() for c in display.columns]
        self.results_table.blockSignals(True); self.results_table.clear(); self.results_table.setRowCount(len(display)); self.results_table.setColumnCount(len(display.columns)); self.results_table.setHorizontalHeaderLabels(list(display.columns))
        for r in range(len(display)):
            for c,col in enumerate(display.columns):
                value=display.iloc[r,c]; text="—" if pd.isna(value) else (f"{value:.6g}" if isinstance(value,(float,np.floating)) else str(value)); self.results_table.setItem(r,c,QtWidgets.QTableWidgetItem(text))
        self.results_table.resizeColumnsToContents(); self.results_table.blockSignals(False)
        tips={"Relative Intensity":"Normalized to the strongest target-window peak in this search; not percent composition.","Persistence Pct":"Percent of raw scans with positive signal in the target window; unavailable for pre-aggregated CSV spectra.","Signal To Background":"Target peak intensity divided by local median background.","Isotope Support":"Optional formula-based supporting evidence; never a required identification gate.","Isotope Score":"Agreement of observed M+1/M+2… ratios with the theoretical formula envelope; supporting evidence only.","Possible Sequences":"Number of ordered amino-acid sequences that share this MS1 composition.","N Terminal":"Optional N-terminal initiator or end cap; see analysis settings for its formula and coupling rule.","C Terminal":"Optional C-terminal building block or ester cap; see analysis settings for its formula and coupling rule.","Total Residues":"Total molecule-derived residues; n counts only the repeated base units, excluding terminal starter blocks.","Status":"Mass-window evidence class only; not chemical identification.","Evidence Basis":"Exact row-specific reason for the mass-window evidence class."}
        for col,label in enumerate(display.columns):
            item=self.results_table.horizontalHeaderItem(col)
            if item is not None and label in tips:item.setToolTip(tips[label])
        for name,width in (("Evidence Basis",430),("Isotope Note",430)):
            if name in display.columns:self.results_table.setColumnWidth(list(display.columns).index(name),width)
        self._visible_result_columns=set(self._result_preset_columns("Basic")); self.column_preset_combo.blockSignals(True); self.column_preset_combo.setCurrentText("Basic"); self.column_preset_combo.blockSignals(False); self._apply_result_column_visibility()

    def _apply_result_column_visibility(self):
        if not self._result_raw_columns:return
        for i,name in enumerate(self._result_raw_columns):self.results_table.setColumnHidden(i,name not in self._visible_result_columns)

    def _apply_column_preset(self,name):
        if not self._result_raw_columns or name=="Custom":return
        self._visible_result_columns=set(self._result_preset_columns(name)); self._apply_result_column_visibility()

    def _choose_result_columns(self):
        if not self._result_raw_columns:return
        dlg=QtWidgets.QDialog(self); dlg.setWindowTitle("Choose OligoHunter table columns"); dlg.resize(430,560); v=QtWidgets.QVBoxLayout(dlg); lst=QtWidgets.QListWidget(); v.addWidget(lst,1)
        for col in self._result_raw_columns:
            item=QtWidgets.QListWidgetItem(col.replace("_"," ").title()); item.setData(QtCore.Qt.ItemDataRole.UserRole,col); item.setFlags(item.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable); item.setCheckState(QtCore.Qt.CheckState.Checked if col in self._visible_result_columns else QtCore.Qt.CheckState.Unchecked); lst.addItem(item)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok|QtWidgets.QDialogButtonBox.StandardButton.Cancel); buttons.accepted.connect(dlg.accept); buttons.rejected.connect(dlg.reject); v.addWidget(buttons)
        if dlg.exec()!=QtWidgets.QDialog.DialogCode.Accepted:return
        chosen={lst.item(i).data(QtCore.Qt.ItemDataRole.UserRole) for i in range(lst.count()) if lst.item(i).checkState()==QtCore.Qt.CheckState.Checked}
        if not chosen:QtWidgets.QMessageBox.information(self,"OligoHunter columns","At least one column must remain visible.");return
        self._visible_result_columns=chosen; self.column_preset_combo.blockSignals(True); self.column_preset_combo.setCurrentText("Custom"); self.column_preset_combo.blockSignals(False); self._apply_result_column_visibility()

    def _highlight_selected_oligomer(self):
        if self.oligo_result is None:return
        rows=self.results_table.selectionModel().selectedRows()
        if not rows:self._set_highlight(None);return
        idx=rows[0].row()
        if 0<=idx<len(self.oligo_result.hits):self._set_highlight(self.oligo_result.hits[idx].expected_mz)

    def _annotate_selected_oligomers(self):
        if self.oligo_result is None or self.spectrum is None:return
        rows=sorted({r.row() for r in self.results_table.selectionModel().selectedRows()})
        added=0
        for idx in rows:
            if not (0<=idx<len(self.oligo_result.hits)):continue
            hit=self.oligo_result.hits[idx]
            if hit.observed_mz is None or hit.intensity<=0:continue
            ann=PeakAnnotation(mz=float(hit.observed_mz),intensity=float(hit.intensity),label=(oligomer_display_label(self.oligo_result.monomer_name, hit.n, fallback=hit.target)
                   if hit.n is not None and self.oligo_result.search_mode == "oligomer series"
                   else str(hit.target)),assignment=f"OligoHunter: {hit.status}",notes=hit.evidence_basis,source_key=self._current_annotation_source(),marker=self.ms_marker_style_combo.currentData())
            self._add_annotation_object(ann,refresh=False); added+=1
        self._refresh_annotation_table(); self._redraw_annotations(); self.statusBar().showMessage(f"Added {added} OligoHunter peak annotation(s)")

    def _export_results(self):
        if self.oligo_result is None:return
        default=self._export_default_file(self._plot_export_basename(result=True), ".xlsx")
        path,selected_filter=QtWidgets.QFileDialog.getSaveFileName(
            self,"Export OligoHunter results + interpretation",default,
            "Excel workbook (*.xlsx);;CSV + legend sidecar (*.csv)")
        if not path:return
        try:
            columns=[c for c in self._result_raw_columns if c in self._visible_result_columns] if self.export_visible_check.isChecked() else None
            path=normalized_save_path(path,selected_filter,(".xlsx",".csv"))
            written=export_oligohunter(self.oligo_result,path,columns=columns)
            self._remember_export_directory(path)
            self.statusBar().showMessage("Saved "+", ".join(str(p) for p in written))
        except Exception as exc:self._show_error(exc)

    # ---------- Compact MS annotation workspace and bulk marker styling ----------
    def _set_lower_panel_visible(self, visible):
        self.tabs.setVisible(bool(visible))
        self.lower_panel_btn.setText("Hide details" if visible else "Show details")
        self._mark_session_dirty()

    def _ms_marker_default_changed(self, *_args):
        self._mark_session_dirty()

    def _apply_ms_marker_style(self, *, selected_only=False):
        if self.data_mode != "MS" or self.injection is None:
            self.statusBar().showMessage("Select an MS run first.", 6000)
            return
        marker = self.ms_marker_style_combo.currentData()
        ids = None
        if selected_only:
            ids = {ann.annotation_id for index in self.annotation_table.selectionModel().selectedRows()
                   if (ann := self._annotation_for_row(index.row())) is not None}
            if not ids:
                self.statusBar().showMessage("Select one or more annotation rows first.", 6000)
                return
        changed = apply_marker_style(self.annotations, self._current_annotation_source(),
                                     marker, selected_ids=ids)
        self._refresh_annotation_table()
        self._redraw_annotations()
        if changed:
            self._mark_session_dirty()
        self.statusBar().showMessage(f"Applied {marker} marker to {changed} annotation(s) in the current run.", 8000)

    # ---------- Persistent peak annotations ----------
    def _current_annotation_source(self):
        if self.data_mode!="MS" or self.injection is None or self.channel is None:return ""
        src=str(self.sequence.source) if self.sequence is not None else str(self.injection.path)
        return f"{src}|{self.injection.name}|{self.channel.polarity}"

    def _defined_for_row(self,row):
        item=self.defined_peak_table.item(row,0);pid=item.data(QtCore.Qt.ItemDataRole.UserRole) if item else None
        return next((p for p in self.defined_peaks if p.peak_id==pid),None)

    def _add_defined_peak(self,mz,intensity):
        key=self._current_annotation_source()
        existing=next((p for p in self.defined_peaks if p.source_key==key and abs(p.mz-float(mz))<=1e-8),None)
        if existing is None:self.defined_peaks.append(DefinedPeak(float(mz),float(intensity),source_key=key))
        else:existing.selected=True;existing.visible=True
        self._refresh_defined_peak_table();self._redraw_defined_peaks();self.tabs.setCurrentWidget(self.annotation_page); self.ms_annotation_sections.setCurrentIndex(2)

    def _define_peak_by_dialog(self):
        if self.data_mode!="MS" or self.spectrum is None:return
        value,ok=QtWidgets.QInputDialog.getDouble(self,"Define peak","Approximate m/z",float(np.median(self.spectrum.mz)),float(self.spectrum.mz.min()),float(self.spectrum.mz.max()),5)
        if not ok:return
        try:
            mz,inten=nearest_peak(self.spectrum.mz,self.spectrum.intensity,value,half_window=max((self.spectrum.mz.max()-self.spectrum.mz.min())/10000.0,0.01));self._add_defined_peak(mz,inten)
        except Exception as exc:self._show_error(exc)

    def _refresh_defined_peak_table(self):
        shown=[p for p in self.defined_peaks if p.source_key==self._current_annotation_source()]
        self.defined_peak_table.blockSignals(True);self.defined_peak_table.setRowCount(len(shown))
        for r,peak in enumerate(shown):
            sel=QtWidgets.QTableWidgetItem();sel.setFlags(sel.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);sel.setCheckState(QtCore.Qt.CheckState.Checked if peak.selected else QtCore.Qt.CheckState.Unchecked);sel.setData(QtCore.Qt.ItemDataRole.UserRole,peak.peak_id);self.defined_peak_table.setItem(r,0,sel)
            mz=QtWidgets.QTableWidgetItem(f"{peak.mz:.6f}");mz.setFlags(mz.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.defined_peak_table.setItem(r,1,mz)
            inten=QtWidgets.QTableWidgetItem(f"{peak.intensity:.6g}");inten.setFlags(inten.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.defined_peak_table.setItem(r,2,inten)
            vis=QtWidgets.QTableWidgetItem();vis.setFlags(vis.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);vis.setCheckState(QtCore.Qt.CheckState.Checked if peak.visible else QtCore.Qt.CheckState.Unchecked);self.defined_peak_table.setItem(r,3,vis)
        self.defined_peak_table.resizeColumnsToContents();self.defined_peak_table.blockSignals(False)

    def _defined_peak_item_changed(self,item):
        peak=self._defined_for_row(item.row())
        if peak is None:return
        peak.selected=self.defined_peak_table.item(item.row(),0).checkState()==QtCore.Qt.CheckState.Checked
        peak.visible=self.defined_peak_table.item(item.row(),3).checkState()==QtCore.Qt.CheckState.Checked
        self._redraw_defined_peaks()

    def _remove_selected_defined_peaks(self):
        rows=sorted({i.row() for i in self.defined_peak_table.selectionModel().selectedRows()},reverse=True)
        for row in rows:
            peak=self._defined_for_row(row)
            if peak in self.defined_peaks:self.defined_peaks.remove(peak)
        self._refresh_defined_peak_table();self._redraw_defined_peaks()

    def _clear_defined_peaks(self):
        key=self._current_annotation_source();self.defined_peaks=[p for p in self.defined_peaks if p.source_key!=key];self._refresh_defined_peak_table();self._redraw_defined_peaks()

    def _annotate_selected_defined_peaks(self):
        peaks=[p for p in self.defined_peaks if p.source_key==self._current_annotation_source() and p.selected]
        if not peaks:
            rows={i.row() for i in self.defined_peak_table.selectionModel().selectedRows()}
            peaks=[self._defined_for_row(r) for r in rows];peaks=[p for p in peaks if p is not None]
        if not peaks:return
        if len(peaks)==1:
            ann=self._annotation_dialog(peaks[0].mz,peaks[0].intensity)
            if ann is not None:self._add_annotation_object(ann)
            return
        prefix,ok=QtWidgets.QInputDialog.getText(self,"Annotate selected peaks","Label prefix (optional; m/z is appended when blank):")
        if not ok:return
        for i,peak in enumerate(peaks,1):
            label=(f"{prefix.strip()} {i}".strip() if prefix.strip() else f"m/z {peak.mz:.4f}")
            self._add_annotation_object(PeakAnnotation(peak.mz,peak.intensity,label=label,source_key=self._current_annotation_source(),marker=self.ms_marker_style_combo.currentData()),refresh=False)
        self._refresh_annotation_table();self._redraw_annotations()

    def _redraw_defined_peaks(self):
        for item in list(self._defined_peak_graphics.values()):
            try:self.plot.removeItem(item)
            except Exception:pass
        self._defined_peak_graphics.clear()
        if self.data_mode!="MS" or self.spectrum is None or self.overlay_active:return
        key=self._current_annotation_source()
        for peak in self.defined_peaks:
            if peak.source_key!=key or not peak.visible:continue
            y=peak.intensity
            if self.plot_settings.log_y:y=float(np.log10(max(y,1.0)))
            brush="#E45756" if peak.selected else "#54A24B"
            item=pg.ScatterPlotItem([peak.mz],[y],size=10,pen=pg.mkPen(brush,width=1.2),brush=pg.mkBrush(255,255,255,160),symbol="o")
            self.plot.addItem(item);self._defined_peak_graphics[peak.peak_id]=item

    def _annotation_dialog(self,mz,intensity,existing=None):
        dlg=QtWidgets.QDialog(self);dlg.setWindowTitle("MS peak annotation");form=QtWidgets.QFormLayout(dlg)
        mz_label=QtWidgets.QLabel(f"{mz:.6f}");inten_label=QtWidgets.QLabel(f"{intensity:.6g}")
        label=QtWidgets.QLineEdit(existing.label if existing else "");assignment=QtWidgets.QLineEdit(existing.assignment if existing else "");notes=QtWidgets.QPlainTextEdit(existing.notes if existing else "");notes.setMaximumHeight(80)
        marker=ScrollSafeComboBox();marker.addItems(["line","circle","none"]);marker.setCurrentText(existing.marker if existing else self.ms_marker_style_combo.currentData())
        label_x=QtWidgets.QLineEdit("" if existing is None or existing.label_x is None else f"{existing.label_x:g}");label_y=QtWidgets.QLineEdit("" if existing is None or existing.label_y is None else f"{existing.label_y:g}");label_x.setPlaceholderText("auto");label_y.setPlaceholderText("auto")
        color=(existing.color if existing else "#D62728");color_btn=QtWidgets.QPushButton(color);chosen={"value":color}
        def pick():
            c=QtWidgets.QColorDialog.getColor(QtGui.QColor(chosen["value"]),dlg)
            if c.isValid():chosen["value"]=c.name();color_btn.setText(c.name())
        color_btn.clicked.connect(pick);form.addRow("m/z",mz_label);form.addRow("Intensity",inten_label);form.addRow("Label",label);form.addRow("Assignment",assignment);form.addRow("Notes",notes);form.addRow("Peak marker",marker);form.addRow("Label X (data coord)",label_x);form.addRow("Label Y (data coord)",label_y);form.addRow("Color",color_btn)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok|QtWidgets.QDialogButtonBox.StandardButton.Cancel);buttons.accepted.connect(dlg.accept);buttons.rejected.connect(dlg.reject);form.addRow(buttons)
        if dlg.exec()!=QtWidgets.QDialog.DialogCode.Accepted:return None
        def opt_float(widget):
            txt=widget.text().strip()
            return None if not txt else float(txt)
        try:lx=opt_float(label_x);ly=opt_float(label_y)
        except ValueError:raise ValueError("Label X/Y must be numeric or blank for automatic placement")
        return PeakAnnotation(mz=float(mz),intensity=float(intensity),label=label.text().strip(),assignment=assignment.text().strip(),notes=notes.toPlainText().strip(),color=chosen["value"],source_key=(existing.source_key if existing else self._current_annotation_source()),visible=True,label_visible=True,label_x=lx,label_y=ly,marker=marker.currentText(),annotation_id=(existing.annotation_id if existing else PeakAnnotation(float(mz),float(intensity)).annotation_id))

    def _plot_mouse_clicked(self,ev):
        if self.data_mode!="MS" or self.spectrum is None or self.overlay_active:return
        try:mods=QtWidgets.QApplication.keyboardModifiers()
        except Exception:return
        if not (mods & QtCore.Qt.KeyboardModifier.ControlModifier):return
        try:
            point=self.view_box.mapSceneToView(ev.scenePos());target=float(point.x());xr=self.view_box.viewRange()[0];half=max((xr[1]-xr[0])/200.0,0.01);mz,inten=nearest_peak(self.spectrum.mz,self.spectrum.intensity,target,half_window=half)
            self._add_defined_peak(mz,inten)
        except Exception as exc:self._show_error(exc);return
        try:ev.accept()
        except Exception:pass

    def _add_annotation_by_dialog(self):
        if self.data_mode!="MS" or self.spectrum is None:return
        value,ok=QtWidgets.QInputDialog.getDouble(self,"Annotate peak","Approximate m/z",float(np.median(self.spectrum.mz)),float(self.spectrum.mz.min()),float(self.spectrum.mz.max()),5)
        if not ok:return
        try:
            mz,inten=nearest_peak(self.spectrum.mz,self.spectrum.intensity,value,half_window=max((self.spectrum.mz.max()-self.spectrum.mz.min())/10000.0,0.01)); ann=self._annotation_dialog(mz,inten)
            if ann is not None:self._add_annotation_object(ann)
        except Exception as exc:self._show_error(exc)

    def _add_annotation_object(self,ann,*,refresh=True):
        duplicate=next((i for i,a in enumerate(self.annotations) if abs(a.mz-ann.mz)<=1e-8 and a.label==ann.label),None)
        if duplicate is None:self.annotations.append(ann)
        else:self.annotations[duplicate]=ann
        if refresh:self._refresh_annotation_table(); self._redraw_annotations()

    def _refresh_annotation_table(self):
        shown=[a for a in self.annotations if a.source_key==self._current_annotation_source()]
        self.annotation_table.blockSignals(True); self.annotation_table.setRowCount(len(shown))
        for r,ann in enumerate(shown):
            visible=QtWidgets.QTableWidgetItem(); visible.setFlags(visible.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable); visible.setCheckState(QtCore.Qt.CheckState.Checked if ann.visible else QtCore.Qt.CheckState.Unchecked); visible.setData(QtCore.Qt.ItemDataRole.UserRole,ann.annotation_id); self.annotation_table.setItem(r,0,visible)
            self.annotation_table.setItem(r,1,QtWidgets.QTableWidgetItem(ann.label)); mz=QtWidgets.QTableWidgetItem(f"{ann.mz:.6f}"); mz.setFlags(mz.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable); self.annotation_table.setItem(r,2,mz); inten=QtWidgets.QTableWidgetItem(f"{ann.intensity:.6g}"); inten.setFlags(inten.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable); self.annotation_table.setItem(r,3,inten)
            self.annotation_table.setItem(r,4,QtWidgets.QTableWidgetItem(ann.assignment)); self.annotation_table.setItem(r,5,QtWidgets.QTableWidgetItem(ann.notes))
            labelvis=QtWidgets.QTableWidgetItem(); labelvis.setFlags(labelvis.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable); labelvis.setCheckState(QtCore.Qt.CheckState.Checked if ann.label_visible else QtCore.Qt.CheckState.Unchecked); self.annotation_table.setItem(r,6,labelvis)
            self.annotation_table.setItem(r,7,QtWidgets.QTableWidgetItem(ann.marker))
            color=QtWidgets.QTableWidgetItem(ann.color); color.setBackground(QtGui.QColor(ann.color)); self.annotation_table.setItem(r,8,color)
        self.annotation_table.resizeColumnsToContents(); self.annotation_table.setColumnWidth(5,260); self.annotation_table.blockSignals(False)

    def _annotation_for_row(self,row):
        item=self.annotation_table.item(row,0); aid=item.data(QtCore.Qt.ItemDataRole.UserRole) if item else None
        return next((a for a in self.annotations if a.annotation_id==aid),None)

    def _annotation_item_changed(self,item):
        ann=self._annotation_for_row(item.row())
        if ann is None:return
        row=item.row(); ann.visible=self.annotation_table.item(row,0).checkState()==QtCore.Qt.CheckState.Checked; ann.label=self.annotation_table.item(row,1).text(); ann.assignment=self.annotation_table.item(row,4).text(); ann.notes=self.annotation_table.item(row,5).text(); ann.label_visible=self.annotation_table.item(row,6).checkState()==QtCore.Qt.CheckState.Checked; marker=self.annotation_table.item(row,7).text().strip(); ann.marker=marker if marker in {"line","circle","none"} else ann.marker; self._redraw_annotations()

    def _annotation_cell_double_clicked(self,row,col):
        if col!=8:return
        ann=self._annotation_for_row(row)
        if ann is None:return
        c=QtWidgets.QColorDialog.getColor(QtGui.QColor(ann.color),self)
        if c.isValid():ann.color=c.name(); self._refresh_annotation_table(); self._redraw_annotations()

    def _edit_selected_annotation(self):
        rows=self.annotation_table.selectionModel().selectedRows()
        if not rows:return
        ann=self._annotation_for_row(rows[0].row())
        if ann is None:return
        updated=self._annotation_dialog(ann.mz,ann.intensity,existing=ann)
        if updated is not None:self._add_annotation_object(updated)

    def _remove_selected_annotations(self):
        rows=sorted({i.row() for i in self.annotation_table.selectionModel().selectedRows()},reverse=True)
        for row in rows:
            ann=self._annotation_for_row(row)
            if ann in self.annotations:self.annotations.remove(ann)
        self._refresh_annotation_table(); self._redraw_annotations()

    def _clear_annotations(self):
        key=self._current_annotation_source(); self.annotations=[a for a in self.annotations if a.source_key!=key]; self._refresh_annotation_table(); self._redraw_annotations()

    def _redraw_annotations(self):
        for stem in list(self._annotation_callout_stems.values()):
            try:self.plot.removeItem(stem)
            except Exception:pass
        self._annotation_callout_stems.clear()
        for marker,text in list(self._annotation_graphics.values()):
            if marker is not None:
                try:self.plot.removeItem(marker)
                except Exception:pass
            if text is not None:
                try:self.plot.removeItem(text)
                except Exception:pass
        self._annotation_graphics.clear()
        if self.data_mode!="MS" or self.spectrum is None or self.overlay_active:return
        key=self._current_annotation_source()
        for ann in self.annotations:
            if ann.source_key!=key or not ann.visible:continue
            marker_item=None
            if ann.marker=="line":
                pen=pg.mkPen(ann.color,width=1.2,style=QtCore.Qt.PenStyle.DashLine);marker_item=pg.InfiniteLine(pos=ann.mz,angle=90,pen=pen,movable=False);self.plot.addItem(marker_item)
            elif ann.marker=="circle":
                y0=ann.intensity
                if self.plot_settings.log_y:y0=float(np.log10(max(y0,1.0)))
                marker_y=self._ms_offset_y(self.view_box,float(ann.mz),float(y0),16)
                marker_item=pg.ScatterPlotItem([ann.mz],[marker_y],size=11,
                    pen=pg.mkPen(ann.color,width=1.8),brush=pg.mkBrush(None),symbol="o")
                marker_item.setZValue(25);self.plot.addItem(marker_item,ignoreBounds=True)
            text=None
            if ann.label_visible:
                y=ann.intensity
                if self.plot_settings.log_y:y=float(np.log10(max(y,1.0)))
                x_pos=ann.mz if ann.label_x is None else ann.label_x;y_pos=y if ann.label_y is None else ann.label_y
                text=DraggableMSLabel(annotation_label(ann),color=ann.color,anchor=(0.5,1),
                    view_box=self.view_box,
                    moved=lambda x,y,done,aid=ann.annotation_id:self._annotation_label_dragged(aid,x,y,done),
                    enabled=lambda:self.drag_ms_annotations_check.isChecked(),
                    selected=lambda aid=ann.annotation_id:self._select_ms_annotation_item(aid))
                text.setPos(x_pos,y_pos);self.plot.addItem(text,ignoreBounds=True)
            self._annotation_graphics[ann.annotation_id]=(marker_item,text)
            # A movable text layer must remain linked even when its marker is
            # a vertical line or hidden, not just when it uses a circle.
            if ann.label_visible and ann.marker in {"circle","line","none"}:
                stem=pg.PlotCurveItem(pen=pg.mkPen(QtGui.QColor(ann.color),width=1.0))
                stem.setZValue(24);self.plot.addItem(stem,ignoreBounds=True)
                self._annotation_callout_stems[ann.annotation_id]=stem
        self._schedule_auto_peak_labels()

    # ---------- Chromatographic peak annotations ----------
    def _chrom_source_prefix(self):
        if self.injection is None:return ""
        src=str(self.sequence.source) if self.sequence is not None else str(self.injection.path)
        return f"{src}|{self.injection.name}|HPLC|"

    def _chrom_source_key(self,key,idx):
        return f"{self._chrom_source_prefix()}{key}|{int(idx)}"

    def _active_chrom_meta(self):
        if self.chrom_dataset is None:return None
        key=self.hplc_detector_combo.currentData();idx=self.hplc_channel_combo.currentData()
        if key is None or idx is None:return None
        try:return key,int(idx),self.chrom_dataset.trace(int(idx))
        except Exception:return None

    def _chrom_plot_for_source(self,source_key):
        if not self._hplc_plots:return None
        if len(self._hplc_plots)==1:return self._hplc_plots[0]
        for plot,(key,idx,_tr) in zip(self._hplc_plots,self._hplc_plot_meta):
            if self._chrom_source_key(key,idx)==source_key:return plot
        return None

    def _hplc_mouse_clicked(self,ev):
        if self.data_mode!="HPLC" or self.overlay_active:return
        try:mods=QtWidgets.QApplication.keyboardModifiers()
        except Exception:return
        if not (mods & QtCore.Qt.KeyboardModifier.ControlModifier):return
        meta=None;plot=None
        if len(self._hplc_plots)==1:
            plot=self._hplc_plots[0];meta=self._active_chrom_meta()
        else:
            for p,m in zip(self._hplc_plots,self._hplc_plot_meta):
                if p.sceneBoundingRect().contains(ev.scenePos()):plot=p;meta=m;break
        if plot is None or meta is None:return
        key,idx,tr=meta
        try:
            point=plot.getViewBox().mapSceneToView(ev.scenePos());target=float(point.x());xr=plot.getViewBox().viewRange()[0];half=max((xr[1]-xr[0])/120.0,1e-5)
            rt,signal=nearest_peak(tr.time_min,tr.signal,target,half_window=half)
            self._add_defined_chrom_peak(key,idx,tr,rt,signal)
            ev.accept()
        except Exception as exc:self._show_error(exc)

    def _add_defined_chrom_peak(self,key,idx,tr,rt,signal):
        source=self._chrom_source_key(key,idx);existing=next((p for p in self.chrom_defined_peaks if p.source_key==source and abs(p.rt_min-float(rt))<=1e-9),None)
        if existing is None:self.chrom_defined_peaks.append(DefinedChromatogramPeak(float(rt),float(signal),source_key=source,channel_label=tr.name))
        else:existing.selected=True;existing.visible=True
        self._refresh_chrom_defined_table();self._redraw_chromatogram_defined_peaks();self.tabs.setCurrentWidget(self.chrom_annotation_page)

    def _chrom_defined_for_row(self,row):
        item=self.chrom_defined_table.item(row,0);pid=item.data(QtCore.Qt.ItemDataRole.UserRole) if item else None
        return next((p for p in self.chrom_defined_peaks if p.peak_id==pid),None)

    def _refresh_chrom_defined_table(self):
        prefix=self._chrom_source_prefix();shown=[p for p in self.chrom_defined_peaks if p.source_key.startswith(prefix)] if prefix else []
        self.chrom_defined_table.blockSignals(True);self.chrom_defined_table.setRowCount(len(shown))
        for r,peak in enumerate(shown):
            sel=QtWidgets.QTableWidgetItem();sel.setFlags(sel.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);sel.setCheckState(QtCore.Qt.CheckState.Checked if peak.selected else QtCore.Qt.CheckState.Unchecked);sel.setData(QtCore.Qt.ItemDataRole.UserRole,peak.peak_id);self.chrom_defined_table.setItem(r,0,sel)
            rt=QtWidgets.QTableWidgetItem(f"{peak.rt_min:.5f}");rt.setFlags(rt.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.chrom_defined_table.setItem(r,1,rt)
            sig=QtWidgets.QTableWidgetItem(f"{peak.signal:.6g}");sig.setFlags(sig.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.chrom_defined_table.setItem(r,2,sig)
            ch=QtWidgets.QTableWidgetItem(peak.channel_label);ch.setFlags(ch.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.chrom_defined_table.setItem(r,3,ch)
            vis=QtWidgets.QTableWidgetItem();vis.setFlags(vis.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);vis.setCheckState(QtCore.Qt.CheckState.Checked if peak.visible else QtCore.Qt.CheckState.Unchecked);self.chrom_defined_table.setItem(r,4,vis)
        self.chrom_defined_table.resizeColumnsToContents();self.chrom_defined_table.setColumnWidth(3,280);self.chrom_defined_table.blockSignals(False)

    def _chrom_defined_item_changed(self,item):
        peak=self._chrom_defined_for_row(item.row())
        if peak is None:return
        peak.selected=self.chrom_defined_table.item(item.row(),0).checkState()==QtCore.Qt.CheckState.Checked;peak.visible=self.chrom_defined_table.item(item.row(),4).checkState()==QtCore.Qt.CheckState.Checked;self._redraw_chromatogram_defined_peaks()

    def _define_chrom_peak_by_dialog(self):
        meta=self._active_chrom_meta()
        if self.data_mode!="HPLC" or meta is None:return
        key,idx,tr=meta;value,ok=QtWidgets.QInputDialog.getDouble(self,"Define LC peak","Approximate retention time (min)",float(np.median(tr.time_min)),float(tr.time_min.min()),float(tr.time_min.max()),5)
        if not ok:return
        try:
            rt,signal=nearest_peak(tr.time_min,tr.signal,value,half_window=max((tr.time_min.max()-tr.time_min.min())/1000.0,1e-5));self._add_defined_chrom_peak(key,idx,tr,rt,signal)
        except Exception as exc:self._show_error(exc)

    def _remove_selected_chrom_peaks(self):
        rows=sorted({i.row() for i in self.chrom_defined_table.selectionModel().selectedRows()},reverse=True)
        for row in rows:
            peak=self._chrom_defined_for_row(row)
            if peak in self.chrom_defined_peaks:self.chrom_defined_peaks.remove(peak)
        self._refresh_chrom_defined_table();self._redraw_chromatogram_defined_peaks()

    def _clear_chrom_defined_peaks(self):
        prefix=self._chrom_source_prefix();self.chrom_defined_peaks=[p for p in self.chrom_defined_peaks if not p.source_key.startswith(prefix)];self._refresh_chrom_defined_table();self._redraw_chromatogram_defined_peaks()

    def _chrom_annotation_dialog(self,rt,signal,source_key,channel_label,existing=None):
        dlg=QtWidgets.QDialog(self);dlg.setWindowTitle("LC peak annotation");form=QtWidgets.QFormLayout(dlg)
        label=QtWidgets.QLineEdit(existing.label if existing else "");assignment=QtWidgets.QLineEdit(existing.assignment if existing else "");notes=QtWidgets.QPlainTextEdit(existing.notes if existing else "");notes.setMaximumHeight(80)
        marker=ScrollSafeComboBox();marker.addItems(["line","circle","none"]);marker.setCurrentText(existing.marker if existing else "line")
        label_x=QtWidgets.QLineEdit("" if existing is None or existing.label_x is None else f"{existing.label_x:g}");label_y=QtWidgets.QLineEdit("" if existing is None or existing.label_y is None else f"{existing.label_y:g}");label_x.setPlaceholderText("auto");label_y.setPlaceholderText("auto")
        color=existing.color if existing else "#D62728";chosen={"value":color};color_btn=QtWidgets.QPushButton(color)
        def pick():
            c=QtWidgets.QColorDialog.getColor(QtGui.QColor(chosen["value"]),dlg)
            if c.isValid():chosen["value"]=c.name();color_btn.setText(c.name())
        color_btn.clicked.connect(pick);form.addRow("Retention time",QtWidgets.QLabel(f"{rt:.5f} min"));form.addRow("Signal",QtWidgets.QLabel(f"{signal:.6g}"));form.addRow("Channel",QtWidgets.QLabel(channel_label));form.addRow("Label",label);form.addRow("Assignment",assignment);form.addRow("Notes",notes);form.addRow("Peak marker",marker);form.addRow("Label X / RT",label_x);form.addRow("Label Y",label_y);form.addRow("Color",color_btn)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok|QtWidgets.QDialogButtonBox.StandardButton.Cancel);buttons.accepted.connect(dlg.accept);buttons.rejected.connect(dlg.reject);form.addRow(buttons)
        if dlg.exec()!=QtWidgets.QDialog.DialogCode.Accepted:return None
        def opt(w):
            text=w.text().strip();return None if not text else float(text)
        try:lx=opt(label_x);ly=opt(label_y)
        except ValueError:raise ValueError("Label coordinates must be numeric or blank")
        return ChromatogramAnnotation(float(rt),float(signal),label=label.text().strip(),assignment=assignment.text().strip(),notes=notes.toPlainText().strip(),color=chosen["value"],source_key=source_key,channel_label=channel_label,visible=True,label_visible=True,label_x=lx,label_y=ly,marker=marker.currentText(),annotation_id=(existing.annotation_id if existing else ChromatogramAnnotation(float(rt),float(signal)).annotation_id))

    def _add_chrom_annotation_object(self,ann,refresh=True):
        duplicate=next((i for i,a in enumerate(self.chrom_annotations) if a.source_key==ann.source_key and abs(a.rt_min-ann.rt_min)<=1e-9 and a.label==ann.label),None)
        if duplicate is None:self.chrom_annotations.append(ann)
        else:self.chrom_annotations[duplicate]=ann
        if refresh:self._refresh_chrom_annotation_table();self._redraw_chromatogram_annotations()

    def _annotate_selected_chrom_peaks(self):
        prefix=self._chrom_source_prefix();peaks=[p for p in self.chrom_defined_peaks if p.source_key.startswith(prefix) and p.selected]
        if not peaks:
            peaks=[self._chrom_defined_for_row(i.row()) for i in self.chrom_defined_table.selectionModel().selectedRows()];peaks=[p for p in peaks if p]
        if not peaks:return
        if len(peaks)==1:
            ann=self._chrom_annotation_dialog(peaks[0].rt_min,peaks[0].signal,peaks[0].source_key,peaks[0].channel_label)
            if ann:self._add_chrom_annotation_object(ann)
            return
        prefix_text,ok=QtWidgets.QInputDialog.getText(self,"Annotate selected LC peaks","Label prefix (optional):")
        if not ok:return
        for i,peak in enumerate(peaks,1):
            label=f"{prefix_text.strip()} {i}".strip() if prefix_text.strip() else f"RT {peak.rt_min:.3f} min"
            self._add_chrom_annotation_object(ChromatogramAnnotation(peak.rt_min,peak.signal,label=label,source_key=peak.source_key,channel_label=peak.channel_label),refresh=False)
        self._refresh_chrom_annotation_table();self._redraw_chromatogram_annotations()

    def _add_chrom_annotation_by_dialog(self):
        meta=self._active_chrom_meta()
        if self.data_mode!="HPLC" or meta is None:return
        key,idx,tr=meta;value,ok=QtWidgets.QInputDialog.getDouble(self,"Annotate LC peak","Approximate retention time (min)",float(np.median(tr.time_min)),float(tr.time_min.min()),float(tr.time_min.max()),5)
        if not ok:return
        try:
            rt,signal=nearest_peak(tr.time_min,tr.signal,value,half_window=max((tr.time_min.max()-tr.time_min.min())/1000.0,1e-5));ann=self._chrom_annotation_dialog(rt,signal,self._chrom_source_key(key,idx),tr.name)
            if ann:self._add_chrom_annotation_object(ann)
        except Exception as exc:self._show_error(exc)

    def _chrom_annotation_for_row(self,row):
        item=self.chrom_annotation_table.item(row,0);aid=item.data(QtCore.Qt.ItemDataRole.UserRole) if item else None
        return next((a for a in self.chrom_annotations if a.annotation_id==aid),None)

    def _refresh_chrom_annotation_table(self):
        prefix=self._chrom_source_prefix();shown=[a for a in self.chrom_annotations if a.source_key.startswith(prefix)] if prefix else []
        self.chrom_annotation_table.blockSignals(True);self.chrom_annotation_table.setRowCount(len(shown))
        for r,ann in enumerate(shown):
            visible=QtWidgets.QTableWidgetItem();visible.setFlags(visible.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);visible.setCheckState(QtCore.Qt.CheckState.Checked if ann.visible else QtCore.Qt.CheckState.Unchecked);visible.setData(QtCore.Qt.ItemDataRole.UserRole,ann.annotation_id);self.chrom_annotation_table.setItem(r,0,visible)
            self.chrom_annotation_table.setItem(r,1,QtWidgets.QTableWidgetItem(ann.label));rt=QtWidgets.QTableWidgetItem(f"{ann.rt_min:.5f}");rt.setFlags(rt.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.chrom_annotation_table.setItem(r,2,rt);sig=QtWidgets.QTableWidgetItem(f"{ann.signal:.6g}");sig.setFlags(sig.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.chrom_annotation_table.setItem(r,3,sig);ch=QtWidgets.QTableWidgetItem(ann.channel_label);ch.setFlags(ch.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.chrom_annotation_table.setItem(r,4,ch);self.chrom_annotation_table.setItem(r,5,QtWidgets.QTableWidgetItem(ann.assignment));self.chrom_annotation_table.setItem(r,6,QtWidgets.QTableWidgetItem(ann.notes))
            lv=QtWidgets.QTableWidgetItem();lv.setFlags(lv.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);lv.setCheckState(QtCore.Qt.CheckState.Checked if ann.label_visible else QtCore.Qt.CheckState.Unchecked);self.chrom_annotation_table.setItem(r,7,lv);self.chrom_annotation_table.setItem(r,8,QtWidgets.QTableWidgetItem(ann.marker));color=QtWidgets.QTableWidgetItem(ann.color);color.setBackground(QtGui.QColor(ann.color));self.chrom_annotation_table.setItem(r,9,color)
        self.chrom_annotation_table.resizeColumnsToContents();self.chrom_annotation_table.setColumnWidth(4,260);self.chrom_annotation_table.setColumnWidth(6,260);self.chrom_annotation_table.blockSignals(False)

    def _chrom_annotation_item_changed(self,item):
        ann=self._chrom_annotation_for_row(item.row())
        if ann is None:return
        r=item.row();ann.visible=self.chrom_annotation_table.item(r,0).checkState()==QtCore.Qt.CheckState.Checked;ann.label=self.chrom_annotation_table.item(r,1).text();ann.assignment=self.chrom_annotation_table.item(r,5).text();ann.notes=self.chrom_annotation_table.item(r,6).text();ann.label_visible=self.chrom_annotation_table.item(r,7).checkState()==QtCore.Qt.CheckState.Checked;marker=self.chrom_annotation_table.item(r,8).text().strip();ann.marker=marker if marker in {"line","circle","none"} else ann.marker;self._redraw_chromatogram_annotations()

    def _chrom_annotation_cell_double_clicked(self,row,col):
        if col!=9:return
        ann=self._chrom_annotation_for_row(row)
        if ann is None:return
        c=QtWidgets.QColorDialog.getColor(QtGui.QColor(ann.color),self)
        if c.isValid():ann.color=c.name();self._refresh_chrom_annotation_table();self._redraw_chromatogram_annotations()

    def _edit_selected_chrom_annotation(self):
        rows=self.chrom_annotation_table.selectionModel().selectedRows()
        if not rows:return
        ann=self._chrom_annotation_for_row(rows[0].row())
        if ann is None:return
        updated=self._chrom_annotation_dialog(ann.rt_min,ann.signal,ann.source_key,ann.channel_label,existing=ann)
        if updated:self._add_chrom_annotation_object(updated)

    def _remove_selected_chrom_annotations(self):
        rows=sorted({i.row() for i in self.chrom_annotation_table.selectionModel().selectedRows()},reverse=True)
        for row in rows:
            ann=self._chrom_annotation_for_row(row)
            if ann in self.chrom_annotations:self.chrom_annotations.remove(ann)
        self._refresh_chrom_annotation_table();self._redraw_chromatogram_annotations()

    def _clear_chrom_annotations(self):
        prefix=self._chrom_source_prefix();self.chrom_annotations=[a for a in self.chrom_annotations if not a.source_key.startswith(prefix)];self._refresh_chrom_annotation_table();self._redraw_chromatogram_annotations()

    def _redraw_chromatogram_defined_peaks(self):
        for item in list(self._chrom_defined_graphics.values()):
            try:
                plot=getattr(item,"_lc_plot",None)
                if plot is not None:plot.removeItem(item)
            except Exception:pass
        self._chrom_defined_graphics.clear()
        if self.data_mode!="HPLC" or self.overlay_active:return
        prefix=self._chrom_source_prefix()
        for peak in self.chrom_defined_peaks:
            if not peak.source_key.startswith(prefix) or not peak.visible:continue
            plot=self._chrom_plot_for_source(peak.source_key)
            if plot is None:continue
            brush="#E45756" if peak.selected else "#54A24B";item=pg.ScatterPlotItem([peak.rt_min],[peak.signal],size=10,pen=pg.mkPen(brush,width=1.2),brush=pg.mkBrush(255,255,255,160),symbol="o");item._lc_plot=plot;plot.addItem(item);self._chrom_defined_graphics[peak.peak_id]=item

    def _redraw_chromatogram_annotations(self):
        for marker,text in list(self._chrom_annotation_graphics.values()):
            for item in (marker,text):
                if item is None:continue
                try:
                    plot=getattr(item,"_lc_plot",None)
                    if plot is not None:plot.removeItem(item)
                except Exception:pass
        self._chrom_annotation_graphics.clear()
        if self.data_mode!="HPLC" or self.overlay_active:return
        prefix=self._chrom_source_prefix()
        for ann in self.chrom_annotations:
            if not ann.source_key.startswith(prefix) or not ann.visible:continue
            plot=self._chrom_plot_for_source(ann.source_key)
            if plot is None:continue
            marker=None
            if ann.marker=="line":marker=pg.InfiniteLine(pos=ann.rt_min,angle=90,pen=pg.mkPen(ann.color,width=1.1,style=QtCore.Qt.PenStyle.DashLine),movable=False);marker._lc_plot=plot;plot.addItem(marker)
            elif ann.marker=="circle":marker=pg.ScatterPlotItem([ann.rt_min],[ann.signal],size=11,pen=pg.mkPen(ann.color,width=1.8),brush=pg.mkBrush(QtGui.QColor(self.plot_settings.background_color)),symbol="o");marker._lc_plot=plot;plot.addItem(marker)
            text=None
            if ann.label_visible:
                label=(ann.label.strip() or ann.assignment.strip() or "Peak")+f"\n{ann.rt_min:.3f} min";text=pg.TextItem(label,color=ann.color,anchor=(0,1));text.setPos(ann.rt_min if ann.label_x is None else ann.label_x,ann.signal if ann.label_y is None else ann.label_y);text._lc_plot=plot;plot.addItem(text)
            self._chrom_annotation_graphics[ann.annotation_id]=(marker,text)

    # ---------- Overlay manager ----------
    def _next_overlay_color(self):
        palette=["#4C78A8","#F58518","#54A24B","#E45756","#72B7B2","#B279A2","#FF9DA6","#9D755D","#BAB0AC"]
        return palette[len(self.overlay_traces)%len(palette)]

    def _add_current_to_overlay(self):
        try:
            if self.data_mode=="MS" and self.spectrum is not None and self.injection is not None:
                name=f"{self.injection.sample_name} — {self.channel.polarity if self.channel else 'MS'}"; trace=OverlayTrace(name=name,kind="MS",x=self.spectrum.mz.copy(),y=self.spectrum.intensity.copy(),xlabel="m/z",ylabel="Intensity",color=self._next_overlay_color(),line_width=self.plot_settings.line_width,line_style=self.plot_settings.line_style,opacity=self.plot_settings.opacity,metadata={"sample":self.injection.sample_name})
            elif self.data_mode=="GENERAL" and self.general_traces:
                visible=[tr for tr in self.general_traces if tr.visible]
                if not visible:return
                tr=visible[0];trace=OverlayTrace(name=tr.name,kind="GENERAL",x=tr.x.copy(),y=tr.y.copy(),xlabel=tr.x_label,ylabel=tr.y_label,color=tr.color,line_width=tr.line_width,line_style=tr.line_style,opacity=tr.opacity,vertical_offset=tr.vertical_offset,metadata={"source":tr.source})
            elif self.data_mode=="HPLC" and self.chrom_trace is not None and self.injection is not None:
                name=f"{self.injection.sample_name} — {self.chrom_trace.name}"; trace=OverlayTrace(name=name,kind="HPLC",x=self.chrom_trace.time_min.copy(),y=self.chrom_trace.signal.copy(),xlabel="Retention time (min)",ylabel=self.chrom_trace.unit or "Detector response",color=self._next_overlay_color(),line_width=self.plot_settings.line_width,line_style=self.plot_settings.line_style,opacity=self.plot_settings.opacity,metadata={"sample":self.injection.sample_name,"detector":self.chrom_trace.detector,"channel":self.chrom_trace.channel_label})
            else:return
            self.overlay_traces.append(trace); self._refresh_overlay_table(); self.tabs.setCurrentWidget(self.overlay_page)
            self.statusBar().showMessage(f"Added '{trace.name}' to overlay manager")
        except Exception as exc:self._show_error(exc)

    def _refresh_overlay_table(self):
        self.overlay_table.blockSignals(True);self.overlay_table.setRowCount(len(self.overlay_traces))
        for r,t in enumerate(self.overlay_traces):
            vis=QtWidgets.QTableWidgetItem();vis.setFlags(vis.flags()|QtCore.Qt.ItemFlag.ItemIsUserCheckable);vis.setCheckState(QtCore.Qt.CheckState.Checked if t.visible else QtCore.Qt.CheckState.Unchecked);vis.setData(QtCore.Qt.ItemDataRole.UserRole,t.trace_id);self.overlay_table.setItem(r,0,vis)
            self.overlay_table.setItem(r,1,QtWidgets.QTableWidgetItem(t.name));typ=QtWidgets.QTableWidgetItem(t.kind);typ.setFlags(typ.flags()&~QtCore.Qt.ItemFlag.ItemIsEditable);self.overlay_table.setItem(r,2,typ)
            color=QtWidgets.QTableWidgetItem(t.color);color.setBackground(QtGui.QColor(t.color));self.overlay_table.setItem(r,3,color)
            self.overlay_table.setItem(r,4,QtWidgets.QTableWidgetItem(f"{t.line_width:g}"));self.overlay_table.setItem(r,5,QtWidgets.QTableWidgetItem(t.line_style));self.overlay_table.setItem(r,6,QtWidgets.QTableWidgetItem(f"{t.opacity:g}"));self.overlay_table.setItem(r,7,QtWidgets.QTableWidgetItem(f"{t.vertical_offset:g}"))
        self.overlay_table.resizeColumnsToContents();self.overlay_table.setColumnWidth(1,300);self.overlay_table.blockSignals(False)

    def _overlay_for_row(self,row):
        item=self.overlay_table.item(row,0);tid=item.data(QtCore.Qt.ItemDataRole.UserRole) if item else None
        return next((t for t in self.overlay_traces if t.trace_id==tid),None)

    def _overlay_item_changed(self,item):
        trace=self._overlay_for_row(item.row())
        if trace is None:return
        row=item.row();trace.visible=self.overlay_table.item(row,0).checkState()==QtCore.Qt.CheckState.Checked;trace.name=self.overlay_table.item(row,1).text()
        try:trace.line_width=max(0.1,float(self.overlay_table.item(row,4).text()))
        except Exception:pass
        style=self.overlay_table.item(row,5).text().strip()
        if style in {"Solid","Dash","Dot","Dash-dot"}:trace.line_style=style
        try:trace.opacity=min(1.0,max(0.0,float(self.overlay_table.item(row,6).text())))
        except Exception:pass
        try:trace.vertical_offset=float(self.overlay_table.item(row,7).text())
        except Exception:pass
        self._redraw_if_overlay()

    def _overlay_cell_double_clicked(self,row,col):
        if col!=3:return
        trace=self._overlay_for_row(row)
        if trace is None:return
        c=QtWidgets.QColorDialog.getColor(QtGui.QColor(trace.color),self)
        if c.isValid():trace.color=c.name();self._refresh_overlay_table();self._redraw_if_overlay()

    def _edit_selected_overlay_trace(self):
        rows=self.overlay_table.selectionModel().selectedRows()
        if not rows:return
        trace=self._overlay_for_row(rows[0].row())
        if trace is None:return
        dlg=QtWidgets.QDialog(self);dlg.setWindowTitle("Trace appearance");form=QtWidgets.QFormLayout(dlg)
        label=QtWidgets.QLineEdit(trace.name);width=ScrollSafeDoubleSpinBox();width.setRange(.1,12);width.setDecimals(2);width.setValue(trace.line_width)
        style=ScrollSafeComboBox();style.addItems(["Solid","Dash","Dot","Dash-dot"]);style.setCurrentText(trace.line_style)
        opacity=ScrollSafeDoubleSpinBox();opacity.setRange(0,1);opacity.setSingleStep(.05);opacity.setValue(trace.opacity)
        offset=ScrollSafeDoubleSpinBox();offset.setRange(-1e12,1e12);offset.setDecimals(4);offset.setValue(trace.vertical_offset)
        color_btn=QtWidgets.QPushButton(trace.color);chosen={"value":trace.color}
        def pick():
            c=QtWidgets.QColorDialog.getColor(QtGui.QColor(chosen["value"]),dlg)
            if c.isValid():chosen["value"]=c.name();color_btn.setText(c.name())
        color_btn.clicked.connect(pick);form.addRow("Label",label);form.addRow("Color",color_btn);form.addRow("Line width",width);form.addRow("Line style",style);form.addRow("Opacity",opacity);form.addRow("Own vertical offset",offset)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok|QtWidgets.QDialogButtonBox.StandardButton.Cancel);buttons.accepted.connect(dlg.accept);buttons.rejected.connect(dlg.reject);form.addRow(buttons)
        if dlg.exec()==QtWidgets.QDialog.DialogCode.Accepted:
            trace.name=label.text().strip() or trace.name;trace.color=chosen["value"];trace.line_width=width.value();trace.line_style=style.currentText();trace.opacity=opacity.value();trace.vertical_offset=offset.value();self._refresh_overlay_table();self._redraw_if_overlay()

    def _toggle_overlay(self,checked):
        self.overlay_active=bool(checked)
        self._refresh_export_buttons()
        if self.overlay_active:self._draw_overlay(reset_view=True)
        elif self.data_mode=="GENERAL":self._draw_general(reset_view=True)
        elif self.data_mode=="HPLC":self._draw_chromatogram(reset_view=True)
        else:self._draw_spectrum(reset_view=True)

    def _redraw_if_overlay(self,*_args):
        if self.overlay_active:self._draw_overlay(reset_view=False)

    def _remove_overlay_selected(self):
        rows=sorted({i.row() for i in self.overlay_table.selectionModel().selectedRows()},reverse=True)
        for row in rows:
            trace=self._overlay_for_row(row)
            if trace in self.overlay_traces:self.overlay_traces.remove(trace)
        self._refresh_overlay_table(); self._redraw_if_overlay()

    def _clear_overlay(self):
        self.overlay_traces.clear(); self._refresh_overlay_table(); self.overlay_active=False;self._refresh_export_buttons(); self.overlay_toggle_btn.blockSignals(True); self.overlay_toggle_btn.setChecked(False); self.overlay_toggle_btn.blockSignals(False)
        if self.data_mode=="GENERAL":self._draw_general(reset_view=True)
        elif self.data_mode=="HPLC":self._draw_chromatogram(reset_view=True)
        else:self._draw_spectrum(reset_view=True)

    def _edit_plot_settings(self):
        ps=self.plot_settings
        dlg=QtWidgets.QDialog(self);dlg.setWindowTitle("Plot editor");dlg.resize(620,560)
        outer=QtWidgets.QVBoxLayout(dlg);tabs=QtWidgets.QTabWidget();outer.addWidget(tabs,1)

        general=QtWidgets.QWidget();gf=QtWidgets.QFormLayout(general)
        title=QtWidgets.QLineEdit(ps.title);xlabel=QtWidgets.QLineEdit(ps.xlabel);ylabel=QtWidgets.QLineEdit(ps.ylabel)
        font=ScrollSafeSpinBox();font.setRange(6,36);font.setValue(ps.font_size);title_font=ScrollSafeSpinBox();title_font.setRange(6,40);title_font.setValue(ps.title_font_size);tick_font=ScrollSafeSpinBox();tick_font.setRange(6,30);tick_font.setValue(ps.tick_font_size)
        grid=QtWidgets.QCheckBox();grid.setChecked(ps.show_grid);logy=QtWidgets.QCheckBox();logy.setChecked(ps.log_y);logy.setEnabled(self.data_mode=="MS" and not self.overlay_active)
        gf.addRow("Title",title);gf.addRow("X label",xlabel);gf.addRow("Y label",ylabel);gf.addRow("Body font size",font);gf.addRow("Title font size",title_font);gf.addRow("Tick font size",tick_font);gf.addRow("Grid",grid);gf.addRow("Log Y display (MS)",logy);tabs.addTab(general,"Labels")

        trace_w=QtWidgets.QWidget();tf=QtWidgets.QFormLayout(trace_w)
        width=ScrollSafeDoubleSpinBox();width.setRange(.1,12);width.setDecimals(2);width.setValue(ps.line_width)
        style=ScrollSafeComboBox();style.addItems(["Solid","Dash","Dot","Dash-dot"]);style.setCurrentText(ps.line_style)
        opacity=ScrollSafeDoubleSpinBox();opacity.setRange(0,1);opacity.setSingleStep(.05);opacity.setValue(ps.opacity)
        color_btn=QtWidgets.QPushButton(ps.color);chosen={"value":ps.color}
        bg_btn=QtWidgets.QPushButton(ps.background_color);bg={"value":ps.background_color}
        def pick_color(target,button):
            c=QtWidgets.QColorDialog.getColor(QtGui.QColor(target["value"]),dlg)
            if c.isValid():target["value"]=c.name();button.setText(c.name())
        color_btn.clicked.connect(lambda:pick_color(chosen,color_btn));bg_btn.clicked.connect(lambda:pick_color(bg,bg_btn))
        apply_trace_style=QtWidgets.QCheckBox("Apply width/style/opacity to current plotted traces")
        apply_trace_color=QtWidgets.QCheckBox("Also apply this color to all current plotted traces")
        apply_trace_style.setChecked(False);apply_trace_color.setChecked(False)
        multi_trace_context=(self.data_mode=="GENERAL" or self.overlay_active)
        apply_trace_style.setVisible(multi_trace_context);apply_trace_color.setVisible(multi_trace_context)
        tf.addRow("Single-trace/default color",color_btn);tf.addRow("Line width",width);tf.addRow("Line style",style);tf.addRow("Opacity",opacity);tf.addRow("Background",bg_btn)
        representation=ScrollSafeComboBox();representation.addItems(["Points only","Lines + points","Lines only"]);representation.setCurrentText(ps.general_trace_mode)
        marker=ScrollSafeComboBox();marker.addItems(list(MARKERS));marker.setCurrentText(ps.general_marker_shape)
        marker_size=ScrollSafeDoubleSpinBox();marker_size.setRange(1,30);marker_size.setSingleStep(1);marker_size.setValue(ps.general_marker_size)
        marker_fill=QtWidgets.QCheckBox("Filled markers");marker_fill.setChecked(ps.general_marker_filled)
        marker_edge_width = ScrollSafeDoubleSpinBox(); marker_edge_width.setRange(0,8); marker_edge_width.setSingleStep(.2); marker_edge_width.setValue(ps.general_marker_edge_width)
        for widget in (representation,marker,marker_size,marker_fill,marker_edge_width):widget.setEnabled(self.data_mode=="GENERAL")
        tf.addRow("General trace display",representation);tf.addRow("Point marker",marker);tf.addRow("Point size",marker_size);tf.addRow(marker_fill)
        tf.addRow("Marker edge width",marker_edge_width)
        tf.addRow(apply_trace_style);tf.addRow(apply_trace_color);tabs.addTab(trace_w,"Trace")

        axes=QtWidgets.QWidget();af=QtWidgets.QFormLayout(axes)
        left=QtWidgets.QCheckBox();left.setChecked(ps.show_left_spine);bottom=QtWidgets.QCheckBox();bottom.setChecked(ps.show_bottom_spine);top=QtWidgets.QCheckBox();top.setChecked(ps.show_top_spine);right=QtWidgets.QCheckBox();right.setChecked(ps.show_right_spine)
        spine=ScrollSafeDoubleSpinBox();spine.setRange(.2,5);spine.setDecimals(2);spine.setValue(ps.spine_width)
        tickdir=ScrollSafeComboBox();tickdir.addItems(["out","in","inout"]);tickdir.setCurrentText(ps.tick_direction)
        minor=QtWidgets.QCheckBox();minor.setChecked(ps.show_minor_ticks)
        af.addRow("Left axis",left);af.addRow("Bottom axis",bottom);af.addRow("Top axis",top);af.addRow("Right axis",right);af.addRow("Axis/spine width",spine);af.addRow("Tick direction (export)",tickdir);af.addRow("Minor ticks (export)",minor)
        x_ticks=ScrollSafeComboBox();x_ticks.addItems(["Auto","Integers","Fixed step"]);x_ticks.setCurrentText(ps.x_tick_mode)
        y_ticks=ScrollSafeComboBox();y_ticks.addItems(["Auto","Integers","Fixed step"]);y_ticks.setCurrentText(ps.y_tick_mode)
        x_step=ScrollSafeDoubleSpinBox();x_step.setDecimals(6);x_step.setRange(.000001,1e9);x_step.setValue(ps.x_tick_step)
        y_step=ScrollSafeDoubleSpinBox();y_step.setDecimals(6);y_step.setRange(.000001,1e9);y_step.setValue(ps.y_tick_step)
        x_step.setEnabled(ps.x_tick_mode=="Fixed step");y_step.setEnabled(ps.y_tick_mode=="Fixed step")
        x_ticks.currentTextChanged.connect(lambda v:x_step.setEnabled(v=="Fixed step"))
        y_ticks.currentTextChanged.connect(lambda v:y_step.setEnabled(v=="Fixed step"))
        x_limits_on=QtWidgets.QCheckBox("Manual X range");x_limits_on.setChecked(ps.x_limits is not None)
        y_limits_on=QtWidgets.QCheckBox("Manual Y range");y_limits_on.setChecked(ps.y_limits is not None)
        def bound_spin(value):
            box=ScrollSafeDoubleSpinBox();box.setRange(-1e14,1e14);box.setDecimals(6);box.setValue(value);return box
        x_min=bound_spin(ps.x_limits[0] if ps.x_limits else 0);x_max=bound_spin(ps.x_limits[1] if ps.x_limits else 10)
        y_min=bound_spin(ps.y_limits[0] if ps.y_limits else 0);y_max=bound_spin(ps.y_limits[1] if ps.y_limits else 100)
        for toggle,low,high in ((x_limits_on,x_min,x_max),(y_limits_on,y_min,y_max)):
            low.setEnabled(toggle.isChecked());high.setEnabled(toggle.isChecked())
            toggle.toggled.connect(low.setEnabled);toggle.toggled.connect(high.setEnabled)
        x_range_row=QtWidgets.QHBoxLayout();x_range_row.addWidget(x_min);x_range_row.addWidget(QtWidgets.QLabel("to"));x_range_row.addWidget(x_max)
        y_range_row=QtWidgets.QHBoxLayout();y_range_row.addWidget(y_min);y_range_row.addWidget(QtWidgets.QLabel("to"));y_range_row.addWidget(y_max)
        af.addRow("X tick labels",x_ticks);af.addRow("X fixed tick step",x_step)
        af.addRow("Y tick labels",y_ticks);af.addRow("Y fixed tick step",y_step)
        af.addRow(x_limits_on);af.addRow("X axis bounds",x_range_row)
        af.addRow(y_limits_on);af.addRow("Y axis bounds",y_range_row)
        tabs.addTab(axes,"Axes")

        legend_w=QtWidgets.QWidget();lf=QtWidgets.QFormLayout(legend_w)
        legend=QtWidgets.QCheckBox();legend.setChecked(ps.legend_visible);legend_loc=ScrollSafeComboBox();legend_loc.addItems(["best","upper right","upper left","lower left","lower right","center right","center left","lower center","upper center","center"]);legend_loc.setCurrentText(ps.legend_location);legend_font=ScrollSafeSpinBox();legend_font.setRange(6,30);legend_font.setValue(ps.legend_font_size)
        lf.addRow("Show legend",legend);lf.addRow("Legend position (export)",legend_loc);lf.addRow("Legend font size",legend_font);tabs.addTab(legend_w,"Legend")

        pub=QtWidgets.QWidget();pf=QtWidgets.QFormLayout(pub)
        science=ScrollSafeComboBox();science.addItems(["Toolkit default","Science","Nature","IEEE"]);science.setCurrentText(ps.science_style)
        no_latex=QtWidgets.QCheckBox("Use no-latex override");no_latex.setChecked(ps.use_no_latex);no_latex.setToolTip("Recommended for lab PCs; avoids requiring a LaTeX installation")
        figw=ScrollSafeDoubleSpinBox();figw.setRange(2,20);figw.setValue(ps.figure_width);figh=ScrollSafeDoubleSpinBox();figh.setRange(2,20);figh.setValue(ps.figure_height);dpi=ScrollSafeSpinBox();dpi.setRange(72,1200);dpi.setValue(ps.export_dpi);qt_dpi=ScrollSafeSpinBox();qt_dpi.setRange(150,1200);qt_dpi.setValue(ps.qt_export_dpi);qt_dpi.setToolTip("Rasterized from the Qt vector scene; default 600 DPI. SVG is always vector.");transparent=QtWidgets.QCheckBox();transparent.setChecked(ps.transparent_export)
        ms_boost=QtWidgets.QCheckBox("Emphasize single-MS trace in Qt export");ms_boost.setChecked(ps.qt_ms_export_emphasis);ms_boost.setToolTip("Full opacity and at least 1.6 screen-pixel stroke, export only; restores the on-screen trace afterward.")
        match_ms=QtWidgets.QCheckBox("Match visible Qt zoom in MS Matplotlib export")
        match_ms.setChecked(ps.mpl_ms_match_qt_view)
        match_ms.setToolTip("On by default: keep the same m/z and intensity range in both backends. Uncheck to export the entire spectrum.")
        pf.addRow("Publication style",science);pf.addRow(QtWidgets.QLabel("Live Qt preview approximates SciencePlots; export uses Matplotlib style."));pf.addRow(no_latex);pf.addRow("Figure width (in)",figw);pf.addRow("Figure height (in)",figh);pf.addRow("Matplotlib PNG DPI",dpi);pf.addRow("Qt PNG DPI",qt_dpi);pf.addRow("Transparent background",transparent);pf.addRow(ms_boost);pf.addRow(match_ms);tabs.addTab(pub,"Publication/export")

        preset_row=QtWidgets.QHBoxLayout();save_preset=QtWidgets.QPushButton("Save style preset…");load_preset=QtWidgets.QPushButton("Load style preset…");preset_row.addWidget(save_preset);preset_row.addWidget(load_preset);preset_row.addStretch(1);outer.addLayout(preset_row)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok|QtWidgets.QDialogButtonBox.StandardButton.Cancel);buttons.accepted.connect(dlg.accept);buttons.rejected.connect(dlg.reject);outer.addWidget(buttons)

        def collect():
            return PlotSettings(title=title.text(),xlabel=xlabel.text(),ylabel=ylabel.text(),line_width=width.value(),line_style=style.currentText(),opacity=opacity.value(),font_size=font.value(),title_font_size=title_font.value(),tick_font_size=tick_font.value(),show_grid=grid.isChecked(),log_y=logy.isChecked(),color=chosen["value"],background_color=bg["value"],show_top_spine=top.isChecked(),show_right_spine=right.isChecked(),show_left_spine=left.isChecked(),show_bottom_spine=bottom.isChecked(),spine_width=spine.value(),tick_direction=tickdir.currentText(),show_minor_ticks=minor.isChecked(),legend_visible=legend.isChecked(),legend_location=legend_loc.currentText(),legend_font_size=legend_font.value(),science_style=science.currentText(),use_no_latex=no_latex.isChecked(),figure_width=figw.value(),figure_height=figh.value(),export_dpi=dpi.value(),qt_export_dpi=qt_dpi.value(),qt_ms_export_emphasis=ms_boost.isChecked(),mpl_ms_match_qt_view=match_ms.isChecked(),transparent_export=transparent.isChecked(),general_trace_mode=representation.currentText(),general_marker_shape=marker.currentText(),general_marker_size=marker_size.value(),general_marker_filled=marker_fill.isChecked(),general_marker_edge_width=marker_edge_width.value(),x_tick_mode=x_ticks.currentText(),x_tick_step=x_step.value(),y_tick_mode=y_ticks.currentText(),y_tick_step=y_step.value(),x_limits=(x_min.value(),x_max.value()) if x_limits_on.isChecked() else None,y_limits=(y_min.value(),y_max.value()) if y_limits_on.isChecked() else None)

        def save_style():
            path,_=QtWidgets.QFileDialog.getSaveFileName(
                dlg,"Save plot style",self._export_default_file(self._plot_export_basename()+"_style",".json"),"Plot style (*.json)")
            if path:
                try:
                    collect().save(path)
                    self._remember_export_directory(path)
                except Exception as exc:self._show_error(exc)
        def load_style():
            path,_=QtWidgets.QFileDialog.getOpenFileName(dlg,"Load plot style","","Plot style (*.json)")
            if not path:return
            try:
                loaded=PlotSettings.load(path)
                title.setText(loaded.title);xlabel.setText(loaded.xlabel);ylabel.setText(loaded.ylabel);width.setValue(loaded.line_width);style.setCurrentText(loaded.line_style);opacity.setValue(loaded.opacity);font.setValue(loaded.font_size);title_font.setValue(loaded.title_font_size);tick_font.setValue(loaded.tick_font_size);grid.setChecked(loaded.show_grid);logy.setChecked(loaded.log_y);chosen["value"]=loaded.color;color_btn.setText(loaded.color);bg["value"]=loaded.background_color;bg_btn.setText(loaded.background_color);top.setChecked(loaded.show_top_spine);right.setChecked(loaded.show_right_spine);left.setChecked(loaded.show_left_spine);bottom.setChecked(loaded.show_bottom_spine);spine.setValue(loaded.spine_width);tickdir.setCurrentText(loaded.tick_direction);minor.setChecked(loaded.show_minor_ticks);legend.setChecked(loaded.legend_visible);legend_loc.setCurrentText(loaded.legend_location);legend_font.setValue(loaded.legend_font_size);science.setCurrentText(loaded.science_style);no_latex.setChecked(loaded.use_no_latex);figw.setValue(loaded.figure_width);figh.setValue(loaded.figure_height);dpi.setValue(loaded.export_dpi);qt_dpi.setValue(loaded.qt_export_dpi);ms_boost.setChecked(loaded.qt_ms_export_emphasis);match_ms.setChecked(loaded.mpl_ms_match_qt_view);transparent.setChecked(loaded.transparent_export)
                representation.setCurrentText(loaded.general_trace_mode);marker.setCurrentText(loaded.general_marker_shape);marker_size.setValue(loaded.general_marker_size);marker_fill.setChecked(loaded.general_marker_filled);marker_edge_width.setValue(loaded.general_marker_edge_width)
                x_ticks.setCurrentText(loaded.x_tick_mode);x_step.setValue(loaded.x_tick_step);y_ticks.setCurrentText(loaded.y_tick_mode);y_step.setValue(loaded.y_tick_step)
                x_limits_on.setChecked(loaded.x_limits is not None);y_limits_on.setChecked(loaded.y_limits is not None)
                if loaded.x_limits is not None:x_min.setValue(loaded.x_limits[0]);x_max.setValue(loaded.x_limits[1])
                if loaded.y_limits is not None:y_min.setValue(loaded.y_limits[0]);y_max.setValue(loaded.y_limits[1])
            except Exception as exc:self._show_error(exc)
        save_preset.clicked.connect(save_style);load_preset.clicked.connect(load_style)

        if dlg.exec()==QtWidgets.QDialog.DialogCode.Accepted:
            edited=collect()
            if ((edited.x_limits is not None and edited.x_limits[0]>=edited.x_limits[1]) or
                (edited.y_limits is not None and edited.y_limits[0]>=edited.y_limits[1])):
                QtWidgets.QMessageBox.warning(self,"Invalid axis range","Axis minimum must be smaller than maximum. Settings were not applied.")
                return
            old_limits=(self.plot_settings.x_limits,self.plot_settings.y_limits)
            self.plot_settings=edited; self._hplc_plot_signature=None; self._spectrum_plot_signature=None
            if edited.science_style != "Toolkit default" and not self._general_theme()["style_found"]:
                QtWidgets.QMessageBox.warning(self, "SciencePlots unavailable",
                    "This environment cannot load SciencePlots. The selected publication style won't render until it is installed in this kernel's Python environment.")
            removed_limits=any(before is not None and after is None
                               for before,after in zip(old_limits,(edited.x_limits,edited.y_limits)))
            if apply_trace_style.isVisible() and apply_trace_style.isChecked():
                targets=self.overlay_traces if self.overlay_active else (self.general_traces if self.data_mode=="GENERAL" else [])
                for tr in targets:
                    if getattr(tr,"visible",True):
                        tr.line_width=self.plot_settings.line_width;tr.line_style=self.plot_settings.line_style;tr.opacity=self.plot_settings.opacity
                        if apply_trace_color.isChecked():
                            tr.color=self.plot_settings.color
                            if hasattr(tr,"auto_color"):tr.auto_color=False
                if self.overlay_active:self._refresh_overlay_table()
                elif self.data_mode=="GENERAL":self._refresh_general_trace_list()
            if self.overlay_active:self._draw_overlay(reset_view=False)
            elif self.data_mode=="GENERAL":self._draw_general(reset_view=removed_limits)
            elif self.data_mode=="HPLC":self._draw_chromatogram(reset_view=False)
            else:self._draw_spectrum(reset_view=False)

    def _general_mpl_kwargs(self, tr):
        theme = self._general_theme()
        color = self._general_display_color(tr, theme)
        return general_mpl_kwargs(tr, self.plot_settings, color, theme["line_scale"])

    def eventFilter(self, watched, event):
        if event.type() == QtCore.QEvent.Type.ContextMenu:
            if watched is self.plot.viewport() or watched is self.hplc_graphics.viewport():
                self._plot_export_context_menu(event.globalPos())
                return True
        return super().eventFilter(watched, event)

    def _preferred_export_backend(self):
        return default_export_backend(self.data_mode, self.overlay_active)

    def _refresh_export_buttons(self):
        if self._preferred_export_backend() == "qt":
            self.export_qt_btn.setText("Export plot (Qt · hi-res)")
            self.export_qt_btn.setToolTip("Default for single MS spectra: preserve visible Qt style and annotations; 600-DPI PNG or vector SVG")
            self.export_plot_btn.setText("Export with Matplotlib")
            self.export_plot_btn.setToolTip("Alternative: rebuild data using Matplotlib / SciencePlots; PNG, SVG, PDF or TIFF")
        else:
            self.export_qt_btn.setText("Export plot (Matplotlib)")
            self.export_qt_btn.setToolTip("Default for general plotting, HPLC and overlays: publish as PNG, SVG, PDF or TIFF")
            self.export_plot_btn.setText("Export Qt view")
            self.export_plot_btn.setToolTip("Alternative: preserve the exact visible Qt plot; high-resolution PNG or vector SVG")

    def _export_default_plot(self):
        if self._preferred_export_backend() == "qt":
            return self._export_current_view()
        return self._export_plot()

    def _export_alternate_plot(self):
        if self._preferred_export_backend() == "qt":
            return self._export_plot()
        return self._export_current_view()

    def _plot_export_context_menu(self, global_pos):
        menu = QtWidgets.QMenu(self)
        qt_action = menu.addAction("Export Qt view (high-resolution PNG / vector SVG)…")
        mpl_action = menu.addAction("Export Matplotlib figure (PNG / SVG / PDF / TIFF)…")
        if self._preferred_export_backend() == "qt":
            menu.setDefaultAction(qt_action)
        else:
            menu.setDefaultAction(mpl_action)
        menu.addSeparator()
        reset = menu.addAction("Reset plot view")
        selected = menu.exec(global_pos)
        if selected is qt_action:
            self._export_current_view()
        elif selected is mpl_action:
            self._export_plot()
        elif selected is reset:
            self._reset_plot_view()

    def _export_current_view(self):
        """Export exactly the current Qt viewport, not a re-created data figure."""
        if self._current_xy() is None:
            QtWidgets.QMessageBox.information(self, "No plot", "Load or select a trace before exporting.")
            return
        path, selected_filter = QtWidgets.QFileDialog.getSaveFileName(
            self, "Export current Qt view", self._export_default_file(self._plot_export_basename(), ".png"),
            "Qt-style high-resolution PNG (*.png);;Qt vector SVG (*.svg)")
        if not path:
            return
        try:
            path = str(normalized_save_path(path, selected_filter, (".png", ".svg")))
            view = self.plot_stack.currentWidget()
            if self.data_mode=="MS" and not self.overlay_active:
                self._layout_ms_labels()
            saved = export_visible_qt_plot(
                view, path,
                width_inches=self.plot_settings.figure_width,
                dpi=self.plot_settings.qt_export_dpi,
                background=self.plot_settings.background_color,
                ms_trace=(self._spectrum_curve if self.data_mode=="MS" and not self.overlay_active
                          and self.plot_settings.qt_ms_export_emphasis else None),
            )
            self._remember_export_directory(saved)
            self.statusBar().showMessage(f"Saved Qt plot ({self.plot_settings.qt_export_dpi} DPI for PNG): {saved}", 10000)
        except Exception as exc:
            self._show_error(exc)

    def _export_plot(self):
        if self._current_xy() is None:return
        default=self._export_default_file(self._plot_export_basename(), ".png")
        path,selected_filter=QtWidgets.QFileDialog.getSaveFileName(self,"Export publication figure",default,"PNG (*.png);;PDF (*.pdf);;SVG (*.svg);;TIFF (*.tiff *.tif)")
        if not path:return
        try:
            path = str(normalized_save_path(path, selected_filter, (".png", ".pdf", ".svg", ".tiff", ".tif")))
            import contextlib
            import matplotlib.pyplot as plt
            from lcms_toolkit.plotting.mpl_renderer import apply_ms_label_layout, ms_peak_callout, ms_qt_view_limits
            styles=scienceplot_styles(self.plot_settings.science_style,self.plot_settings.use_no_latex);style_context=contextlib.nullcontext();style_enabled=False
            if styles:
                try:
                    import scienceplots  # noqa: F401
                    style_context=plt.style.context(styles)
                    style_enabled=True
                except Exception as exc:
                    QtWidgets.QMessageBox.warning(self, "SciencePlots not active",
                        f"Selected {self.plot_settings.science_style}, but SciencePlots could not be loaded:\n{exc}\n\nExport will use the toolkit style instead. Install SciencePlots into the active Spyder environment.")
            with style_context:
                ps=self.plot_settings;axes=[]
                if self.data_mode=="GENERAL" and not self.overlay_active:
                    prepared=self._prepared_general_traces();separate=self.general_display_combo.currentText().startswith("Separate") and len(prepared)>1
                    if separate:
                        fig,axs=plt.subplots(len(prepared),1,sharex=True,figsize=(ps.figure_width,max(ps.figure_height,2.2*len(prepared))),squeeze=False);axes=[a for a in axs[:,0]]
                        for ax,(tr,y) in zip(axes,prepared):
                            ax.plot(tr.x,y,**self._general_mpl_kwargs(tr),label=tr.name);draw_mpl_errors(ax,tr,y,self.general_normalize_combo.currentText());ax.set_ylabel(tr.y_label,fontsize=publication_font_size(ps,"font_size",style_enabled));ax.set_title(tr.name,fontsize=max(8,ps.font_size))
                        axes[-1].set_xlabel(ps.xlabel or prepared[0][0].x_label,fontsize=publication_font_size(ps,"font_size",style_enabled))
                    else:
                        fig,ax=plt.subplots(figsize=(ps.figure_width,ps.figure_height));axes=[ax]
                        for tr,y in prepared:
                            ax.plot(tr.x,y,**self._general_mpl_kwargs(tr),label=tr.name)
                            draw_mpl_errors(ax,tr,y,self.general_normalize_combo.currentText())
                        ax.set_title(ps.title or "General plot",fontsize=publication_font_size(ps,"title_font_size",style_enabled));ax.set_xlabel(ps.xlabel or prepared[0][0].x_label,fontsize=publication_font_size(ps,"font_size",style_enabled));ax.set_ylabel(ps.ylabel or prepared[0][0].y_label,fontsize=publication_font_size(ps,"font_size",style_enabled))
                        if ps.legend_visible:ax.legend(loc=ps.legend_location,fontsize=publication_font_size(ps,"legend_font_size",style_enabled))
                elif self.data_mode=="HPLC" and not self.overlay_active and self.hplc_display_combo.currentText().startswith("Separate") and len(self._visible_chromatogram_traces())>1:
                    visible=self._visible_chromatogram_traces();fig,axs=plt.subplots(len(visible),1,sharex=True,figsize=(ps.figure_width,max(ps.figure_height,2.2*len(visible))),squeeze=False);axes=[a for a in axs[:,0]]
                    for n,((key,idx,tr),ax) in enumerate(zip(visible,axes)):
                        color=ps.color if n==0 else self._hplc_colors[n%len(self._hplc_colors)];ax.plot(tr.time_min,tr.signal,linewidth=ps.line_width,color=color,linestyle=matplotlib_linestyle(ps.line_style),alpha=ps.opacity);ax.set_ylabel(tr.unit or "Detector response",fontsize=publication_font_size(ps,"font_size",style_enabled));ax.set_title(tr.name,fontsize=max(8,ps.font_size))
                        if self._rt_region is not None:ax.axvspan(self._rt_region[0],self._rt_region[1],alpha=.10)
                        source=self._chrom_source_key(key,idx)
                        for ann in self.chrom_annotations:
                            if ann.source_key!=source or not ann.visible:continue
                            if ann.marker=="line":ax.axvline(ann.rt_min,color=ann.color,linewidth=1.0,linestyle="--",alpha=.8)
                            elif ann.marker=="circle":ax.scatter([ann.rt_min],[ann.signal],facecolors=ax.get_facecolor(),edgecolors=ann.color,s=45,linewidths=1.6,zorder=9)
                            if ann.label_visible:
                                txt=(ann.label.strip() or ann.assignment.strip() or "Peak")+f"\n{ann.rt_min:.3f} min"
                                if ann.label_x is None and ann.label_y is None:ax.annotate(txt,xy=(ann.rt_min,ann.signal),xytext=(3,6),textcoords="offset points",rotation=90,va="bottom",fontsize=max(7,ps.font_size-2),color=ann.color)
                                else:ax.text(ann.rt_min if ann.label_x is None else ann.label_x,ann.signal if ann.label_y is None else ann.label_y,txt,fontsize=max(7,ps.font_size-2),color=ann.color,rotation=90,va="bottom")
                    axes[-1].set_xlabel("Retention time (min)",fontsize=publication_font_size(ps,"font_size",style_enabled))
                else:
                    fig,ax=plt.subplots(figsize=(ps.figure_width,ps.figure_height));axes=[ax]
                    if self.overlay_active:
                        traces=self._overlay_prepared()
                        for trace in traces:ax.plot(trace.x,trace.y,linewidth=trace.line_width,color=trace.color,label=trace.name,linestyle=matplotlib_linestyle(trace.line_style),alpha=trace.opacity)
                        default_ylabel="Relative intensity (%)" if self.overlay_norm_combo.currentText()=="Each to 100%" else traces[0].ylabel
                        ax.set_title(ps.title or "Overlay",fontsize=publication_font_size(ps,"title_font_size",style_enabled));ax.set_xlabel(ps.xlabel or traces[0].xlabel,fontsize=publication_font_size(ps,"font_size",style_enabled));ax.set_ylabel(ps.ylabel or default_ylabel,fontsize=publication_font_size(ps,"font_size",style_enabled))
                        if ps.legend_visible:ax.legend(loc=ps.legend_location,fontsize=publication_font_size(ps,"legend_font_size",style_enabled))
                    elif self.data_mode=="HPLC" and self.chrom_trace is not None:
                        visible=self._visible_chromatogram_traces();units={tr.unit or "Detector response" for _,_,tr in visible}
                        for n,(key,idx,tr) in enumerate(visible):
                            color=ps.color if n==0 else self._hplc_colors[n%len(self._hplc_colors)];ax.plot(tr.time_min,tr.signal,linewidth=ps.line_width,color=color,linestyle=matplotlib_linestyle(ps.line_style),alpha=ps.opacity,label=tr.name)
                            source=self._chrom_source_key(key,idx)
                            for ann in self.chrom_annotations:
                                if ann.source_key!=source or not ann.visible:continue
                                if ann.marker=="line":ax.axvline(ann.rt_min,color=ann.color,linewidth=1.0,linestyle="--",alpha=.8)
                                elif ann.marker=="circle":ax.scatter([ann.rt_min],[ann.signal],facecolors=ax.get_facecolor(),edgecolors=ann.color,s=45,linewidths=1.6,zorder=9)
                                if ann.label_visible:
                                    txt=(ann.label.strip() or ann.assignment.strip() or "Peak")+f"\n{ann.rt_min:.3f} min";ax.annotate(txt,xy=(ann.rt_min,ann.signal),xytext=(3,6),textcoords="offset points",rotation=90,va="bottom",fontsize=max(7,ps.font_size-2),color=ann.color)
                        if ps.legend_visible and len(visible)>1:ax.legend(loc=ps.legend_location,fontsize=publication_font_size(ps,"legend_font_size",style_enabled))
                        if self._rt_region is not None:ax.axvspan(self._rt_region[0],self._rt_region[1],alpha=.10)
                        title_text=ps.title if ps.title!="Mass spectrum" else (self.injection.sample_name if self.injection else "Chromatogram");ax.set_title(title_text,fontsize=publication_font_size(ps,"title_font_size",style_enabled));ax.set_xlabel("Retention time (min)",fontsize=publication_font_size(ps,"font_size",style_enabled));ax.set_ylabel(next(iter(units)) if len(units)==1 else "Detector response (mixed units)",fontsize=publication_font_size(ps,"font_size",style_enabled))
                    elif self.spectrum is not None:
                        ax.plot(self.spectrum.mz,self.spectrum.intensity,linewidth=ps.line_width,color=ps.color,linestyle=matplotlib_linestyle(ps.line_style),alpha=ps.opacity);ax.set_title(ps.title,fontsize=publication_font_size(ps,"title_font_size",style_enabled));ax.set_xlabel(ps.xlabel,fontsize=publication_font_size(ps,"font_size",style_enabled));ax.set_ylabel(ps.ylabel,fontsize=publication_font_size(ps,"font_size",style_enabled))
                        if ps.log_y:ax.set_yscale("log")
                        # Publishing a zoomed Qt view as a completely different
                        # full-mass plot makes all labeled low masses collide.
                        # Match the current MS viewport unless the user opted
                        # out or specified explicit axis limits in Plot settings.
                        if ps.mpl_ms_match_qt_view:
                            qt_limits=ms_qt_view_limits(self.view_box,log_y=ps.log_y)
                            if qt_limits is not None:
                                if ps.x_limits is None:ax.set_xlim(*qt_limits[0])
                                if ps.y_limits is None:ax.set_ylim(*qt_limits[1])
                        key=self._current_annotation_source()
                        ms_layout=[]
                        ax._lcms_marker_obstacles=[]
                        for ann in self.annotations:
                            if ann.source_key!=key or not ann.visible:continue
                            if ann.marker=="line":ax.axvline(ann.mz,color=ann.color,linewidth=1.0,linestyle="--",alpha=.8)
                            elif ann.marker=="circle":
                                ring=ms_peak_callout(ax,ann.mz,max(ann.intensity,1e-12),ann.color)
                                ax._lcms_marker_obstacles.append(ring)
                            if ann.label_visible:
                                peak_y=max(ann.intensity,1e-12)
                                if ann.label_x is None and ann.label_y is None:
                                    artist=ax.annotate(annotation_label(ann),xy=(ann.mz,peak_y),xytext=(0,8),
                                        textcoords="offset pixels",rotation=0,ha="center",va="bottom",
                                        fontsize=max(7,ps.font_size-2),color=ann.color,zorder=12)
                                    artist._lcms_has_circle=(ann.marker=="circle")
                                    ms_layout.append((artist,ann.mz,peak_y,False,True))
                                else:
                                    artist=ax.annotate(annotation_label(ann),
                                        xy=(ann.mz,peak_y),
                                        xytext=(ann.mz if ann.label_x is None else ann.label_x,
                                                peak_y if ann.label_y is None else ann.label_y),
                                        textcoords="data",fontsize=max(7,ps.font_size-2),
                                        color=ann.color,rotation=0,ha="center",va="bottom",zorder=12,
                                        arrowprops={"arrowstyle":"-","color":ann.color,
                                                    "lw":0.8,"shrinkA":4,"shrinkB":4})
                                    ms_layout.append((artist,ann.mz,peak_y,True))
                        manual_positions=[ann.mz for ann in self.annotations if ann.source_key==key and ann.visible and ann.label_visible]
                        xlims=ax.get_xlim();avoid=max((xlims[1]-xlims[0])*.008,1e-6)
                        if self.auto_peak_labels_check.isChecked():
                            for mz,inten in strongest_local_peaks(self.spectrum.mz,self.spectrum.intensity,
                                    x_min=ax.get_xlim()[0],x_max=ax.get_xlim()[1],
                                    top_n=self.auto_peak_count_spin.value(),
                                    min_relative_pct=self.auto_peak_threshold_spin.value()):
                                if any(abs(mz-other)<avoid for other in manual_positions):continue
                                if self._is_auto_label_hidden(mz):continue
                                artist=ax.annotate(f"{mz:.4f}",xy=(mz,max(inten,1e-12)),xytext=(0,8),
                                    textcoords="offset pixels",rotation=0,ha="center",va="bottom",
                                    fontsize=max(6,ps.font_size-3),color="#444444",zorder=11)
                                # User controls auto-label visibility from
                                # the MS annotations list; don't silently hide
                                # a checked label during publication export.
                                ms_layout.append((artist,mz,max(inten,1e-12),True,False))
                        ax._lcms_ms_labels=ms_layout
                        ax._lcms_peak_obstacles=strongest_local_peaks(
                            self.spectrum.mz,self.spectrum.intensity,
                            x_min=ax.get_xlim()[0],x_max=ax.get_xlim()[1],
                            top_n=65,min_relative_pct=2.0)
                for ax in axes:
                    apply_publication_axes(ax, ps, style_enabled)
                try:
                    # Render/layout at the same DPI as the saved file. The
                    # previous code placed labels at 100-DPI pixel offsets,
                    # then reinterpreted them when savefig switched to 300 DPI.
                    fig.set_dpi(ps.export_dpi)
                    fig.tight_layout()
                    for ax in axes:
                        if hasattr(ax,"_lcms_ms_labels"):
                            apply_ms_label_layout(ax,ax._lcms_ms_labels)
                    fig.savefig(path, dpi=ps.export_dpi, transparent=ps.transparent_export)
                finally:
                    plt.close(fig)
                self._remember_export_directory(path)
                self.statusBar().showMessage(f"Saved publication figure: {path}", 10000)
        except Exception as exc:self._show_error(exc)

    def _show_system_diagnostics(self):
        text=system_diagnostics();dlg=QtWidgets.QDialog(self);dlg.setWindowTitle("System diagnostics");dlg.resize(760,560);v=QtWidgets.QVBoxLayout(dlg);box=QtWidgets.QPlainTextEdit(text);box.setReadOnly(True);v.addWidget(box,1);buttons=QtWidgets.QHBoxLayout();copy_btn=QtWidgets.QPushButton("Copy diagnostics");close_btn=QtWidgets.QPushButton("Close");buttons.addWidget(copy_btn);buttons.addStretch(1);buttons.addWidget(close_btn);v.addLayout(buttons);copy_btn.clicked.connect(lambda:QtWidgets.QApplication.clipboard().setText(text));close_btn.clicked.connect(dlg.accept);dlg.exec()

    def _show_error(self,exc):
        details=traceback.format_exc();box=QtWidgets.QMessageBox(self);box.setIcon(QtWidgets.QMessageBox.Icon.Critical);box.setWindowTitle("HPLC / LC-MS Toolkit");box.setText(str(exc));box.setDetailedText(details);box.exec()
