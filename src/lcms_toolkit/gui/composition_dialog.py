"""v6.1 composition plot builder for General Plot tables.

This is a deliberately separate Matplotlib/Qt preview: single-spectrum MS
continues to use its preferred high-resolution Qt export pipeline.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from PySide6 import QtCore, QtGui, QtWidgets
from lcms_toolkit.gui.main_window import ScrollSafeSpinBox, ScrollSafeComboBox

from lcms_toolkit.processing.composition import (
    MODES, PLOT_TYPES, TAB10, GLYCINE_COLORS, build_composition,
    infer_glycine_residues, plot_composition, export_composition,
)


class CompositionDialog(QtWidgets.QDialog):
    def __init__(self, datasets, state=None, parent=None):
        super().__init__(parent)
        self.datasets = list(datasets)
        self.initial = dict(state or {})
        self.result = None
        self.figure = None
        self.canvas = None
        self._setting_up = True
        self._current_colors = dict(self.initial.get("colors", {}))
        self._counts = dict(self.initial.get("residue_counts", {}))
        self.setWindowTitle("Composition plots — v6.1")
        self.resize(1220, 810)
        self.setMinimumSize(950, 600)

        main = QtWidgets.QVBoxLayout(self)
        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        main.addWidget(splitter, 1)

        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setMinimumWidth(395)
        scroll.setMaximumWidth(550)
        side = QtWidgets.QWidget()
        scroll.setWidget(side)
        form = QtWidgets.QFormLayout(side)
        splitter.addWidget(scroll)

        self.dataset = ScrollSafeComboBox()
        for item in self.datasets:
            self.dataset.addItem(f"{item.name}  [{Path(item.source_path).name}]", str(item.source_path))
        form.addRow("Input General Plot table", self.dataset)
        self.cycle = ScrollSafeComboBox()
        self.replicate = ScrollSafeComboBox()
        form.addRow("Cycle column", self.cycle)
        form.addRow("Independent reaction ID", self.replicate)
        self.basis = ScrollSafeComboBox()
        self.basis.addItems(MODES)
        form.addRow("Data represent", self.basis)
        self.kind = ScrollSafeComboBox()
        self.kind.addItems(PLOT_TYPES)
        form.addRow("Plot type", self.kind)
        self.palette = ScrollSafeComboBox()
        self.palette.addItems(["Glycine colors", "Matplotlib tab10"])
        form.addRow("Color palette", self.palette)

        self.species_table = QtWidgets.QTableWidget(0, 3)
        self.species_table.setHorizontalHeaderLabels(["Include / species", "Gly residues", "Color"])
        self.species_table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.species_table.horizontalHeader().setSectionResizeMode(1, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.species_table.horizontalHeader().setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.species_table.verticalHeader().setVisible(False)
        self.species_table.setMinimumHeight(245)
        form.addRow("Product columns", self.species_table)

        self.title = QtWidgets.QLineEdit()
        self.title.setPlaceholderText("Optional figure title")
        self.ylabel = QtWidgets.QLineEdit("Assigned glycine-residue distribution (%)")
        self.xlabel = QtWidgets.QLineEdit("Reaction cycle")
        self.show_legend = QtWidgets.QCheckBox("Show legend outside plot")
        self.show_legend.setChecked(True)
        self.show_replicates = QtWidgets.QCheckBox("Show individual reaction trajectories (trends only)")
        self.show_replicates.setChecked(False)
        form.addRow("Title", self.title)
        form.addRow("X label", self.xlabel)
        form.addRow("Y label", self.ylabel)
        form.addRow(self.show_legend)
        form.addRow(self.show_replicates)
        self.note = QtWidgets.QLabel(
            "The 100% total is conditional on the included, assigned products — not automatically absolute glycine conversion. "
            "NMR integrals must first be adjusted for contributing protons/stoichiometry. "
            "For Gly/Gly₂/Gly₃/Gly₄, residue weights are 1/2/3/4; DKP defaults to 2, assuming cyclo(Gly-Gly). "
            "For independent reactions, each replicate is normalized before the mean and SD are calculated. "
            "Stacked charts show mean composition; use Component trends ± SD to present uncertainty."
        )
        self.note.setWordWrap(True)
        self.note.setStyleSheet("color: #555; font-size: 10pt")
        form.addRow(self.note)

        self.preview_btn = QtWidgets.QPushButton("Update preview")
        self.export_btn = QtWidgets.QPushButton("Export figure + data…")
        self.export_btn.setEnabled(False)
        buttons = QtWidgets.QHBoxLayout()
        buttons.addWidget(self.preview_btn)
        buttons.addWidget(self.export_btn)
        form.addRow(buttons)

        preview = QtWidgets.QWidget()
        preview_layout = QtWidgets.QVBoxLayout(preview)
        self.description = QtWidgets.QLabel("Choose data and click Update preview")
        self.description.setWordWrap(True)
        preview_layout.addWidget(self.description)
        self.canvas_host = QtWidgets.QWidget()
        self.canvas_layout = QtWidgets.QVBoxLayout(self.canvas_host)
        self.canvas_layout.setContentsMargins(0, 0, 0, 0)
        preview_layout.addWidget(self.canvas_host, 1)
        splitter.addWidget(preview)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([465, 745])

        bottom = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Close)
        bottom.rejected.connect(self.accept)
        main.addWidget(bottom)

        self.dataset.currentIndexChanged.connect(self._dataset_changed)
        self.cycle.currentIndexChanged.connect(self._columns_changed)
        self.replicate.currentIndexChanged.connect(self._columns_changed)
        self.palette.currentIndexChanged.connect(self._palette_changed)
        self.preview_btn.clicked.connect(self._render_preview)
        self.export_btn.clicked.connect(self._export)

        source = self.initial.get("dataset_source")
        found = self.dataset.findData(source) if source else -1
        if found < 0 and self.initial.get("dataset_name"):
            found = next((i for i, d in enumerate(self.datasets)
                          if d.name == self.initial["dataset_name"]), -1)
        if found >= 0:
            self.dataset.setCurrentIndex(found)
        self._dataset_changed()
        self.basis.setCurrentText(self.initial.get("basis", MODES[0]))
        self.kind.setCurrentText(self.initial.get("kind", PLOT_TYPES[0]))
        self.palette.setCurrentText(self.initial.get("palette", "Glycine colors"))
        self.title.setText(self.initial.get("title", ""))
        self.xlabel.setText(self.initial.get("xlabel", "Reaction cycle"))
        self.ylabel.setText(self.initial.get("ylabel", "Assigned glycine-residue distribution (%)"))
        self.show_legend.setChecked(bool(self.initial.get("show_legend", True)))
        self.show_replicates.setChecked(bool(self.initial.get("show_replicates", False)))
        self._setting_up = False
        self._render_preview(silent=True)

    def _dataset_changed(self, *_):
        ds = self._active_dataset()
        if ds is None:
            return
        columns = [str(c) for c in ds.frame.columns]
        cycle_guess = next((c for c in columns if c.lower().strip() in {"cycle", "reaction cycle", "cycle number", "cyclenumber"}), columns[0])
        rep_guess = next((c for c in columns if c.lower().strip() in {"replicate", "reaction", "reaction id", "replicate id"}), None)
        self.cycle.blockSignals(True)
        self.cycle.clear()
        self.cycle.addItems(columns)
        wanted = self.initial.get("cycle_column", cycle_guess)
        self.cycle.setCurrentText(wanted if wanted in columns else cycle_guess)
        self.cycle.blockSignals(False)
        self.replicate.blockSignals(True)
        self.replicate.clear()
        self.replicate.addItem("None (one row per cycle)", None)
        for col in columns:
            self.replicate.addItem(col, col)
        desired = self.initial.get("replicate_column", rep_guess)
        ix = self.replicate.findData(desired)
        if ix >= 0: self.replicate.setCurrentIndex(ix)
        self.replicate.blockSignals(False)
        self._columns_changed()

    def _active_dataset(self):
        idx = self.dataset.currentIndex()
        return self.datasets[idx] if 0 <= idx < len(self.datasets) else None

    def _selected_table_config(self):
        selected = []
        counts = {}
        colors = {}
        for row in range(self.species_table.rowCount()):
            item = self.species_table.item(row, 0)
            if item.checkState() == QtCore.Qt.CheckState.Checked:
                label = item.text()
                selected.append(label)
                counts[label] = self.species_table.cellWidget(row, 1).value()
                colors[label] = self.species_table.cellWidget(row, 2).property("plot_color")
        return selected, counts, colors

    def _columns_changed(self, *_):
        ds = self._active_dataset()
        if ds is None:
            return
        # Preserve pending edits when changing cycle or replicate selectors.
        if self.species_table.rowCount():
            for row in range(self.species_table.rowCount()):
                item = self.species_table.item(row, 0)
                if item is None:
                    continue
                name = item.text()
                self._counts[name] = self.species_table.cellWidget(row, 1).value()
                self._current_colors[name] = self.species_table.cellWidget(row, 2).property("plot_color")
            chosen = {self.species_table.item(row, 0).text() for row in range(self.species_table.rowCount())
                      if self.species_table.item(row, 0).checkState() == QtCore.Qt.CheckState.Checked}
        else:
            chosen = set(self.initial.get("selected_species", [])) if self.initial.get("selected_species") is not None else None
        excluded = {self.cycle.currentText(), self.replicate.currentData()}
        columns = [c for c in ds.numeric_columns if c not in excluded]
        self.species_table.setRowCount(0)
        for j, name in enumerate(columns):
            self.species_table.insertRow(j)
            item = QtWidgets.QTableWidgetItem(name)
            item.setFlags((item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                          & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            inferred = infer_glycine_residues(name)
            checked = (name in chosen) if chosen is not None else inferred is not None
            item.setCheckState(QtCore.Qt.CheckState.Checked if checked else QtCore.Qt.CheckState.Unchecked)
            self.species_table.setItem(j, 0, item)
            count = ScrollSafeSpinBox()
            count.setRange(0, 1000)
            count.setValue(int(self._counts.get(name, inferred or 0)))
            count.setToolTip("Number of glycine residues represented by one molecule. Set explicitly when unknown.")
            self.species_table.setCellWidget(j, 1, count)
            color = self._current_colors.get(name, GLYCINE_COLORS[j % len(GLYCINE_COLORS)])
            button = QtWidgets.QPushButton("Color")
            button.setProperty("plot_color", color)
            self._color_button_style(button, color)
            button.clicked.connect(lambda checked=False, btn=button: self._choose_color(btn))
            self.species_table.setCellWidget(j, 2, button)
        self.export_btn.setEnabled(False)

    @staticmethod
    def _color_button_style(button, color):
        button.setStyleSheet(f"background-color: {color}; color: {'white' if QtGui.QColor(color).lightness() < 145 else 'black'}")

    def _choose_color(self, button):
        picked = QtWidgets.QColorDialog.getColor(QtGui.QColor(button.property("plot_color")), self)
        if picked.isValid():
            button.setProperty("plot_color", picked.name())
            self._color_button_style(button, picked.name())
            self.export_btn.setEnabled(False)

    def _palette_changed(self, *_):
        if self._setting_up:
            return
        colors = TAB10 if self.palette.currentText() == "Matplotlib tab10" else GLYCINE_COLORS
        for row in range(self.species_table.rowCount()):
            btn = self.species_table.cellWidget(row, 2)
            color = colors[row % len(colors)]
            btn.setProperty("plot_color", color)
            self._color_button_style(btn, color)
        self.export_btn.setEnabled(False)

    def settings(self):
        names, counts, colors = self._selected_table_config()
        ds = self._active_dataset()
        return {
            "dataset_source": str(ds.source_path) if ds else "",
            "dataset_name": ds.name if ds else "",
            "cycle_column": self.cycle.currentText(),
            "replicate_column": self.replicate.currentData(),
            "selected_species": names,
            "residue_counts": counts,
            "colors": colors,
            "basis": self.basis.currentText(),
            "kind": self.kind.currentText(),
            "palette": self.palette.currentText(),
            "title": self.title.text().strip(),
            "xlabel": self.xlabel.text().strip(),
            "ylabel": self.ylabel.text().strip(),
            "show_legend": self.show_legend.isChecked(),
            "show_replicates": self.show_replicates.isChecked(),
        }

    def _build_result(self):
        ds = self._active_dataset()
        if ds is None:
            raise ValueError("Load a numeric table through General Plot first")
        state = self.settings()
        return build_composition(ds.frame, cycle_column=state["cycle_column"],
                                 replicate_column=state["replicate_column"],
                                 species_columns=state["selected_species"],
                                 residue_counts=state["residue_counts"],
                                 basis=state["basis"])

    def _plot_kwargs(self):
        state = self.settings()
        return {
            "plot_type": state["kind"], "palette": state["palette"],
            "colors": state["colors"], "title": state["title"],
            "xlabel": state["xlabel"], "ylabel": state["ylabel"],
            "show_legend": state["show_legend"],
            "show_replicates": state["show_replicates"],
        }

    def _render_preview(self, *_args, silent=False):
        self.export_btn.setEnabled(False)
        try:
            result = self._build_result()
            figure = plot_composition(result, **self._plot_kwargs())
            if self.canvas is not None:
                self.canvas_layout.removeWidget(self.canvas)
                self.canvas.setParent(None)
                self.canvas.deleteLater()
            if self.figure is not None:
                plt.close(self.figure)
            self.figure = figure
            self.canvas = FigureCanvasQTAgg(figure)
            self.canvas_layout.addWidget(self.canvas)
            self.canvas.draw()
            self.result = result
            self.export_btn.setEnabled(True)
            n_min, n_max = (int(result.mean["n_replicates"].min()), int(result.mean["n_replicates"].max()))
            self.description.setText(
                f"{len(result.cycles)} cycles · {len(result.species)} components · "
                f"{n_min}{'–'+str(n_max) if n_min != n_max else ''} independent reaction(s) per cycle. "
                "All percentages refer to the selected/assigned components only."
            )
        except Exception as exc:
            self.result = None
            self.description.setText(f"Cannot preview: {exc}")
            if not silent:
                QtWidgets.QMessageBox.warning(self, "Composition data", str(exc))

    def _export(self):
        try:
            # Always rebuild with the latest selection; never export stale preview data.
            result = self._build_result()
            ds = self._active_dataset()
            default_stem = f"{ds.name}_composition_{'area' if self.kind.currentIndex()==1 else 'bars'}"
            policy = self.parent()
            default = (policy._export_default_file(default_stem, ".svg")
                       if policy is not None and hasattr(policy, "_export_default_file")
                       else str(Path.home() / (default_stem + ".svg")))
            path, selected_filter = QtWidgets.QFileDialog.getSaveFileName(
                self, "Export composition figure and tables", default,
                "SVG vector (*.svg);;PNG (*.png);;PDF (*.pdf);;TIFF (*.tiff)")
            if not path:
                return
            from lcms_toolkit.plotting.qt_export import normalized_save_path
            path = str(normalized_save_path(path, selected_filter, (".svg", ".png", ".pdf", ".tiff")))
            dest = export_composition(result, path, **self._plot_kwargs())
            from lcms_toolkit.processing.composition import export_metadata
            export_metadata(result, dest, self.settings(), str(ds.source_path))
            if policy is not None and hasattr(policy, "_remember_export_directory"):
                policy._remember_export_directory(dest)
            self.description.setText(f"Exported {dest.name}, mean/SD CSV, per-replicate CSV and analysis metadata")
        except Exception as exc:
            QtWidgets.QMessageBox.critical(self, "Export composition plot", str(exc))

    def closeEvent(self, event):
        if self.figure is not None:
            plt.close(self.figure)
        super().closeEvent(event)
