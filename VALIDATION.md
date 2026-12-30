## v6.3.0 amide exchange validation (2026-12-30)

- Full automated regression: **206 passed, 6 skipped** in a Linux/headless Python environment; skipped tests require unavailable PySide6 and Qt window rendering.
- Verified all 20 canonical alpha-amide formula/mass conversions; n=1,2,3,20; both polarities via existing ion_mz; pGlu, N-acetyl and methyl-ester terminator formulas, plus mixed amide compositions and session UI source checks.
- Python source compileall and Python wheel packaging completed.
- Live Windows GUI, particular Agilent .D scans, and actual source spectra have **not** been validated with this update. Do not merge the draft PR until a Windows smoke test passes.

## v6.1.7 — performance/lifecycle audit

- Full Linux/headless test suite: **180 passed, 5 skipped** (PySide6 GUI integration unavailable here).
- Session v2 tests: lossless numeric data, old embedded file compatibility, shared checkpoint assets, cache reuse without repacking, missing/corrupt asset failure, archive path sanitization and cleanup safety.
- Spyder launcher tested with a simulated Qt host to check repeated window creation and event-loop ownership; *this does not validate native Windows Qt stability*.
- Synthetic 400k-point × 2-scan benchmark documented in `V617_TOOLKIT_AUDIT.md`.
- Run `python tools/check_v617_qt_lifecycle_windows.py` and repeat Spyder `%runfile` manually on the Windows lab PC.

## v6.1.5 — compact annotation workspace and OligoHunter labels

- MS annotation panel now provides separate **Manual annotations**, **Automatic m/z labels**, and **Defined peaks** sub-tabs, so tables no longer compete vertically for space.
- **Hide details / Show details** enlarges the Qt spectrum without closing the underlying analysis. The panel visibility, annotation sub-tab, and marker default are saved in `.hplcms` sessions.
- A per-run **marker style** toolbar applies Circle, Vertical line, or None to selected annotations or all annotations of the active MS run; different injections are not modified. The chosen style is also used for new annotations.
- Display-only OligoHunter peak labels use three-letter amino-acid codes with true Unicode subscripts (Ala₂, Ala₆, Gly₁₀) for known amino acids. Calculated masses and raw search-target names/CSV exports are unchanged.
- Hovering over a **closed** dropdown no longer changes its selection with the mouse wheel; scrolling can reach the enclosing scroll panel. Open dropdowns still support wheel navigation.
- No scientific processing formulas, evidence thresholds, input files, or existing sessions were changed.
- Windows/PySide6 interaction must be checked using the included Qt smoke test; Linux automated tests alone do not validate the live GUI.

## v6.1 — Composition analysis verification

- 125 passed / 1 skipped on Python 3.13 Linux headless, using `PYTHONPATH=src python -m pytest -q`.
- v6.1 tests cover 100% normalization, residue weighting, DKP assumptions, independent-reaction sample SD, partial replicates, nonconsecutive/categorical cycles, area coordinates, unsafe/missing input handling, per-species exports, and session metadata.
- Qt CompositionDialog compiled but not runtime-tested on Windows (PySide6 unavailable on the build host). Run `python tools/check_v610_qt_windows.py` inside your existing Analysis Engines Conda environment.
- All demonstration datasets and plots are synthetic. Raw NMR/FID files are not decoded by this composition pipeline.

# v6.0.0 testing status

Automated suite: **102 passed, 1 skipped** in the Linux build environment (Python 3.13). The skip covers Windows/Qt integration because PySide6 is unavailable in that environment. The compiled wheel was built successfully.

To verify on your Windows machine with Analysis Engines, run:

```bat
python tools\check_v600_qt_windows.py
python -m pytest -q
```

Then manually test File → Save/Open session and General Plot → Error bars / bands… using imported Agilent MS and at least one original multi-column dataset.

Historical validation notes follow below.

---

# v0.4.2 validation

## Automated regression suite
Run from Anaconda Prompt in the source folder:

```bat
conda activate lcms-toolkit
set PYTHONPATH=src
pytest -q
```

The release build passes 29 automated non-GUI tests. New v0.4.2 tests cover cached RT-window aggregation and peak-preserving display decimation in addition to the existing OligoHunter, chemistry, CSV, unified Agilent, HPLC, overlay, plotting, and export tests.

## Lab-PC GUI smoke test

### Unified mixed HPLC/MS run
- [ ] launch v0.4.2;
- [ ] open the previously working `synthetic_sequence` sequence;
- [ ] confirm the selected injection exposes both **Mass spectrum** and **Chromatogram / DAD** when both are present.

### Performance
- [ ] opening a large run leaves the window responsive while loading;
- [ ] switch repeatedly between full-run and several RT windows;
- [ ] confirm subsequent RT-window MS aggregation is noticeably faster after the first aggregation for that polarity;
- [ ] changing plot formatting does not reparse the raw file.

### Multiple DAD/chromatogram traces
- [ ] switch to Chromatogram / DAD;
- [ ] check two or more items in **Visible traces**;
- [ ] confirm all checked traces are displayed with a legend;
- [ ] uncheck one trace and confirm only its display disappears;
- [ ] export the plot and confirm all currently visible chromatograms are included.

### Interactive LC-MS region
- [ ] in a mixed LC-MS injection, click **Drag RT region on plot**;
- [ ] drag over a chromatographic peak;
- [ ] confirm a shaded region remains visible with numerical RT bounds;
- [ ] drag a region boundary and confirm the displayed RT bounds update;
- [ ] select MS polarity and `mean`;
- [ ] click **Show MS from region**;
- [ ] confirm the program switches to Mass spectrum, disables Full run, fills Start/End with the selected RT bounds, and displays the aggregated MS spectrum;
- [ ] return to Chromatogram / DAD and confirm the RT selection is retained for the current injection;
- [ ] repeat using `sum`.

### Existing interaction regression
- [ ] mouse wheel rescales Y only;
- [ ] box zoom/pan still work;
- [ ] double-click resets the view;
- [ ] peak definition/annotation still works;
- [ ] OligoHunter still runs and exports;
- [ ] overlays and SciencePlots exports still work.

If a GUI item fails, copy **Help → System diagnostics** plus the traceback/error text.


## v0.4.2 GUI refinement checklist

- [ ] Open a mixed Agilent LC-MS run and confirm the initial MS view appears before DAD parsing is requested.
- [ ] Switch to Chromatogram / DAD once; confirm loading occurs, then switch MS ↔ DAD repeatedly and confirm subsequent switches are fast.
- [ ] Check 2–4 DAD channels and confirm each appears in its own vertically stacked plot with synchronized retention-time axes.
- [ ] Switch Multiple-channel view to Overlay selected traces and confirm the legacy overlay view still works.
- [ ] Enable Drag RT region on plot, drag in any DAD panel, and confirm the selected band appears on all panels and can generate the corresponding MS spectrum.
- [ ] In MS view confirm strongest peaks receive automatic m/z labels; change count/threshold and zoom to verify visible-range relabeling.
- [ ] Ctrl+click multiple chromatographic peaks, annotate them from the LC peaks & annotations tab, edit colors/labels, and confirm channel awareness.
- [ ] Export separate multi-DAD plots and confirm LC annotations and RT selection are preserved.

## v0.5.0 General Plot smoke test

- [ ] Open a normal comma-delimited CSV with `General CSV / table plot…`.
- [ ] Open a UTF-16/tab-delimited table.
- [ ] Choose a numeric X column and two Y columns.
- [ ] Confirm overlay mode displays both traces.
- [ ] Confirm separate mode creates synchronized X-axis plots.
- [ ] Change one trace color/linewidth/offset with `Edit trace…`.
- [ ] Apply Maximum-to-100% normalization and confirm source data are unchanged after returning to None.
- [ ] Select a sample and reference trace and create a subtraction-derived trace.
- [ ] Smooth a selected trace with Savitzky–Golay and verify a derived trace is added.
- [ ] Export with Toolkit default and Science publication styles.
- [ ] Double-click after zooming and confirm the view resets.


## v0.5.2 General Plot / DPT smoke test
1. Open a headerless two-column `.dpt` trace using **General table / CSV plot…**.
2. Confirm the file appears immediately as a trace without pressing **Add checked Y**.
3. Confirm the first numeric column is the default X axis and the second is the plotted Y signal.
4. For a wider table, confirm X/Y assignment remains explicit.

## v0.5.3 focused smoke test

1. In Spyder, run `run_gui.py`, close the Qt window, then run `run_gui.py` again **without restarting the kernel**.
2. Open General Plot and multi-select two or more two-column files in the same file dialog; all should appear as datasets and traces.
3. Load another General Plot file in a second operation; earlier datasets/traces should remain.
4. Select a sample trace, choose a reference trace originating from another loaded file, and run subtraction.
5. In General Plot overlay mode, change Plot Settings title/X label/Y label/background and confirm the interactive plot updates after accepting the dialog.
6. Export the General Plot overlay and confirm the custom title/X/Y labels match the interactive settings.


## v6.1.1 export polish

`tests/test_v611_export_polish.py`: pure pixel-layout and collision avoidance, Matplotlib label placement and SciencePlots tick/spine visibility, style deserialization, export-only pen restoration on failure. Optional Qt live export check skips when PySide6 and pyqtgraph are absent. Manual Windows/Spyder confirmation remains necessary for actual Qt SVG/PNG appearance.

## v6.1.2 MS annotation positioning

- `PYTHONPATH=src python -m pytest -q`: **140 passed, 2 Qt-dependent skipped**.
- Synthetic Matplotlib 300-DPI regression figure generated and manually inspected.
- Matplotlib mass-label X alignment, callout offset, collision handling,
  Qt visible-range conversion and backwards-compatible PlotSettings tested.
- Python wheel built successfully.
- Qt/pyqtgraph cannot be installed in the build environment (network disabled);
  the Windows smoke test in `tools/check_v612_ms_labels_windows.py` is required.
- Measured intensities, m/z and OligoHunter scientific algorithms unchanged.

## v6.1.3 connected annotation callouts

- Backend layout tests: ring/apex geometry, short label gap, added stem if text moves vertically, no horizontal movement of annotation/mass labels.
- `python tools/check_v613_callouts_windows.py` uses synthetic spectra to verify annotation stems originate at their true m/z/intensity peak tips and remain connected after Y zoom; saves `release/v613_annotation_smoke/connected_ms_callouts.{png,svg}`.
- Actual Qt live rendering needs Windows validation; Python scientific calculations and the axis configuration are unchanged.

## v6.1.4 interactive MS annotation layer (development candidate)
- Independent red MS annotation text is draggable in the Qt viewport and retained as `label_x`/`label_y` in the unchanged `.hplcms` schema.
- The circle/line marker stays with the original peak, and live connector geometry follows the text.
- Automatic m/z labels have a per-spectrum manual Show/Hide control table; the settings are saved as `hidden_auto_mz` in session `ui_state`.
- Matplotlib respects these hidden-auto-label preferences and exact user-edited manual text positions.
- No pyqtgraph/PySide6 installation was available in the build runner; actual Windows GUI interaction and Qt SVG/PNG exporting remain unverified.

## v6.1.6 source-based exports and scroll-safe numeric inputs

- Source compilation: passed.
- Pytest: **168 passed, 5 skipped**, including one new Qt smoke test skipped in the headless environment.
- Actual Windows/Spyder wheel propagation, `QSettings` native persistence and file dialogs require user validation; see `tools/check_v616_export_prefs_windows.py`.
- No changes to scientific peak matching or quantitative algorithms.
