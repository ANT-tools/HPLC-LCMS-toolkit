# v0.5.4 — Code audit and technical assessment

**Baseline:** v0.5.3 archive only. Reaction Progress/Quantitative Analysis/NMR
Phase 1 and Phase 2 code (v0.6–v0.7) is absent by design.

## Architecture reviewed

- `io/tabular.py`, `io/csv_spectrum.py`: generic table and exported-MS imports;
  automatic encoding/CSV-header detection; source metadata.
- `io/agilent_ms.py`, `io/unified.py`, `io/agilent_hplc.py`,
  `io/agilent_sequence.py`: proprietary/native Agilent MS and DAD ingestion,
  temporary sequence ZIP extraction and cleanup, lazy chromatogram loading.
- `processing/general_plot.py`, `processing/display.py`, `processing/aggregate.py`:
  derived traces, smoothing, reference subtraction, decimation, MS scan caches.
- `plotting/settings.py`, `plotting/ticks.py`, `plotting/markers.py`,
  `plotting/mpl_renderer.py`, `plotting/zoom.py`: serialization, shared plotting
  policies, cursor-centered zoom mathematics, Matplotlib export appearance.
- `chemistry/formula.py`, `chemistry/amino_acids.py`, `chemistry/isotopes.py`,
  `analysis/oligohunter.py`, `analysis/annotations.py`, `analysis/export.py`:
  chemistry calculations, mass matching, diagnostics and export.
- `gui/main_window.py`, `app.py`: Qt routing, live rendering, workers, Spyder
  relaunch, settings dialogs, overlays, annotations.

## Findings addressed in this release

1. **Two renderers, divergent styling:** the live General Plot is pyqtgraph,
   while export is Matplotlib. Both now resolve General Plot marker shapes,
   filled/open states and edge settings from the same policy, and fixed/integer
   tick values use the same positioning function. The Qt SciencePlots preview
   remains an *approximation* of the Matplotlib paper style, not a pixel match.
2. **Publication styling appeared ineffective:** selected SciencePlots styles
   are registered and used in Matplotlib's style context for export. Automatic
   trace colors follow the selected style's cycle. If the package cannot load,
   the program now displays a prominent warning instead of silently asserting
   the requested style is active. User-specified colors and individual settings
   are intentionally honored over preset defaults.
3. **No meaningful point styling:** General Plot now defaults to points only;
   global and per-trace override supports 12 shapes, open/filled markers,
   size, edge color/width, and points / lines+points / lines-only modes.
4. **Fractional ticks on categorical/numeric cycles:** integer-only and fixed
   increment policies plus optional explicit X/Y bounds are shared by live and
   exported figures. Large ranges are thinned to keep labels readable.
5. **Unpredictable wheel zoom:** General Plot implements deterministic X+Y
   pointer-anchored wheel scaling. Rectangle zoom, pan, double-click reset
   remain available. Legacy MS/LC wheel behavior was not changed.
6. **Incorrect 'area' normalization:** `Area to 1` now uses trapezoidal area
   over actual X distances, works for descending X and unequal spacing, and
   never connects missing segments to integrate phantom areas. The previous
   behavior normalized by a sum of absolute Y samples, not area.
7. **Endpoint bias in smoothing:** edge-corrected moving-average and Gaussian
   smoothing avoid zero-padding attenuation, preserve missing measurements,
   and Savitzky–Golay no longer bridges NaN gaps.
8. **Subtraction reproducibility:** duplicate reference X coordinates are
   averaged, invalid X/Y pairs skipped, extrapolation outside reference
   bounds remains NaN, and original arrays are not modified. Derived traces
   retain their per-trace display settings.
9. **Nonpositive OligoHunter windows:** a baseline-corrected window containing
   only nonpositive values no longer reports an observed m/z. Such a window
   remains `No signal` rather than a spurious candidate. Search evidence
   thresholds, oligomer chemistry and isotope support labels are unchanged.
10. **Mass-window search sorting contract:** all `MassScan` spectra are made
    monotonic in m/z at construction; sorting happens once, with intensity
    values reordered identically. Non-finite MS arrays and invalid neutral
    masses/tolerances now fail early with clear errors.
11. **Prepared MS cache memory:** a ~384 MiB prepared-matrix LRU budget prevents
    repeated analyses from retaining arbitrarily large matrices in memory.
    Large *single* runs may still require substantial working memory while
    aggregation takes place.
12. **Display decimation and missing data:** long-trace previews preserve NaN
    sentinels, reducing false visual connections across missing observations.
    Mathematical analysis and figure export use full-resolution source arrays.

## Verification

- Run `PYTHONPATH=src python -m pytest -q` in the release root.
- The audit includes synthetic numerical input tests for ticks, point-style
  mapping, Matplotlib line artists and SVG export, area normalization, smoothing,
  subtraction, missing-data downsampling, cursor-anchored zoom, m/z sorting,
  oligomer formulas and mass-window status.
- Static source compilation and package building are separate checks.
- No real research datasets were packaged or used as synthetic examples.

## Known limitations and remaining work

- **GUI interaction is not fully validated here.** This build environment does
  not contain PySide6/pyqtgraph, SciencePlots or a Windows GUI. Live mouse and
  rendering behavior must be smoke-tested on a lab Windows/Spyder environment.
  Automated coverage is concentrated in the non-GUI scientific modules; the
  GUI entrypoints cannot be executed headlessly here.
- The pyqtgraph preview approximates the selected Matplotlib/SciencePlots
  publication style. Export applies the registered Matplotlib style directly;
  expect minor differences in font metrics, antialiasing and margins.
- The plotting editor is still a large single Qt module. A future release
  should extract dedicated view/controllers to improve testability and
  maintenance without changing workflows.
- Generic data-point annotations, multi-panel figure templates, generic
  regression/fit layers and fully re-openable General Plot projects are not
  yet part of v0.5.4. The program should not be described as feature-identical
  to OriginPro or Igor Pro.
- Very large Agilent ZIP archives and single aggregated scans can still cause
  substantial peak working-memory usage; a streaming/out-of-core backend is a
  larger follow-up.
- OligoHunter reports **mass-window evidence**, not chemical identification.
  MS1 alone cannot distinguish sequence isomers/isobars; natural-isotope
  matches may strengthen but cannot prove assignments. The default
  amino-acid oligomer model assumes condensation with loss of `(n-1)H2O`.
- Negative-intensity windows are now correctly treated as non-detections for
  OligoHunter. As before, quantitative intensity values are not calibrated
  concentrations, and HPLC detector signals of unlike units should not be
  interpreted as directly comparable without normalization.

## Lab acceptance checklist

1. Start v0.5.4 from Spyder, close and reopen without restarting kernel.
2. Load two general CSV/DPT files simultaneously; confirm both traces are
   selectable, overlay and separate synchronized views work, and reference
   subtraction can use a trace from a different file.
3. In General Plot choose **Plot editor → Trace → Points only**, set triangle,
   open markers, size 9; confirm display and PDF/SVG match the point semantics.
4. Change publication style between Toolkit default, Science, Nature and IEEE.
   Confirm the live preview changes and exported SVG/PDF reflect the selected
   preset. If a dependency warning appears, install SciencePlots into the
   same Conda kernel used by Spyder and retry.
5. Choose **Axes → X tick labels → Integers**; set **Manual X range** 3 to 5.
   Confirm the live and exported labels read 3, 4, 5 (no fractions).
6. Wheel zoom near a chosen point, rectangle zoom, pan, double-click reset,
   and change plot settings while zoomed: verify ranges stay consistent.
7. Test each smoothing option on synthetic data; verify original trace remains
   available, missing values are not invented, and subtraction extrapolation
   is NaN, not zero.
8. Open a previously validated Agilent run, toggle MS/DAD views, select a
   chromatographic RT window, regenerate MS, confirm peak annotations work.
9. Run a known OligoHunter monomer series, export CSV/XLSX, verify all expected
   masses and that evidence-class explanations remain unchanged.
