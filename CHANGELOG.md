## v6.3.0 — Amino-acid amides and NH₃ exchange

- OligoHunter now has independent **Amino-acid amides (−NH₃)** and **Mixed AA amides (−NH₃)** target-definition modes; all six old mode indices are preserved.
- Calculate α-amino-acid amide molecular formulas from all canonical/custom library acids (`−O+N+H`); each peptide-forming amide substitution loses **NH₃** (17.026549 Da) instead of H₂O. Resulting chains retain one C-terminal **–CONH₂**.
- New amide-aware terminal initiator logic: acid-based N starters lose H₂O, C-terminal free-amine blocks attached to an amide chain lose NH₃, built-in methyl-ester capping converts CONH₂ to COOMe rather than adding CH₂ to an amide.
- Readable target labels (e.g., Gly₃–NH₂, pGlu–Ala₂–NH₂); results and report legends state which loss mechanism was used; old unmodified searches and target calculations remain unchanged.
- Persist amide-mode selection and mixed-amide selections in `.hplcms` sessions; include smoke tests, formula/mass regression tests and new guide.
- These are **theoretical backbone mass compositions**, not evidence that amide exchange or a specific coupling mechanism occurred experimentally.

## v6.2.0 — Terminal chemistry for OligoHunter

- Model one optional N-terminal group and one optional C-terminal group for a repeat-unit series or mixed-amino-acid composition.
- Distinguish **full terminal building blocks** (one added residue and one extra −H2O) from **additive caps** (elemental delta only, no extra condensation).
- Presets: pyroglutamic acid; N-acetyl cap; N-acetylated amino acids from the installed 20+ AA library; C-terminal methyl ester; methyl-esterified amino acids from that library.
- Custom terminal building blocks and end caps from empirical formula or exact neutral mass; mass-only predictions omit theoretical isotope matching.
- New `n_terminal`, `c_terminal`, and `total_residues` OligoHunter table fields and terminal chemistry metadata in workbook / CSV legend.
- GUI entry via **Initiators / terminal caps…**, stores settings in `.hplcms` sessions, optional search of both modified and ordinary chains.
- Existing unmodified mass formulas and scientific classification thresholds are unchanged.

## v6.1.7 — session I/O performance, background autosave and Spyder lifecycle

- Fast, lossless incremental sessions: v2 `.hplcms` manifest + immutable `.assets` data cache, with shared auto-recovery snapshots.
- Background save/load workers avoid synchronous disk compression and decompression in the GUI thread.
- Skip autosaves when no changes were made since the last checkpoint; improve save/close worker safety.
- Preserve old self-contained v1 sessions; support explicit standalone snapshot and portable-originals copies without replacing the working project.
- Use IPython/Spyder Qt event-loop integration rather than nested `app.exec()`, with safe relaunch after closing a toolkit window.
- Include read-only asset-cache diagnostics, opt-in unused-asset cleanup, Qt lifecycle smoke test, and detailed performance audit.
- No scientific algorithm changes. Windows native GUI verification is required before release to main.

## v6.1.6

- Protect all MS/General Plot numeric spin boxes from accidental wheel editing (Ctrl+wheel permits intentional changes). Include composition controls.
- Set automatic plot titles from imported run filenames while preserving custom plot titles and existing scientific data.
- Suggest source-based filenames for Qt, Matplotlib and OligoHunter exports, including the sample/polarity.
- Save last export directory in user-scoped QSettings and reuse it in all export dialogs (including composition, trace CSV, style presets and session Save As); fallback to user Documents, not code directory.
- Add pure-Python regression tests and optional Windows Qt smoke test.

## v6.1.5 — compact annotation workspace and OligoHunter labels

- MS annotation panel now provides separate **Manual annotations**, **Automatic m/z labels**, and **Defined peaks** sub-tabs, so tables no longer compete vertically for space.
- **Hide details / Show details** enlarges the Qt spectrum without closing the underlying analysis. The panel visibility, annotation sub-tab, and marker default are saved in `.hplcms` sessions.
- A per-run **marker style** toolbar applies Circle, Vertical line, or None to selected annotations or all annotations of the active MS run; different injections are not modified. The chosen style is also used for new annotations.
- Display-only OligoHunter peak labels use three-letter amino-acid codes with true Unicode subscripts (Ala₂, Ala₆, Gly₁₀) for known amino acids. Calculated masses and raw search-target names/CSV exports are unchanged.
- Hovering over a **closed** dropdown no longer changes its selection with the mouse wheel; scrolling can reach the enclosing scroll panel. Open dropdowns still support wheel navigation.
- No scientific processing formulas, evidence thresholds, input files, or existing sessions were changed.
- Windows/PySide6 interaction must be checked using the included Qt smoke test; Linux automated tests alone do not validate the live GUI.

## v6.1.4 — manual MS annotation layer and auto-label visibility
- Free drag of red MS annotation text; ring remains at original measured peak, dynamic connector follows.
- Per-peak m/z auto-label show/hide list, bulk controls and session persistence.
- Matplotlib export respects user-hidden auto labels and explicit dragged text locations.
- No scientific signal modifications.

## v6.1.3 — annotation-only callout repair

- Qt MS annotation circles are connected to their real peak tips by a thin leader, even during zoom.
- User text labels are placed close to their callout rings; if collision avoidance moves the text higher, a second slim leader preserves the association.
- Avoid moving automatic m/z labels through multiple levels, which made labels appear attached to the wrong nearby peak. Hide crowded automatic labels instead.
- No changes to axis styles, plot limits, spectrum intensity, MS analysis, or session formats.
- Windows Qt rendering still requires verification.

## v6.1.2 — restore peak annotation integrity (development hotfix)

- **Qt:** MS circular annotation rings no longer conceal their measured peak apex; high-contrast hollow circles sit 16 display pixels above the apex and track zoom.
- **Qt and Matplotlib:** m/z labels stay vertically aligned to their true peaks. Automatic labels that cannot fit without collision hide instead of wandering horizontally; explicit manual positions remain fixed.
- **Matplotlib:** single-MS publication exports match the active Qt zoom by default; optional full-range export remains available in Plot settings.
- **Matplotlib:** MS marker rings use thin leader callouts; labels are laid out at the final export DPI and avoid annotation rings.
- Added tests for m/z alignment, ring offset and DPI-consistent figure rendering, plus a Windows Qt smoke-test tool.
- No scientific calculation changes; Windows Qt visual confirmation still pending.

## v6.1.1 — annotated MS export quality (development patch)

- Opaque MS/LC peak annotation circle interiors, with stronger visible marker edges in Qt and Matplotlib.
- Optional, default-on single-MS Qt export-only contrast emphasis; on-screen style is restored even after failed exports.
- Collision-aware Qt and Matplotlib MS label placement, with manually positioned annotations protected.
- SciencePlots top/right axes controls now also remove the corresponding major/minor ticks and labels.
- No scientific algorithms, session schema, or measured intensities changed.

## v6.1.0 — Composition plotting

- Added 100% stacked categorical bars, stacked areas across numeric cycles and separate component trends ± SD.
- Support explicit molecule-versus-residue normalization with editable glycine-residue weights and DKP assignments.
- Accept independent reaction replicates and calculate per-cycle sample SD without treating timepoints as replicates.
- Added dedicated Matplotlib/Qt composition preview, SVG/PNG/PDF/TIFF figure and CSV/metadata export.
- Save composition builder state in version-1 `.hplcms` analysis sessions.
- Kept direct-inject MS Qt export and v6.0 scientific features intact.

# Changelog

## v0.5.7 — Qt and publication export corrections

- Follow-up SVG fix: use the Qt viewport's native size and screen logical DPI
  for vector export, preventing outsized, clipped tick labels on Windows.
- PNG fix: separate painter font/layout DPI from PNG physical-resolution metadata,
  so increasing exported image resolution does not enlarge text disproportionately.
- Strengthened SVG font-geometry regression checks; Windows smoke-test artifacts
  are preserved for visual inspection.

- New `Export current view` command produces high-resolution Qt PNG or vector QtSvg SVG from the visible plot, preserving current zoom and annotations.
- Right-click plot menu now routes to the toolkit exporters instead of pyqtgraph's version-sensitive built-in SVG/image exporters.
- Separate `Export publication figure` action retains Matplotlib full-data export and optional SciencePlots styles.
- Publication styles now keep their default axes, ticks, fonts and background when those toolkit settings were not customized.
- Added pixel-size guards, DPI metadata, explicit error handling, and synthetic regression/smoke tests.
- No changes to HPLC, MS, OligoHunter, batch-search or Raman numerical algorithms.



## v0.5.6 — Raman General Plot extension

- Renishaw single-spectrum WDF1 import (binary DATA and XLST blocks; validated against matching text exports).
- Raman TXT `#Wave` and `#Intensity` header interpretation without dropping the first measurement.
- Non-destructive Raman baseline correction: AsLS and rolling-percentile methods, adjustable parameters.
- Original, estimated baseline, and baseline-corrected traces in the General Plot workspace.
- Numeric CSV export with processing metadata JSON.
- Existing HPLC, MS, OligoHunter and style/zoom controls preserved.
- No additional mandatory dependencies; SciPy was already required.

## 0.5.4 — Audit and standalone General Plot refinement

- Cursor-anchored X/Y wheel zoom in General Plot, retaining rectangle zoom,
  pan and double-click reset.
- Point-only default, 12 supported point symbols, filled/open, marker sizes,
  edge width and per-trace marker overrides; shared symbol policy for preview
  and Matplotlib publication export.
- Integer-only/fixed-step ticks and manual axis bounds applied in both live
  plot and exported figures. Large numeric ranges are thinned for readability.
- Live SciencePlots palette/background/line-width preview; real SciencePlots
  style context remains active on export, with explicit missing-package warnings.
- Fixed `Area to 1` normalization to genuine X-aware trapezoidal area.
- Smoothed endpoints no longer bias to zero; missing values are preserved.
- Reference subtraction averages duplicate reference X entries and remains
  non-destructive; non-overlapping X results remain NaN.
- Prevented point decimation from visually bridging missing data gaps.
- OligoHunter rejects nonpositive target-window signals and invalid masses;
  MS scans are sorted in m/z once at construction; search evidence thresholds
  are unchanged.
- Added prepared-MS-cache memory cap and comprehensive synthetic regression
  tests; supplied a code audit and lab acceptance guide.
- Built entirely from v0.5.3; v0.6–v0.7 Phase 1/2 features remain abandoned.

## 0.5.3

### Fixed / improved — General Plot
- General Plot file selection now behaves as a true multi-file workspace: all selected tables remain registered instead of the latest load replacing earlier datasets.
- Newly opened tables are appended to the current General Plot session; duplicate source files are ignored rather than duplicated.
- Simple two-column files selected together are all auto-plotted, not only the first table.
- Reference/background subtraction can choose any loaded trace, including traces originating from different files; interpolation onto the target X grid remains non-destructive.
- Added **Clear workspace** for explicitly resetting General Plot datasets/derived traces.
- General Plot overlay display now respects Plot Settings title, X-axis label, Y-axis label, background, grid, axes and typography.
- Plot editor now offers an explicit option to apply global linewidth/style/opacity (and optionally color) to the currently plotted General/Overlay traces without removing per-trace editing.
- General Plot and Overlay Manager exports now use the edited Plot Settings axis labels/title.

### Fixed — Spyder / Jupyter Qt lifecycle
- Reuse the existing `QApplication` across repeated launches in the same Python process.
- Removed launcher `SystemExit`, allowing the Qt window to be closed and reopened with Spyder `%runfile` without restarting the kernel.
- Re-running the launcher closes/disposes a still-existing old toolkit window before creating the new `MainWindow`.
- Standalone terminal launching remains supported; the toolkit owns/runs the Qt event loop only when it created the `QApplication`.

### Scientific behavior
- No OligoHunter, LC/MS parsing, subtraction mathematics, or smoothing algorithms were changed in this patch.

## 0.5.2

### Fixed
- General Plot now explicitly supports `.dpt`, `.dat`, and `.xy` text traces in the file picker.
- Headerless two-column numeric files are plotted immediately after opening instead of requiring the user to manually choose/check the sole Y column and click **Add checked Y**.
- The selected X column is no longer duplicated in the Y-column checklist.

### Validation
- Tested against the supplied `example_two_column.dpt` trace (1,764 comma-delimited X/Y rows).


## 0.5.1

### Fixed
- Fixed startup failure on pyqtgraph versions whose `GraphicsLayoutWidget` constructor does not accept a `background=` keyword.
- Added a version-tolerant background setter for the multi-plot HPLC/General Plot graphics widget.

## 0.5.0

### Added
- Standalone **General CSV / table plot** workspace for arbitrary CSV/TSV/TXT scientific data.
- Automatic encoding and delimiter detection, including UTF-16 tabular exports and headerless numeric tables.
- Explicit X-column and multiple-Y-column selection.
- Multi-file trace workspace with overlay or synchronized separate plots.
- Non-destructive reference/signal subtraction with X-grid interpolation.
- Savitzky–Golay, moving-average and Gaussian smoothing as derived traces.
- Display normalization (maximum to 100% or area to 1) and stack offsets.
- Per-general-trace label, color, linewidth, linestyle, opacity and vertical offset.
- General Plot export through the existing Matplotlib/SciencePlots publication pipeline.

### Scientific behavior
- Existing OligoHunter calculations and evidence thresholds are unchanged.
- General Plot transformations never overwrite imported source arrays.

### Known limitation
- MS and LC annotations remain scientific-data-specific in v0.5.0; generic arbitrary-X/Y point annotation is not yet implemented.


## v0.4.2

### Added
- separate synchronized multi-DAD chromatogram panels with optional overlay mode
- automatic strongest-peak m/z labels with top-N and relative-intensity controls
- channel-aware LC peak definition and persistent LC annotations
- LC annotation export for both overlay and separate-subplot chromatogram figures

### Performance
- lazy Agilent chromatography/DAD decoding on first chromatogram view
- preserve loaded MS and chromatogram state while switching signal families
- vectorized peak-preserving display decimation for long detector traces
- reduced duplicate GUI refreshes when changing signal families/channels

### Scientific behavior
- OligoHunter classification thresholds, mass calculations and isotope-scoring behavior are unchanged from v0.4.1.
- automatic MS m/z labels and display decimation are visualization-only.

## v0.4.1

### Performance / backend
- Added cached native-MS common-grid preparation and prefix-sum mean/sum aggregation for fast repeated RT-window queries.
- Vectorized m/z-bin placement within each scan and replaced OligoHunter full-array target masks with indexed sorted-m/z window lookups.
- Added a small GUI-level aggregated-spectrum result cache for repeated identical views.
- Added background file-loading workers so Agilent/CSV parsing does not block the Qt event loop.
- Added display-only peak-preserving decimation/downsampling for dense interactive MS/chromatogram traces; quantitative arrays and exported figures remain full resolution.

### Multi-DAD visualization
- Added a checkable Visible traces list for simultaneous DAD/HPLC channel and wavelength display.
- Added multi-trace legend/export support in the normal chromatogram view.

### Interactive LC-MS RT selection
- Added drag-to-select chromatographic retention-time regions using a persistent, movable shaded region.
- Added polarity and mean/sum/median/max controls for generating an MS spectrum directly from scans inside the selected LC region.
- The selected region synchronizes with the existing manual Start/End MS time controls and remains editable when returning to the chromatogram.

### Scientific behavior
- No OligoHunter evidence thresholds, mass formulas, isotope rules, or raw-data values were changed. Performance changes preserve the existing aggregation semantics.

## v0.4.0

### Unified data workflow
- Replaced separate MS/HPLC import choices with unified **Open data file(s)…** and **Open data folder…** workflows.
- Added `io.unified` loader that inspects each Agilent `.D` once and attaches native MS plus supported chromatographic/DAD channels to the same `Injection` object.
- Added a per-injection **View** selector for Mass spectrum vs Chromatogram / DAD.
- Runs containing MS default to the MS view, preserving a natural direct-inject workflow even when incidental UV channels are attached.
- OligoHunter remains an MS analysis mode rather than a file-loading mode.

### Plot editor / SciencePlots
- Expanded plot settings into an Igor-style multi-tab editor.
- Added trace linewidth, linestyle, opacity, background, font sizes, axes/spines, grid, legend, figure dimensions, DPI, transparent export, and reusable JSON style presets.
- Added SciencePlots export presets: Science, Nature, IEEE, with `no-latex` enabled by default.
- Added independent overlay-trace linewidth, style, opacity, and per-trace vertical offset.
- Added TIFF plot export.
- Added double-click plot reset while retaining the explicit Reset View button.

### Peak definition and annotation
- Added `DefinedPeak` model and define-first workflow.
- Ctrl+click now defines/selects peaks instead of immediately opening an annotation dialog.
- Added multi-peak selection and batch conversion of defined peaks to annotations.
- Annotations now support line/circle/no marker and optional manual label X/Y positions in addition to label, assignment, notes, color, visibility, and label visibility.

### Diagnostics / installation
- Added Help → System diagnostics with copyable dependency/capability information.
- Added Anaconda Prompt-first installation guide.
- Added SciencePlots dependency.

### Scientific behavior
- Existing OligoHunter mass-series, evidence-class, formula/isotope, amino-acid, ChemDraw, and result-export algorithms are unchanged from v0.3.x.

## v0.3.1
- Fixed HPLC loading failure caused by the unrelated PyPI `rainbow` package shadowing `rainbow-api`.
- Added explicit dependency diagnostics for the collision.

## v0.3.0
- Added multi-trace overlays, persistent MS annotations, OligoHunter column controls, and initial Agilent HPLC visualization.

## v0.2.x
- Added CSV import, formula/amino-acid/ChemDraw inputs, isotope evidence, wheel Y scaling, richer OligoHunter export, and theme fix.

## v0.1.x
- Initial native Agilent direct-inject parser and OligoHunter prototype; improved zoom and evidence terminology.


### v0.5.7 — direct-injection MS export refinement (development candidate)
- Qt visual style now the default toolbar export for single MS spectra;
  Matplotlib remains an explicit alternative. General Plot, HPLC/DAD, and
  overlays keep Matplotlib as the primary export.
- Qt PNGs now rasterize from the Qt SVG vector drawing, at independent
  default resolution of 600 DPI; user-adjustable via plot settings.
- Qt SVG retains screen-layout typography; export and current plot ranges
  are not modified, and the previous PDF/TIFF Matplotlib options remain.
- No changes to the MS, LC/DAD, OligoHunter, or Raman numerical algorithms.

## v6.0.0 — sessions and uncertainty

- Saved `.hplcms` project archives with versioned JSON and numeric snapshots; optional embedded original datasets and portable raw data; automatic 5-minute checkpoints after an explicit save.
- Restored MS scans, HPLC/DAD, General Plot tables/traces, labels, annotations, OligoHunter results and parameters, overlays, active view, plot configuration and zoom.
- Added General Plot fixed/percentage/column-derived XY uncertainties and replicate mean ± SD/SEM/t-95%CI/range; Qt error bars/bands and matching Matplotlib publication figures.
- Uncertainty is separate from original data; normalized plot views scale uncertainty, additive offsets do not.
- Existing Conda environment startup scripts no longer create a toolkit-specific environment.
- Kept all existing v0.5.7 Qt/600-DPI export behavior and scientific calculations.
