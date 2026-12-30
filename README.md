## New in v6.3.0 — Amino-acid amide oligomers

OligoHunter can now search oligomers of **α-amino-acid primary carboxamides** formed with loss of **NH₃ per peptide-forming bond**, in separate single-amide and mixed-amide target modes. Products retain a C-terminal amide, e.g. Gly₂–NH₂. Terminal pGlu/acetyl/ester options retain chemically distinguished mass losses. See [V630_AMIDE_EXCHANGE_GUIDE.md](V630_AMIDE_EXCHANGE_GUIDE.md) before interpreting any matches. The 6.2.0 ordinary H₂O-loss search remains available.

# v6.2.0 — Terminal initiators and end-specific oligomer mass search

**New:** OligoHunter supports N-terminal pyroglutamic acid, N-acetylated amino-acid starter residues, methyl ester amino-acid end residues, direct acetyl and methyl ester caps, and custom formula/mass terminal groups. Search both modified and unmodified oligomers if desired. Full formula/isotope predictions and `.hplcms` session state preserve terminal choices. Read [`V620_TERMINAL_INITIATORS_GUIDE.md`](V620_TERMINAL_INITIATORS_GUIDE.md).

**Compatibility:** This is a Python/Spyder development build on v6.1.7. Run in your existing Analysis Engines Conda environment, not a new environment. The Qt GUI still needs Windows validation. Do not overwrite your known-good version.

# v6.1.7 — session performance and Spyder restart candidate

**New:** nonblocking, content-addressed session autosave and session load; safe reuse of imported MS data; explicit self-contained exports; improved Spyder Qt lifecycle. See [`V617_PERFORMANCE_SESSION_GUIDE.md`](V617_PERFORMANCE_SESSION_GUIDE.md) and [`V617_TOOLKIT_AUDIT.md`](V617_TOOLKIT_AUDIT.md) for caveats and testing. This source release uses your existing Analysis Engines Conda environment. The scientific processing algorithms remain unchanged.

## v6.1.6 — export defaults and scroll-safe numeric controls

Hover-scrolling numeric controls no longer changes OligoHunter or plotting settings. Newly loaded files set the initial plot title from their source filename; Qt/Matplotlib/OligoHunter exports suggest source-based filenames and reuse the last successful export directory across Spyder sessions. See `V616_EXPORT_WORKFLOW_GUIDE.md`.

## v6.1.5 — compact annotation workspace and OligoHunter labels

- MS annotation panel now provides separate **Manual annotations**, **Automatic m/z labels**, and **Defined peaks** sub-tabs, so tables no longer compete vertically for space.
- **Hide details / Show details** enlarges the Qt spectrum without closing the underlying analysis. The panel visibility, annotation sub-tab, and marker default are saved in `.hplcms` sessions.
- A per-run **marker style** toolbar applies Circle, Vertical line, or None to selected annotations or all annotations of the active MS run; different injections are not modified. The chosen style is also used for new annotations.
- Display-only OligoHunter peak labels use three-letter amino-acid codes with true Unicode subscripts (Ala₂, Ala₆, Gly₁₀) for known amino acids. Calculated masses and raw search-target names/CSV exports are unchanged.
- Hovering over a **closed** dropdown no longer changes its selection with the mouse wheel; scrolling can reach the enclosing scroll panel. Open dropdowns still support wheel navigation.
- No scientific processing formulas, evidence thresholds, input files, or existing sessions were changed.
- Windows/PySide6 interaction must be checked using the included Qt smoke test; Linux automated tests alone do not validate the live GUI.

**v6.1.5 development candidate:** All MS controls remain in place; the lower workspace is reorganized into dedicated sub-tabs, hovering a closed dropdown no longer changes its setting, OligoHunter annotation labels use Ala₂-style subscripts, and marker styles can be applied to a whole run. See `V615_UI_ANNOTATIONS_GUIDE.md`.

**v6.1.4 development candidate:** MS annotation text can be freely dragged like an independent plot layer; individual automatic peak labels can be hidden or shown and retained in `.hplcms` sessions. See `V614_DRAGGABLE_MS_LABELS.md`.

> **Development v6.1.3:** MS annotation callouts now connect each hollow circle to its measured peak and keep red labels close to their markers. No axis changes. See [V613_ANNOTATION_CALLOUT_FIX.md](V613_ANNOTATION_CALLOUT_FIX.md).
> Keep your working v6.1.2 copy until the Windows Qt test passes.

> **Development v6.1.2:** MS annotation alignment and peak-marker export fix.
> See [V612_MS_ANNOTATION_FIX_GUIDE.md](V612_MS_ANNOTATION_FIX_GUIDE.md).
> Keep v6.1.1 as a backup until the Windows Qt smoke test passes.

**v6.1.1 export quality patch:** See [V611_EXPORT_QUALITY_GUIDE.md](V611_EXPORT_QUALITY_GUIDE.md) for opaque peak markers, MS annotation placement, single-MS Qt trace contrast, and SciencePlots hidden-axis tick fixes.

# HPLC/LC-MS Toolkit v6.1.0

**New in v6.1:** 100% stacked bars, stacked area plots and replicate composition trends with SD. See `V610_COMPOSITION_GUIDE.md`.

# HPLC / LC–MS Toolkit v6.0.0

**New:** Save/open complete analysis sessions (`.hplcms`); portable projects including original data; autosave/recovery; and General Plot error bars or shaded uncertainty bands from columns, fixed/percent uncertainty, or independent replicates (SD, SEM, t-based 95% CI and range).

**Important:** v6.0 is a separate development update; it retains the working v0.5.7 Qt export behavior and OligoHunter calculations. It runs with your **existing Analysis Engines Conda environment**, without creating a new environment. Open `run_gui.py` in Spyder or use the helper BAT files after editing `toolkit_env.bat`. GUI validation on Windows is still required.

Full instructions: [V600_SESSIONS_ERRORS_GUIDE.md](V600_SESSIONS_ERRORS_GUIDE.md).

---

# HPLC / LC-MS Toolkit v0.5.7

Python desktop toolkit for Agilent HPLC/LC-MS/direct-inject data, OligoHunter, and standalone scientific plotting.

**v0.5.7 export patch:** Separate **Export current view** (high-resolution PNG / vector SVG of the visible Qt graph) from **Export publication figure** (Matplotlib/SciencePlots PNG / SVG / PDF / TIFF, full underlying data). The right-click plot menu uses the repaired Qt exporter. See `V057_EXPORT_GUIDE.md` for details and a Windows smoke-test checklist.

**Previously in v0.5.4:** General Plot point/marker customization, cursor-anchored zoom,
integer/fixed ticks and axis ranges, SciencePlots preview/export consistency
improvements, scientifically correct area normalization, smoothing and OligoHunter
audit refinements. Read `V054_PLOTTING_FIXES.md` and `CODE_AUDIT_V054.md`.

## New in v0.5.0 — General Plot workspace

Use **General table / CSV plot…** to open ordinary `.csv`, `.tsv`, `.txt`, `.dpt`, `.dat`, or `.xy` tabular data without interpreting it as mass-spectrometry or chromatography data. Simple headerless two-column numeric traces are plotted automatically.

The loader automatically detects common UTF-8/UTF-16 encodings and comma/tab/semicolon/pipe delimiters. Headerless numeric files receive generic `Column 1`, `Column 2`, ... names.

### General plotting workflow
1. Open one or more tables with **General table / CSV plot…**. For a simple two-column numeric trace, the second column is plotted automatically against the first; wider tables remain explicit.
2. Choose the active dataset and numeric X column.
3. Check one or more numeric Y columns and click **Add checked Y**.
4. Add additional columns/files to the same workspace as needed.
5. Display selected traces as an overlay or separate synchronized plots.

General traces use the same plot editor and publication-export system as MS/HPLC data, including:
- Toolkit default / SciencePlots publication styles;
- background color, title, axis labels, fonts, ticks, spines and grid;
- per-trace color, linewidth, line style, opacity and vertical offset;
- legends;
- zoom, pan, Auto Y and double-click Reset View;
- PNG/PDF/SVG/TIFF export;
- saved plot-style presets.

### Non-destructive processing
General Plot processing creates derived traces while preserving imported source columns.

Available in v0.5.0:
- sample/reference subtraction with interpolation of the reference onto the sample X grid;
- Savitzky–Golay smoothing;
- moving-average smoothing;
- Gaussian smoothing;
- display-only maximum-to-100% normalization;
- display-only area normalization;
- global stacking offset plus independent per-trace offsets.

Processing provenance is retained on each derived trace in memory. Numerical source tables are never overwritten.

### Multiple datasets
Traces from multiple files can coexist in one General Plot workspace. The dataset selector controls which table supplies newly added X/Y columns; existing traces remain in the plot workspace.

## LC-MS / OligoHunter functionality retained
v0.5.0 retains the v0.4.2 unified Agilent run loader, lazy/cached DAD loading, synchronized multi-DAD panels, drag-to-select LC-MS RT windows, automatic MS m/z labels, LC/MS peak annotations, OligoHunter, amino-acid and ChemDraw inputs, isotope support, overlays, and publication plotting.

## General Plot scope / current limitation
v0.5.4 retains the pyqtgraph compatibility fixes and improves General Plot support for simple headerless two-column instrument traces such as `.dpt` files. Two-column numeric files now plot automatically after opening.

The new workspace is intentionally column-semantic-neutral. Arbitrary columns are not called m/z, retention time, or detector response unless you explicitly choose them as X/Y data. v0.5.0 focuses on plotting, styling, overlay/stacking, subtraction, smoothing, normalization and export. The dedicated MS and LC scientific annotation systems remain attached to their scientific data types; a fully generic point/peak annotation model can be added in a later refinement.

## Installation
The recommended Windows route is Anaconda Prompt. From the extracted v0.5.4 folder:

```bat
conda create -n lcms-toolkit python=3.12 -y
conda activate lcms-toolkit
python -m pip install --upgrade pip
python -m pip uninstall -y rainbow
python -m pip install -r requirements.txt
python -m pip install -e .
python run_gui.py
```

`scipy` is now included for Savitzky–Golay smoothing.

See `INSTALL_ANACONDA.md`, `OLIGOHUNTER_INTERPRETATION.md`, `VALIDATION.md`, and `CHANGELOG.md` for additional details.

## Earlier functionality and reference documentation

Python desktop toolkit for Agilent HPLC/LC-MS/direct-inject data, exported MS spectra, Direct-Inject OligoHunter, overlays, peak annotations, and publication-style plotting.


## What changed in v0.4.2

### Performance / responsiveness
- Agilent chromatography/DAD parsing is now **lazy**: native MS is available first, while DAD/HPLC data are decoded only when the chromatogram view is opened. Parsed chromatograms are then cached on the injection for the session.
- MS and HPLC objects are preserved when switching views instead of being discarded and rebuilt.
- Long-trace display decimation was rewritten as a vectorized peak-preserving reduction. Quantitative calculations and exports still use full-resolution data.
- Existing aggregated-spectrum and prepared-scan caches remain active.

### Multiple DAD channels
- Multiple selected DAD/HPLC channels now default to **separate vertically arranged plots** in the same window.
- Retention-time axes are synchronized across panels. Zoom/pan and double-click reset work across the stack.
- `Overlay selected traces` remains available as an explicit alternative.
- LC-MS RT-region selection is synchronized across all DAD panels.

### Automatic MS m/z labels
- Optional display-only labels mark the strongest local MS peaks with their m/z values.
- Controls set the maximum number of labels and the minimum intensity as percent of the base peak.
- Labels update to the currently visible m/z range and use minimum spacing to reduce clutter.
- Automatic labels remain separate from persistent user-defined scientific annotations.

### LC peak definition and annotation
- Ctrl+click a chromatographic peak to define it.
- LC peaks are channel-aware and retain RT, signal, detector trace, label, assignment and notes.
- Persistent LC annotations support line/circle/no marker, color, visibility and manual label coordinates.
- Annotated chromatograms are preserved in publication export; separate DAD panels export as separate synchronized subplots.

## v0.4.0 foundation

### Unified run loading
There is no longer a separate scientific distinction between “Open MS” and “Open HPLC”. Use **Open data file(s)…** or **Open data folder…**. For native Agilent `.D` data the loader inspects each injection and attaches every supported signal to the same injection object:

```text
Injection
├── MS positive / negative (when present)
└── chromatographic / DAD / UV channels (when present)
```

The left-side **View** selector switches between Mass spectrum and Chromatogram / DAD. If MS is present, v0.4 defaults to the MS view; this is convenient for direct-inject runs that also contain incidental UV traces.

CSV/TXT/TSV MS spectra are still supported, including the UTF-16 tab-delimited Agilent exports used during development.

### OligoHunter is an analysis mode
OligoHunter remains optimized for direct-inject MS in v0.4. It operates on the active MS spectrum rather than determining how a file is loaded. Existing chemistry, evidence thresholds, isotope support, amino-acid inputs, ChemDraw inputs, result-table column presets, and exports are unchanged scientifically from v0.3.x.

### Define peaks, then annotate them
The **Peaks & annotations** tab separates peak selection from annotation:

1. Ctrl+click near an MS peak, or use **Define peak by m/z…**.
2. Keep multiple peaks defined simultaneously.
3. Select/check the peaks to annotate.
4. Use **Annotate selected peaks**.

Persistent annotations support label, assignment, notes, color, marker (`line`, `circle`, `none`), visibility, label visibility, and optional manual label X/Y coordinates. OligoHunter hits can still be converted directly into annotations.

### Igor-style plot editor foundation
**Plot settings** is now a multi-tab plot editor covering:

- title and axis labels;
- line color, width, style, and opacity;
- font sizes;
- grid;
- MS log-Y display;
- background color;
- left/bottom/top/right axes;
- spine width;
- tick direction/minor ticks for export;
- legend visibility, position, and size;
- figure dimensions, DPI, and transparent export;
- plot-style save/load presets (`.json`).

Overlay traces also have independent color, label, linewidth, linestyle, opacity, and an individual vertical offset in addition to the global stacking offset.

All of these are display settings. They do **not** modify raw or processed numerical arrays.

### SciencePlots
SciencePlots is included for Matplotlib export styles. Available presets are:

- Toolkit default
- Science
- Nature
- IEEE

The toolkit adds `no-latex` by default so a LaTeX installation is not required on lab PCs. Interactive pyqtgraph rendering uses the toolkit appearance settings; SciencePlots is applied to publication/export Matplotlib figures.

### Plot interaction
- **Mouse wheel:** rescales displayed Y/intensity only.
- **Zoom:** left-drag rectangle.
- **Pan:** left-drag current view.
- **Auto Y:** fits Y to data in the visible X range.
- **Reset view button:** restores the full current plot.
- **Double-click plot:** same Reset View action.

Resetting affects only the view; it preserves normalization, overlay offsets, annotations, and plot formatting.

### System diagnostics
Use **Help → System diagnostics…** to report Python/toolkit/package versions and capabilities, including `rainbow-api`, conflicting `rainbow`, RDKit/ChemDraw, and SciencePlots. The dialog includes **Copy diagnostics** for troubleshooting.

## Existing OligoHunter inputs
OligoHunter accepts:

1. manual neutral exact mass;
2. molecular formula;
3. the 20 canonical proteinogenic amino acids;
4. saved custom/noncanonical amino acids;
5. peptide sequences such as `Gly-Ala-Gly` / `GAG`;
6. ChemDraw `.cdxml` / `.cdx` structures through RDKit;
7. mixed amino-acid compositions with MS1-indistinguishable sequence permutations collapsed.

Formula-aware searches calculate condensation formulas, monoisotopic masses, average molar masses, and optional theoretical isotope envelopes. Isotope matching remains supporting evidence only.

## Overlay manager
Use **Add to overlay** to capture the active MS spectrum or chromatogram. Traces persist while other files/runs are opened.

Overlay controls include:

- independent trace labels and visibility;
- independent color, linewidth, style, opacity, and vertical offset;
- global stacking offset;
- raw or per-trace 100% normalization;
- combined export with legend.

MS and HPLC traces cannot share one overlay axis simultaneously. Raw HPLC traces with incompatible detector units must be normalized or separated.

## HPLC scope in v0.4.2
HPLC support remains visualization-focused:

- Agilent chromatogram/DAD loading through `rainbow-api`;
- detector and wavelength/channel selection;
- simultaneous viewing of multiple DAD/chromatogram traces;
- interactive chromatographic RT-region selection linked to MS scan aggregation;
- retention-time plotting;
- overlays;
- full plot interaction and export.

Not yet implemented for HPLC:

- baseline correction;
- peak detection/integration;
- retention-time alignment;
- calibration/quantitation.

## Windows installation — recommended Anaconda Prompt method
Batch files are included as conveniences, but Windows may block them. The supported manual route is documented in **INSTALL_ANACONDA.md**.

Short version from Anaconda Prompt:

```bat
cd /d "D:\path\to\HPLC_LCMS_Toolkit_v0.4.2"
conda create -n lcms-toolkit python=3.12 -y
conda activate lcms-toolkit
python -m pip install --upgrade pip
python -m pip uninstall -y rainbow
python -m pip install -r requirements.txt
python -m pip install -e .
python run_gui.py
```

Do not install the unrelated PyPI package named `rainbow`; the chromatography reader is distributed as `rainbow-api` and imported as `rainbow`.

## Main dependencies
- NumPy
- pandas
- PySide6
- pyqtgraph
- Matplotlib
- SciencePlots
- openpyxl
- RDKit
- rainbow-api

## Source layout

```text
src/lcms_toolkit/
├── analysis/
├── chemistry/
├── core/
├── diagnostics.py
├── gui/
├── io/
│   ├── unified.py
│   ├── agilent_ms.py
│   ├── agilent_sequence.py
│   ├── agilent_hplc.py
│   └── csv_spectrum.py
├── plotting/
└── processing/
```

## Scientific / release limitations
- Full chromatographic LC-MS OligoHunter/XIC analysis is future work. v0.4.2 provides linked RT-window → averaged/summed MS viewing as the foundation.
- MS1 cannot distinguish sequence isomers with identical elemental composition.
- Isotope-envelope support is evidence, not proof of identity.
- Native Agilent HPLC file families vary by instrument/software generation. The HPLC backend remains replaceable and may need additional readers as representative lab files expose new formats.
- SciencePlots affects Matplotlib publication/export figures; the interactive canvas is pyqtgraph.
- The application never edits the raw source files.

## v0.5.4 General Plot multi-file workflow

Use **General table(s) / CSV plot…** and select multiple files in the same dialog. All loaded datasets are retained in one workspace. Two-column numeric files are plotted automatically; for wider tables choose the dataset, X column and Y columns. The **Reference trace** selector includes traces from every loaded file, so any compatible trace can be used for non-destructive subtraction.

Plot Settings now controls the General Plot/overlay title and axis labels. Individual trace appearance remains editable; the Plot Settings Trace tab also has an optional control to apply linewidth/style/opacity globally to current traces.

### Reopening from Spyder / IPython

`run_gui.py` no longer raises `SystemExit`, and the launcher reuses the process-wide Qt application. After closing the window you should be able to run `run_gui.py` again in the same Spyder kernel. If Spyder itself already owns the Qt event loop, the toolkit simply shows the window and returns control to Spyder.


### v0.5.4 General Plot
See [V054_PLOTTING_FIXES.md](V054_PLOTTING_FIXES.md) for markers, SciencePlots preview/export differences, tick control, and zoom usage.


## v0.5.6 Raman import and non-destructive baseline correction

Open **General Plot: CSV / TXT / WDF…** to import Raman XY datasets. Supports Renishaw WiRE *single-spectrum* WDF1 files using the 32-bit, uncompressed `DATA` and `XLST` blocks; series, maps and alternative compressed layouts should first be exported from WiRE as plain text. Existing CSV/TSV/TXT/DPT imports remain unchanged. Renishaw's `#Wave`/`#Intensity` TXT exports are auto-labeled and immediately plotted. No mandatory extra dependencies were added.

Select one or more raw traces in the **Plot traces / derived traces** list; in **Baseline correction (Raman / generic XY)** choose **AsLS** or **Rolling percentile**, adjust parameters and click **Baseline-correct selected trace(s)**. The output is two new traces: the **fitted baseline** and **baseline corrected** (raw minus fitted baseline). Raw data are never overwritten. To avoid burying the corrected signal beneath the raw fluorescence background, the original and baseline are hidden initially; check their boxes to display them.

The AsLS baseline uses a sparse second-difference smoothing penalty with nonuniform-X spacing, adjustable log10(lambda) (default 5.0) and asymmetry p (default 0.010). Rolling percentile (default window 151) is a lower-envelope alternative. AsLS can over- or under-subtract broad Raman bands; inspect the baseline before quantitative use.

Click **Export selected trace CSV…** to save the numerical trace along with a `.metadata.json` sidecar containing trace source and processing parameters. The existing **Export plot** saves figures with the existing SciencePlots and axis settings.

The GUI remains compatible with Spyder and the Anaconda Easy Start scripts; for the new release these helpers create `hplc_lcms_056`. The scripts remain source-based and are **not** a tested standalone Windows installer.
