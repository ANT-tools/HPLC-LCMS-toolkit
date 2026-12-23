# HPLC / LC–MS Toolkit v6.0.0 — Sessions and Uncertainty

## Installation (your existing Analysis Engines environment)

This is a **source-code release** for Anaconda/Spyder, not a compiled Windows executable. It does **not** need a separate `hplc_lcms_*` environment.

1. Extract the ZIP to a fresh directory; do not overwrite your working v0.5.7 folder.
2. In `toolkit_env.bat`, set `HPLC_TOOLKIT_ENV` to the name of your **existing** Conda environment (shown by `conda env list`). The default is `analysis_engines`.
3. If that environment already has all toolkit dependencies, in Spyder select its Python interpreter and run `run_gui.py`.
4. If dependencies are missing, run `1_INSTALL_ANACONDA.bat`. It activates the specified **existing** environment and installs the package into it without creating an environment. This may update packages in that environment; review first if it also hosts other analysis tools.
5. Launch with `2_START_TOOLKIT.bat` or Spyder. Restart the Spyder kernel after a package update.

## Save and reload your work

Use **File → Save session** (`Ctrl+S`) to save a `.hplcms` analysis snapshot. **File → Open analysis session** (`Ctrl+O`) restores the analysis without rerunning the original imports. **Save session as** creates a separate working copy. The title bar shows an `*` for unsaved changes.

The session contains:

- **Numerical snapshots:** currently loaded MS scans, DAD chromatograms, General Plot imported tables, derived traces, errors, overlay traces and current OligoHunter tabular results.
- **State:** scientific annotations, defined peaks, OligoHunter result objects and parameters, molecule descriptions, plot settings, selected injection/polarity, current view range, open workspace tab, General Plot transformations and display settings.
- **Source links:** paths to original instruments and exported tables (plus their numerical snapshots). If an unparsed Agilent detector channel was lazy/not loaded when you saved, its original data is still needed to decode it later. Missing originals show a warning.

**File → Save portable session with original files** additionally embeds original files and `.D` directories where accessible. Such archives may be very large and may include sensitive raw instrument metadata. Review them before sharing. Originals are extracted into a private temporary directory during reload and removed on close. No Python pickle or code is executed from the saved archive.

An autosave `.autosave.hplcms` checkpoint is written every 5 minutes **only after the first explicit save and when changes are detected**. It uses the snapshot form (it does not duplicate all raw `.D` originals). Opening a newer checkpoint triggers a recovery prompt. Saving writes to a temporary file first and replaces the target archive only when complete.

**Known limitation:** Some UI state is remembered only for the selected run; settings of non-active channels (and not-yet-loaded lazy detector channels) may require re-selection. Annotations and numerical data are persisted for all loaded injections. For long-term archiving, use a portable session and retain a separate copy of the original instrument files.

## Add error bars and uncertainty bands (General Plot)

1. Open **General Plot**, import CSV/TSV/TXT/WDF or add traces from existing tables.
2. Select one trace in **Plot traces / derived traces**.
3. Click **Error bars / bands…**.
4. Choose one source:
   - **Y column(s):** assign independent numeric columns for lower and upper Y uncertainty; X error columns are also supported. For symmetric errors, leave the upper selector as **Same as lower**. Error columns must share the original trace's X measurements.
   - **Fixed absolute:** apply a specified ± value in the trace's native Y units.
   - **Percentage of |Y|:** apply ± a specified percentage of the absolute Y measurement.
   - **Replicate statistics:** select **at least two** independent replicate traces with identical X coordinates, then calculate mean ± sample SD, SEM, two-sided t-based 95% confidence intervals, or observed min/max range. This creates a **new, derived trace**; originals stay available.
   - **Remove error bars:** remove uncertainty from the selected trace.
5. Select **Bars** or **Band** (bands require Y errors). The Qt view shows a responsive, downsampled uncertainty preview for very dense traces. Matplotlib exports plot all points from the underlying data, preserving the numerical accuracy.

For statistical interpretation: SD describes scatter among replicates; SEM estimates uncertainty of the sample mean under independent sampling; a 95% t-interval depends on the independent-replicate assumption and is not a prediction interval. Do **not** use the five timepoints of one reaction as five replicates; select independent measurements at the **same** timepoint instead.

The uncertainty magnitudes scale along with display normalization (maximum to 100%, area to 1). Additive plotting offsets do not change uncertainty. **Smoothing, baseline fitting and reference subtraction do not silently generate smaller error bars**: their derived traces have no uncertainty unless you explicitly assign appropriate propagated values. Original traces retain the entered errors. A processing-history note flags lack of propagation for smoothing/subtraction.

## Export

- **Export plot (Qt)** captures the visible zoom, labels and uncertainty decorations in PNG or SVG. Direct-inject MS uses the Qt export default retained from v0.5.7.
- **Export with Matplotlib** regenerates the full-resolution numerical figure, including error bars and shaded bands, with selectable SciencePlots style and PNG/SVG/PDF/TIFF.
- **Export selected trace CSV** includes the four optional error columns and an uncertainty-origin description in the JSON metadata sidecar.

## Validation

`PYTHONPATH=src python -m pytest -q` runs the existing and v6.0 tests. Backend roundtrip, uncertainty and figure-export tests are automated. The Qt application cannot be started in the headless build environment used for the ZIP; Windows GUI functionality requires your validation in your actual **Analysis Engines** environment.
