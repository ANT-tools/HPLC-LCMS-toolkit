# v6.1.6 — Safe mouse-wheel editing, source-based plot titles and remembered exports

This is a **source-only update** for the existing Analysis Engines Conda environment.
It requires no new environment and does not change any numerical MS/HPLC,
OligoHunter, Raman or composition calculations.

## 1. No accidental spin-box changes while scrolling

Hover-scrolling over a closed combo box or numeric spin box in the toolkit
no longer changes its value. This includes **neutral exact mass**,
**minimum/maximum oligomer length**, **mass tolerance**, **charge**,
**scans**, **time ranges**, and numeric plot settings. The scroll wheel can
therefore continue through the left-hand settings pane, preserving analysis
parameters.

- Mouse clicking the arrow buttons and typing values still work.
- Up/down keyboard arrows still work when a control has focus.
- To deliberately use a spin box's wheel input, hold **Ctrl** while scrolling.
- The actual MS plot wheel behavior remains unchanged (intensity scaling).
- Composition dialog spin boxes and closed drop-downs also use these controls.

## 2. Plot titles and export filenames

Newly selected `.D` injections automatically use the `.D` folder basename as
the plot title, e.g. `A10.D` becomes `A10`. CSV-spectrum imports use their
recognized sample name. A General Plot source file becomes the default title
for its initial trace. Existing user-customized plot titles are not replaced
when you change the selected sample. Older saved sessions with the generic
`Mass spectrum`/`General plot` title receive the source name on reopen;
custom saved titles remain untouched.

Suggested filenames follow the displayed title, e.g.:

- `A10_MS_positive.png` or `.svg` for the direct-inject MS plot,
- `A10_OligoHunter.xlsx` or `.csv` for the OligoHunter report,
- `A10_HPLC.png` for a chromatogram,
- `Sample_Raman_plot.png` for a General Plot export.

Files saved through the Qt right-click export, toolbar Qt/Matplotlib export,
OligoHunter results and general-trace CSV follow these defaults. You can edit
filenames in the save dialog. Plot Editor custom titles are preserved. Changing
the export format changes the file extension accordingly.

## 3. Last export directory across Spyder restarts

The user-profile setting **`exports/last_directory`** is stored by Qt
`QSettings("ANT-tools", "HPLC-LCMS-Toolkit")`. This is shared between sessions,
not embedded in `.hplcms` session files. When an export successfully completes,
the toolkit updates the directory. Subsequent export dialogs (Qt and
Matplotlib plots, OligoHunter workbooks/CSV, General Plot numeric CSV,
composition figures, plot style presets and session Save As) default there.
Canceling a dialog or a failed save **does not** change the location.

If no previous location exists, the default is your **Documents** folder (or
your home directory if Documents is unavailable), not the Python source folder.
If the last folder was deleted, the toolkit falls back to Documents.

The **Open file** dialog is deliberately left independent from the export path.
Direct `Ctrl+S` overwrites the *existing* session file where it already lives;
Save As starts in the last export folder.

## Windows validation

1. Extract the v6.1.6 update into a separate directory or overlay the hotfix
   onto v6.1.5. Restart Spyder's kernel and use the Analysis Engines interpreter.
2. Hover over the neutral exact mass, oligomer min/max, and tolerance numeric
   controls. Scroll: their displayed values should stay unchanged while the
   surrounding left-hand panel scrolls.
3. Open a run named `A10.D`. Confirm the plot title reads `A10`. Export the Qt
   plot and OligoHunter report: both dialogs should suggest sample-based names.
4. Select a different sample and confirm its default title changes. Enter a
   custom plot title and confirm it remains when changing samples.
5. Export to a folder outside the toolkit folder. Restart Spyder and export
   again: the save dialog should reopen in the same folder.
6. For an automated offscreen smoke test, run:

   `python tools/check_v616_export_prefs_windows.py`

**Known limitation:** Actual Qt mouse-wheel event propagation and Windows
native-save-dialog behavior cannot be verified in a runner without PySide6;
they require your Windows Spyder installation for final confirmation.
