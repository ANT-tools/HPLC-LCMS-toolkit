# v6.1.2 — MS annotations: alignment and visibility regression fix

This update fixes regressions reported after the v6.1.1 peak-marker and automatic
label-layout changes.  It preserves the v6.1 composition analysis, sessions,
uncertainty data, OligoHunter, instrument loading and Qt export infrastructure.

## Why the exported figure looked different

1. The v6.1.1 Qt/Matplotlib greedy text placement algorithm permitted horizontal
   movement of the display labels. A label stating **m/z 161.1000** could appear
   above the **m/z 173** region: unacceptable for scientific interpretation.
2. A white-filled, 11-pixel circle was centered directly over an experimental
   peak apex. The filled center hid the true peak, particularly for weak signals.
3. The Matplotlib path plotted the entire spectrum (often 0–2000 m/z), while the
   Qt plot was zoomed into e.g. 65–670 m/z, compacting every label at the left.
4. Matplotlib first laid out text at screen Figure DPI, then saved at another DPI,
   potentially changing pixel-offset text geometry during the export.

## How v6.1.2 behaves

- Every automatically placed **m/z label keeps its original X position**, so it
  always lies directly above the actual mass. No label can drift horizontally.
  The automatic layer uses a short vertical search and **hides crowded labels**
  instead of placing text on a different peak. Increase the zoom or reduce the
  automatic-peak count to reveal labels in a dense section.
- Manually added annotation text has higher priority; user-edited X/Y text
  positions are not overwritten by automatic label layout. Persistent labels
  are never silently deleted when crowded.
- MS circular annotations use a transparent, high-contrast outline and float
  **16 screen pixels above the measured peak apex**, so the real spectrum is
  not blocked. The vertical offset is recomputed when zoom changes. In the
  Matplotlib export the ring floats above the peak with a short connector line.
- In **Plot settings → Publication/export**, a new default-checked control
  **Match visible Qt zoom in MS Matplotlib export** copies the currently visible
  X/Y range to the Matplotlib plot. Disable this to generate a full-range figure.
  Explicit plot-editor X/Y limits still take precedence. For Qt's log10(Y) view,
  the Y limits are converted correctly to Matplotlib's logarithmic axis.
- Matplotlib now creates/layouts labels at the final output DPI so their pixel
  offsets are consistent with the saved PNG.
- Automatic labels avoid nearby annotation rings and manual labels.

## Applying the hotfix to your existing v6.1.1 folder

1. Close the toolkit. Extract `HPLC_LCMS_Toolkit_v6.1.2_MS_Annotation_Hotfix.zip`
   over the folder containing `run_gui.py`, replacing the included files.
2. Restart the Spyder IPython kernel so it reloads Python modules from disk.
3. Re-run `run_gui.py` in your **existing Analysis Engines** Conda environment.
4. Open the same MS experiment and annotate m/z 143.1 and 161.1 (circle markers).
5. Inspect the Qt screen, Qt SVG/PNG export, and Matplotlib PNG/SVG export at
   an m/z zoom similar to 65–670. Check that the red circles do not block the
   peaks and all m/z text stays over its real mass.
6. Optionally run `python tools/check_v612_ms_labels_windows.py` from an
   Anaconda Prompt in that environment. It writes synthetic three-format
   plots under `release/v612_annotation_smoke`. The Qt renderer is not available
   in the Linux build environment, so Windows visual verification is necessary.

## Validation and limits

Pure Python layout tests, Matplotlib 300-DPI tests and the wider backend test
suite run in the source environment. Qt-specific behavior **has not been
validated on Windows** in this release. The smoke test is supplied so it can
be verified using the exact local PySide6/pyqtgraph/Spyder environment.

No peak locations, m/z values, detector intensities, reaction calculations or
original MS arrays are modified. Export styling and label visibility only.
