# v6.1.1 — MS annotation, contrast and publication-axis export polish

This is a **patch on top of v6.1.0**, preserving the HPLC/MS, OligoHunter, NMR-derived General Plot, v6.0 session, uncertainty and v6.1 composition features. None of the measured numerical spectra, peak identification, analytical results, or saved manual annotation coordinates are modified.

## Fixes

1. **Opaque circular peak markers.** Qt persistent MS and LC peak annotation circles now use an opaque background-colored fill and stronger outlines, instead of `QColor(..., alpha=170)`. Matplotlib publication exports similarly fill the circle with the axes background rather than leaving it transparent, so underlying lines do not show through the marker.
2. **Qt single-MS export contrast.** In **Plot settings → Publication/export**, the new checkbox **Emphasize single-MS trace in Qt export** is enabled by default. The export temporarily renders the single-MS trace fully opaque with a minimum **1.6-screen-pixel** line width, and reliably restores its prior on-screen opacity and pen even after an export error. This affects both the SVG and vector-rasterized PNG Qt outputs; it does not alter instrument intensities, OligoHunter, HPLC, or overlay traces. Disable it to preserve the exact displayed trace opacity/width.
3. **Automatic MS label placement.** The Qt MS plot and Matplotlib MS publication exports now search for clear label positions, prioritizing user-assigned persistent annotation labels over automatic strong-peak m/z labels. The layout penalizes overlap with neighboring labels and nearby spectral strokes, and keeps text inside plot boundaries where feasible. Explicitly positioned annotations (`label_x`/`label_y`) are **not** moved or modified in saved session data. Very dense peak neighborhoods can still need manual adjustment.
4. **SciencePlots hidden axes.** Disabling the top/right axis now hides **both** the corresponding spines **and their major/minor tick marks/labels**, even when the active SciencePlots style enables all-sided ticks. This applies to Matplotlib publication export.

## Install on your existing Analysis Engines environment

- **Hotfix:** Close the toolkit. Extract the v6.1.1 hotfix ZIP into your existing v6.1.0 folder, replacing files under `src/`. Restart Spyder's kernel and run `run_gui.py`. No new Conda environment is needed.
- **Full source:** Extract the v6.1.1 source ZIP to a separate folder and run its `run_gui.py` using the same configured Spyder Python interpreter. This keeps your v6.1.0 version available as a fallback.

## Recommended checks on Windows

1. Load the same Val–NH2 MS run and display labels around **m/z 117, 216 and 233**. Compare marker interiors and nearby automatic labels against the previous screenshot.
2. Right-click → export SVG and PNG. Check that the spectrum trace appears strong and markers remain opaque, and that the display returns to its original appearance immediately after saving.
3. Temporarily disable **Emphasize single-MS trace in Qt export** and export again to confirm that the new option changes only export rendering.
4. Select **Science** or **Nature** in Plot Editor, uncheck **Top axis** and **Right axis**, then export with Matplotlib/SciencePlots. Confirm that there are no top/right ticks, **including minor ticks**.
5. Save a `.hplcms` session and reopen it to verify annotations and plot settings, including the export-emphasis checkbox.

## Validation

Automated tests cover the collision placement, manual positions, axes/ticks, backward-compatible style deserialization, and restoration of temporary Qt trace styling even on failure. Actual Qt GUI rendering requires validation on Windows with PySide6 because the automated development environment lacks PySide6.
