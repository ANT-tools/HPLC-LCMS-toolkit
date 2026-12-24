# v6.1.3 — Connected MS annotation callouts

This is an **annotation-only** follow-up to v6.1.2, based on the screenshot of the red test2 (m/z 86.2) and test (m/z 161.1) markers. **No changes were made to the axes.**

## What's different
- Hollow red circle sits **16 screen pixels above the actual measured peak**, keeping the peak tip unobscured.
- A thin red leader from the tip to the circle makes its assignment unambiguous.
- A two-line manual annotation begins just **4 pixels above the circle**. If it has to move vertically to avoid another label, the circle and text remain connected by a second red leader.
- Automatic gray m/z labels stay close to their own peaks or disappear when space is insufficient.
- Saved label coordinates explicitly entered by the user remain unchanged.
- Exported Qt SVG/PNG inherits the same connection geometry as the visible Qt display.

## Installation
Apply the small v6.1.3 hotfix over your v6.1.2 source folder (where `run_gui.py` resides). Close the app and restart Spyder's kernel before reopening. Continue using the existing Analysis Engines Conda environment.

## Windows verification
1. Load the same MS spectrum and annotate m/z 86.2 and 161.1 with **circle** markers and two-line labels.
2. Zoom in and out; each ring must follow its real peak with a thin leader and the red label must stay near the ring.
3. Export Qt PNG and SVG via the plot's context menu; check that lines and text remain connected.
4. Test a user-defined Label X/Y annotation; it must not be overwritten.
5. Switch to Matplotlib/SciencePlots export; note that this patch does not modify axes or the existing publication renderer.

## Scope/limitations
This patch cannot be visually run in the current Linux environment because PySide6/pyqtgraph are not installed. The backend layout tests and source compilation can be run headlessly. Do not merge to a stable branch until the user confirms the appearance on Windows.
