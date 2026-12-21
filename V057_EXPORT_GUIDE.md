# v0.5.7 — Display and publication export clarification

This update is based on the **v0.5.6 source** (not the abandoned v0.6–v0.7
Reaction/NMR releases or the unverified v0.5.5 Windows frozen-app builds).

## Export current view (Qt)

Use **Export current view** or right-click the graph and choose **Export
visible Qt plot (PNG / SVG)**. The source is the *actual visible graph*,
including its current zoom, axis labels, annotations and stacked panels.

- PNG: full-color, antialiased image; the Plot Settings figure width and DPI
  determine its size. At 9 inches and 300 DPI, a typical landscape graph is
  about 2700 pixels wide, not the 900-pixel on-screen width.
- SVG: Qt vector drawing of the visible QGraphicsView. This uses QtSvg rather
  than the pyqtgraph context-menu SVG exporter. **SVG is rendered in native
  viewport coordinates at screen logical DPI**, keeping axis ticks and labels
  at their on-screen proportions (it does not use PNG export DPI settings).
  SVG remains scalable to any print size without losing resolution.
- PNG font layout is painted at the screen logical DPI, then the requested
  physical DPI is attached as metadata *after* the image is drawn. This prevents
  300-DPI image metadata from accidentally magnifying text inside the graph.
- Export dimensions preserve the aspect ratio of the visible plot. Huge sizes
  are capped to guard against running out of memory.
- The Qt snapshot uses the *live Qt* styling approximation. SciencePlots styles
  are authored for Matplotlib and do not transfer perfectly to Qt.

## Export publication figure (Matplotlib)

Use **Export publication figure** to regenerate the selected numerical traces
at full resolution, independent of live display decimation. This supports
PNG, SVG, PDF and TIFF. SciencePlots styles are applied to this route only.

- The plotting style supplies default axis fonts, grid, ticks, spines and face
  color. Explicit custom overrides in Plot Settings take priority.
- Manually configured X/Y axis limits are included. Otherwise the publication
  plot is automatically fitted to the complete data, **not the current zoom**.
- For custom zoom/crop snapshots, choose **Export current view** instead.
- Full numerical data are used; general plot markers and trace settings are
  shared with the live display.

## Windows smoke-test checklist

In the same Anaconda/Spyder environment where the application works:

```bat
python tools\check_qt_export_windows.py
```

The smoke test keeps `qt_view.png` and `qt_view.svg` under your system's temporary `lcms_qt_export_test` folder and prints that path. Open both files to compare them.

Then test manually:

1. Load a general `.csv`/`.dpt` and change the X axis to Integers.
2. Zoom into part of the data and export the visible Qt view as SVG and PNG.
3. Check that SVG opens in Inkscape/Illustrator and PNG is >2000 px wide at
   9-inch/300-DPI settings.
4. Export the same trace via Publication figure twice, once with Toolkit
   default and once with SciencePlots Science; compare PDF/SVG output.
5. Repeat with an MS spectrum, an annotated OligoHunter spectrum, and separate
   HPLC/DAD panels.

Automated tests cover sizing and style policy. Actual interactive Qt rendering
on Windows remains a release acceptance check. No science algorithms changed.

## Additional overlay export guard

The current-data check now prioritizes a visible overlay over the selected
General Plot table. This prevents an overlay export from being incorrectly
blocked when a previously loaded generic source trace is no longer selected.


## Follow-up: Qt-style MS export and sharper PNG

For an individual mass spectrum (including direct injection), **Export plot
(Qt · hi-res)** is the primary toolbar action. This preserves the visible
m/z and intensity ranges, Qt tick/peak-label styling, and annotations.
**Export with Matplotlib** remains available, including for PDF/TIFF.
For General Plot, HPLC/DAD and overlays, the original Matplotlib export
remains primary; the other button offers Qt view export. The right-click
menu always offers both backends, with the appropriate one preferred.

The high-resolution Qt PNG now **rasterizes the Qt vector drawing at the
selected target pixel count**, rather than stretching an image already
rendered at the screen resolution. Default Qt export is **600 DPI** at the
selected figure width, e.g., 9 in × 600 = **5,400 pixels** across; output
height follows the visible plot aspect ratio. Matplotlib retains its
independent default of 300 DPI. Configure either in **Plot settings →
Publication/export**; style presets save both. SVG remains vector regardless
of the DPI setting, and text is laid out with the screen DPI to avoid the
previous oversized-label issue. The Qt DPI field is not an SVG resolution
control.

The Qt export matches the *visible* data display; it is not a promise that
screen-level peak decimation will be disabled or additional unplotted data
will be introduced. Use a numerical-data export for quantitative work.

### Testing from your existing Analysis Engines environment (no new Conda env)

In Spyder, keep Analysis Engines selected, restart its kernel, and launch
`run_gui.py` as usual. For an optional standalone check, run
`python tools/check_qt_export_windows.py` from **the same environment** in
Anaconda Prompt and compare the PNG and SVG. Then inspect an experimental
MS spectrum from the right-click menu; this remains required for release.
