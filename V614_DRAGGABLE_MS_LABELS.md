# v6.1.4 — Moveable MS annotation labels and per-peak auto-label visibility

## Why this change
The previous v6.1.1–v6.1.3 automatic callout movement was unreliable in Windows Qt and interfered with neighboring MS peaks. v6.1.4 favors **explicit manual control** and changes no instrument or OligoHunter data.

## Reposition annotations
1. Load a mass spectrum and make a peak annotation (its red text will be an independent Qt overlay object).
2. Open **MS peaks & annotations** and make sure **Drag annotation text on the MS plot** is checked.
3. **Left-click and drag the red annotation text**, not the spectrum. Its ring remains fixed above the measured peak; a thin line connects the marker to wherever you place its text.
4. Save your `.hplcms` session. The text's absolute data coordinates (`label_x`, `label_y`) persist and follow your saved zoom when reloaded.
5. To revert to automatic placement, select the annotation in the table and click **Reset selected label position**.

The draggable object is the **text label**, not the measured peak or its fixed marker. This avoids changing the peak m/z while rearranging the labels like independent layers. Disable the drag checkbox if you prefer the ViewBox to receive mouse drags for zoom/pan. Text is placed with unscaled screen-space fonts; the data-space saved position is unaffected by DPI.

## Hide / show automatic m/z labels
- **MS peaks & annotations → Automatic m/z labels — current visible peaks** lists the automatically detected candidates within the current zoom and threshold.
- Uncheck a label's **Show** cell to hide it or check it to show it. **Hide all in view** / **Show all in view** provide bulk control. This does not change the peak data or remove annotations.
- The main **Auto-label strong m/z peaks** checkbox remains the global on/off control.
- Per-peak choices are stored separately by injection/polarity and m/z (four decimal places) in `.hplcms` sessions. The same hidden labels are excluded from Matplotlib exports as well as Qt exports.
- If a nearby red annotation already occupies the same area, Qt may suppress an automatic text label to avoid an overlap even when checked. The list checkbox governs the user's persistent preference, not collision-state.

## Checks
- Validate dragging while zoomed in and again after changing Y scale.
- Verify Qt PNG/SVG exports show the text at the dragged location with a connecting line.
- Verify Matplotlib export keeps the explicit label data coordinates and respects hidden automatic m/z labels.
- Save, close, reopen `.hplcms` and recheck positions/preferences.

This is an unverified Windows Qt development candidate. Run the Windows smoke-test script using your existing Analysis Engines environment before merging it into main.

## Windows smoke test
Run `python tools/check_v614_annotation_layers_windows.py` from the toolkit directory in your existing Analysis Engines environment. It creates synthetic `release/v614_annotation_probe/manual_drag.png` and `.svg`, and verifies numerical label movement through Qt's drag-event interface. Then check actual mouse dragging in the running GUI, because synthetic event tests cannot fully reproduce OS mouse routing or Spyder's Qt event loop.
