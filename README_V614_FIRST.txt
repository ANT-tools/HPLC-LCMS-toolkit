HPLC / LC-MS Toolkit v6.1.4 — annotation layers

This is a development candidate, not a standalone Windows application.
Keep your original v6.1.3 folder safe.

1. Extract this full archive to a NEW folder.
2. In Spyder, keep your existing Analysis Engines Python interpreter.
3. Restart the Spyder kernel, run run_gui.py from this folder.
4. Load an MS spectrum and add a persistent annotation.
5. Open "MS peaks & annotations". Keep "Drag annotation text on the MS plot" checked.
6. Left-drag the RED TEXT to a clear area of the graph. The measured m/z and marker do NOT move.
7. Select the annotation table row and click "Reset selected label position" to undo manual placement.
8. In the "Automatic m/z labels" list, uncheck individual peak labels that interfere.
9. Save analysis session (.hplcms), close, reopen, and re-check label position and auto label preferences.
10. For an automated Qt smoke test: python tools/check_v614_annotation_layers_windows.py

If installing the HOTFIX instead, extract overlay files into the EXISTING v6.1.3 folder
that contains src and run_gui.py, confirm replacement and restart Spyder kernel.

See V614_DRAGGABLE_MS_LABELS.md for details, caveats, and notes.
