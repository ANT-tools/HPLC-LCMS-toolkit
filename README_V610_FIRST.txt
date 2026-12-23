HPLC / LC-MS TOOLKIT v6.1 — COMPOSITION PLOT UPDATE
====================================================

Your existing Analysis Engines Conda environment is supported.
No new Conda environment is required.

1. Extract this ZIP to a NEW folder (keep your working v6.0/v0.5.7).
2. In Spyder, use your Analysis Engines Python interpreter.
3. Open run_gui.py, press F5.
4. Click General Plot: CSV / TXT / WDF… and load the synthetic CSV
   in examples/SYNTHETIC_glycine_replicates.csv.
5. Click Composition plots: stacked bars / area… in General Plot.
6. Choose Cycle, Replicate, product species; Data represent:
   Residue equivalents -> residue fractions.
7. Click Update preview, try stacked area, stacked bars and component SD.
8. Export to SVG, PDF, PNG or TIFF and check the companion CSVs.
9. File -> Save session; reopen and verify your composition settings.

Read V610_COMPOSITION_GUIDE.md before using with real quantitative NMR data.
All provided demo numbers are SYNTHETIC, not experimental measurements.

The user-visible Qt GUI and Windows exporter still need verification locally.
