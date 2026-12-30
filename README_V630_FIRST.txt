HPLC/LC–MS Toolkit v6.3.0 — amino-acid amides / NH3 loss

Run this source release in the same Analysis Engines Conda environment as v6.2.0.
Open run_gui.py in Spyder, restart its kernel before launching an updated source,
and choose OligoHunter > Target definition > Amino-acid amides (−NH3).

The old amino-acid (−H2O) mode remains unchanged.
NH3-loss chain members retain a C-terminal CONH2 group, e.g., Gly2–NH2.
Terminal N-acid initiator blocks lose H2O; C-terminal amino ester blocks lose NH3.
Use V630_AMIDE_EXCHANGE_GUIDE.md for detailed limitations and examples.
The included MS examples are theoretical calculations, not measured samples.

Qt runtime checks are performed on your Windows machine; no new Conda
installation or proprietary experimental data is included in this ZIP.
