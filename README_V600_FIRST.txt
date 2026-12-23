HPLC / LC-MS Toolkit v6.0.0
============================

This release adds .hplcms save/load sessions (with optional raw-file embedding),
autosave recovery, and General Plot error bars / uncertainty bands.

Keep your known-working v0.5.7 folder. Extract v6.0 into a new folder.

Use your existing Analysis Engines Conda environment:
- In Spyder, choose that Python interpreter, restart the kernel,
  and run run_gui.py.
- If needed, edit toolkit_env.bat and run 1_INSTALL_ANACONDA.bat
  to install missing dependencies into the EXISTING environment.
  The script does NOT create a new environment.

Read V600_SESSIONS_ERRORS_GUIDE.md for instructions and limitations.

Windows Qt tests are not verified; source-level automated tests are included.
