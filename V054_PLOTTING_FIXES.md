# v0.5.4 — Plotting and scientific-consistency improvements

This release starts from **v0.5.3**, not v0.6/v0.7. No Reaction Progress,
NMR or polymerization Phase 1/2 GUI was imported.

## Plotting a generic CSV/DPT file

1. Click **General table(s) / CSV plot…**. Multiple files can be loaded in one
   dialog. Headerless two-column files are plotted immediately.
2. Open **Plot editor → Trace**:
   - **Points only** (default) displays measured point symbols without a line.
   - **Lines + points** adds line connections.
   - **Lines only** reproduces the older visual representation.
   - Choose circle, square, triangles in four orientations, diamond, pentagon,
     hexagon, star, plus or cross. Set marker size, open/filled, edge width.
3. To give a *specific dataset* its own marker: select the trace and click
   **Edit trace…**, then enable **Override global point / marker settings**.
   This also offers custom marker-edge color. If disabled, the trace follows
   the shared plot editor's marker settings.
4. Open **Plot editor → Axes**. Change X tick labels to **Integers**. Optionally
   enable **Manual X range** and enter **3 to 5**. Live and exported plots will
   then label ticks **3, 4, 5**. Set fixed spacing or independent Y ticks as
   needed. Large tick ranges are thinned automatically for readability.
5. Open **Publication/export** to select Toolkit default, Science, Nature, or
   IEEE. The Qt preview draws style-inspired colors/background/widths, while
   Matplotlib export uses the actual registered SciencePlots styles. You should
   see a warning if SciencePlots is not importable in your Spyder interpreter.
   `no-latex` is enabled by default.
6. General Plot mouse wheel zooms both X and Y at the mouse pointer; left-drag
   in Zoom mode selects a rectangle, Pan mode drags, and double-click resets.
   MS/HPLC wheel controls are retained separately.
7. Export PNG, SVG, PDF or TIFF at the selected DPI and figure dimensions.
   Markers/line modes and integer/fixed ticks are consistent across preview and
   exported graphics, though Matplotlib and Qt cannot be pixel-identical.

## Mathematical and data-quality corrections

- **Area to 1** is actual area under `|Y|` against X (trapezoidal integration),
  not a raw sum of Y magnitudes. This is an intentional change when X sampling
  intervals are unequal.
- Moving average/Gaussian smoothing no longer attenuate trace endpoints by
  artificial zero padding. All smoothing modes preserve missing-value gaps.
- Subtraction uses an averaged reference for duplicated X positions, does not
  extrapolate beyond the blank's range, and leaves raw inputs intact.
- Long-trace decimation is display-only; missing-value gaps are preserved.
- OligoHunter does not report nonpositive m/z windows as detected signals;
  mass search formulas, isotope-support rules, and classification thresholds
  are preserved. MS scans are sorted once in m/z when necessary.
- MS prepared matrices are bounded by an LRU cache memory budget.

## Install and test

Extract the release into a **new** folder. Activate your Conda environment in
Anaconda Prompt, `cd` into the extracted directory containing `pyproject.toml`,
and execute:

```bat
conda activate analysis_engines
python -m pip install -e .
python -m pip install SciencePlots
python run_gui.py
```

In Spyder, use `%runfile` on the new `run_gui.py`. Make sure Spyder's selected
interpreter is the same Conda environment where dependencies were installed.

Run automated unit tests from Anaconda Prompt (install pytest if necessary):

```bat
python -m pytest -q
```

For the detailed audit, validation checklist and remaining limitations, see
`CODE_AUDIT_V054.md`.
