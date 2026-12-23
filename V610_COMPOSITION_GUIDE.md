# v6.1 — Glycine product-composition plots

This update adds a **Composition plots: stacked bars / area…** button to the
**General Plot** workspace. It reproduces the two chart formats shown in the
user's examples, without requiring you to precompute individual stack heights.

## Running in your existing environment

Extract the package to a new directory, launch `run_gui.py` from Spyder with the
**Analysis Engines** environment and import a CSV/TSV file with **General Plot:
CSV / TXT / WDF…**. No separate Conda environment is needed when your current
one has the toolkit dependencies. This is source code, not a compiled installer.

## Prepare your NMR table

Each row must contain a reaction cycle and amounts assigned to each product.
Use unique cycle rows for one experiment, or a `Replicate` column identifying
three independent reaction vessels. Include only nonnegative, calibrated
quantities. Example header:

```
Cycle,Replicate,Gly,Gly2,Gly3,Gly4,Gly-NH2,Gly2-NH2,Gly3-NH2,DKP
```

Do not mix *molecule numbers* with *glycine-residue equivalents*. Correct the
NMR integrals for the number of contributing protons/assignments and for
quantitative acquisition limitations before plotting. This version does **not**
process raw Bruker FID or derive conversion directly from NMR integrations.

## Build a figure

1. In General Plot, load one or more CSV/TSV files.
2. Click **Composition plots: stacked bars / area…**.
3. Choose the imported dataset, the `Cycle` column, and an optional
   `Replicate` column if you have independently prepared reactions.
4. Select the included product columns in the table. Edit each product's
   **Gly residues** count if necessary. Defaults recognized automatically:
   Gly=1, Gly2=2, Gly3=3, Gly4=4, Gly-NH2=1, Gly2-NH2=2,
   Gly3-NH2=3, DKP=2 **for pure glycine cyclo-dipeptide only**.
   Unknown species require an explicit residue count for residue-weighted
   analysis (and remain unchecked by default).
5. Choose the scientific basis:
   - **Molecule amounts → residue fractions:** multiply each molecule's amount
     by the number of glycine residues, then normalize within the reaction.
   - **Residue equivalents → residue fractions:** values already represent
     glycine-residue units; do *not* weight them a second time.
   - **Molecule amounts → molecular fractions:** percentage of product molecules
     rather than percentage of glycine residues.
6. Choose plot type:
   - **100% stacked bars:** cycles are distinct categorical positions. For
     example `0`, `1`, `2`, `8` display as four equally spaced bars.
   - **100% stacked area:** requires numeric cycles and draws areas joined
     between observed values. A line across a missing interval is a visual
     interpolation, **not** a measurement at unsampled cycles.
   - **Component trends ± SD:** independent mean % fractions with sample SD
     errors for each product. Optional faint individual replicate trajectories.
7. Choose palette, species colors, title, axis labels and legend location.
8. Click **Update preview**, then **Export figure + data…**.

Export formats: SVG, PNG, PDF and TIFF. Export automatically writes companion
`*_mean_sd.csv`, `*_by_replicate.csv`, and `*_metadata.json` files recording
residue weights, normalization basis and replicate counts. SVG/PDF are vector
formats for manuscript figures. This pipeline is separate from the single-MS
Qt screenshot/export feature, which remains unchanged.

## Replicate handling and statistical interpretation

Every reaction is normalized independently to 100% *of the included assigned
products*. At each cycle, the program calculates the mean and sample SD
(`ddof=1`) across independent reactions (usually n=3). If only one reaction is
present at a cycle, SD is **missing**, never reported as zero. Replicates of
one vessel at successive cycle times are **not independent**.

**Do not attach ordinary ±SD bars to the cumulative tops of a stacked plot.**
They can misrepresent covariance in compositional data. Instead, use the
companion **Component trends ± SD** plot when the uncertainty needs to be
visible. All per-component SDs are still exported numerically for the stacked
plots.

## Interpreting 100% distributions

A stack totaling 100% means **100% of the included, identified products**, not
100% glycine conversion or a verified mass balance. Missing/unassigned species
and NMR integration biases can affect all fractions. For actual conversion,
quantify unreacted starting glycine against a validated total-equivalent
reference or quantitative mass balance.

## Saved sessions

The composition builder's selected dataset/source, mapping, colors, basis,
plot choice, title and other options are recorded as part of the v6.1
`.hplcms` analysis session. Imported source tables remain in the session.
The original v6.0 session format version is preserved for backward compatibility.
An older v6.0 application may ignore the new composition settings but can still
load the underlying data.

## Example files and validation

`examples/SYNTHETIC_independent_cycles.csv` demonstrates categorical bar
positions 0,1,2,8. `examples/SYNTHETIC_glycine_replicates.csv` demonstrates
three separately generated synthetic reaction measurements at cycles 0–5.
These are **not** the user's experimental NMR data. PNG illustrations and
associated exports are in the same folder.

Run `PYTHONPATH=src python -m pytest -q` for backend regressions and run
`python tools/check_v610_qt_windows.py` for a Windows Qt+Matplotlib smoke test
in your Analysis Engines environment. The GUI needs local Windows testing.
