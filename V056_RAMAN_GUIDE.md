# v0.5.6 — Raman workflow and validation

## In the GUI

1. Open `General Plot: CSV / TXT / WDF…` and choose one or more files.
2. Simple two-column input files automatically create a trace. Choose the trace in `Plot traces / derived traces`.
3. Under `Baseline correction`, choose `AsLS` with log10(lambda)=5, asymmetry=0.01, or try `Rolling percentile`.
4. Click `Baseline-correct selected trace(s)`. Original traces are retained but hidden; corrected results are visible. Toggle checkboxes to compare.
5. Use `Plot settings` to change line/points, markers, axes, styles. Use `Export plot` for publication figures and `Export selected trace CSV…` for numerical results plus a metadata JSON.

## WDF support / scope

A deliberately constrained read-only importer supports single-spectrum Renishaw WiRE WDF1 (`DATA` and `XLST`, 32-bit float, one spectrum) without additional installation. Maps, depth series, exotic WDF layouts and compressed spectra show an explicit error requesting a TXT or CSV export from WiRE.

## Baseline methodology

AsLS minimizes a weighted residual term and a second-difference smoothness term. Each iteration weights points above the estimate less strongly (p=0.01) than those below (1-p=0.99). Irregular X spacing is accounted for in the second-difference operator. `lambda` sets smoothness: larger values give smoother baselines. `p` controls asymmetry. Negative corrected intensities are valid residuals and are not clipped. Missing Y values are not changed or filled in the corrected trace.

`Rolling percentile` estimates a low percentile in an adjustable window, then smooths that lower envelope; useful as a diagnostic alternative, not equivalent to AsLS.

Every result is a model-dependent estimate. Confirm band preservation and background removal visually before using corrected values for ratios, integration or assignments.

## Validation

- Matching user-supplied WDF/TXT files were compared outside the distributed source package; X and Y differed by no more than 5e-7 from ASCII rounding.
- Synthetic WDF and synthetic baseline regression tests accompany the release; no actual research spectra are bundled in the toolkit.
- Python tests and module compilation were run on Linux. Windows PySide6 interaction was not directly exercised.
