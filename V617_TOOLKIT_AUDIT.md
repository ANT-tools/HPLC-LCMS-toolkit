# HPLC / LC–MS Toolkit — source/performance audit (v6.1.7 candidate)

**Reference:** v6.1.6 source tree at the beginning of the audit; fixes layered only onto that version. **Scope:** Python/Qt process lifecycle, session I/O, memory/cache behavior, instrument import state, export workload, numerical code regression. This is a *source-level* audit and synthetic benchmark, not a certified test of proprietary Agilent instruments or the Windows native runtime.

## Verified findings and actions

| Severity | Finding in v6.1.6 | v6.1.7 action | Verification |
|---|---|---|---|
| Critical UX | `_autosave_session` invoked `_write_session` synchronously on the GUI timer and blocked the Qt event loop for all ZIP compression | Queue a Qt worker and send the immutable snapshot to it. Keep all widget reads and updates in Qt's thread | Static source check, backend roundtrip and thread/close guard tests; Windows native test pending |
| High | Every save compressed and rewrote all loaded MS scans, DAD arrays, and tables even when only a label moved | Content-addressed compressed `*.assets` sidecar plus small atomic v2 manifests, immutable MS-channel asset-reference reuse | Hash/mtime and no-repacking tests; synthetic timing below |
| High | `app.main()` called a blocking `app.exec()` when it believed it created `QApplication`, including certain IPython launch paths; it could also call nested `processEvents()` while replacing a window | Detect IPython, enable its Qt integration, never call `exec()` there; retain a strong QApplication reference and handle hidden/visible windows separately | Simulated Qt ownership/relaunch test passed; Windows native crash remains **unconfirmed** |
| High | Window shutdown could proceed while an asynchronous import was still accessing data and later deliver signals to deleted Qt widgets | Reject close while import/save workers are active, defer close while the save completes; stop timers and clean sources on normal close | Source regression tests; Windows race testing still needed |
| Medium | Large session reopen used synchronous ZIP decompression in the main window | Decompress and parse the session in a worker; rebind Qt controls on the main thread via QObject slots | Backend tests; Windows GUI restore pending |
| Medium | Original v1 `.hplcms` users could risk breaking portability if silently replaced by linked state | Preserve embedded mode when saving the same legacy file; explicit Save As converts to new lightweight mode; standalone/portable exports remain available | Storage-mode and old-format tests |
| Medium | Incremental caches could grow when data was removed or edited across sessions | Add read-only asset accounting and explicit offline unused-cache pruning that respects autosave links | Cleanup/dry-run tests |

## Existing strengths (retained)

- The MS aggregation backend already limits cached prepared matrices (12 entries and a 384 MiB total budget) and uses shared-grid prefix sums for repeated RT-window aggregation.
- The GUI already has a small 64-entry aggregated-spectrum result cache, lazy DAD trace parsing, and peak-preserving display decimation. These mechanisms were not bypassed or modified.
- OligoHunter, LC/MS readers, general-trace transformations and plotting validation have an established pytest suite. Scientific algorithms and numerical constants were unchanged by this update.
- Qt PNG export already bounds output to 55 million pixels; the bound helps but can still require hundreds of MiB for a rendered RGBA canvas.

## Remaining technical debt / recommendations (not claimed fixed)

1. **Medium: monolithic GUI.** `gui/main_window.py` exceeds 3,800 lines after the session changes. Isolate session controller, import jobs, annotation controller, General Plot controller and export actions into testable modules in a later architectural update. That requires GUI-level regression testing; avoid doing it together with this stability patch.
2. **Medium: export memory spikes.** A 55-million-pixel Qt image needs about 220 MB for just the RGBA canvas, plus source SVG/Qt graphics buffers. Consider a smaller default output cap or memory-aware chunked export after preserving scientific fidelity.
3. **Medium: unbounded GUI-level DAD trace cache.** `_chrom_trace_cache` retains selected wavelength traces until source sequence replacement. Assess peak memory when dozens/hundreds of DAD channels are selected.
4. **Medium: source table dtypes.** Session tables use CSV serialization; pandas may infer datatypes differently on re-import (e.g. strings with leading zeros or date-like columns). Consider an Arrow/Parquet or schema-aware table format after verifying dependency and legacy compatibility. No numeric peak array was converted to a lower precision by this patch.
5. **Medium: session first-save disk footprint.** A lossless numerical snapshot must occupy disk space, even if the `.hplcms` manifest is tiny. A reference-only mode could be smaller but would require full source files and re-decoding on reload. This update deliberately prioritizes reliable resume without reimport.
6. **High: native Windows validation.** Spyder/IPython version, PySide6 ABI, pyqtgraph renderers, and running QThreadPool tasks may influence a process crash. Confirm with a clean kernel and the same Analysis Engines interpreter. Source-only tests cannot exclude a native segmentation fault.
7. **Medium: snapshots of mutable plugin data.** Snapshotting assumes imported MS scans and DAD arrays stay immutable (as the current model enforces) and operations create derived traces rather than editing raw arrays in place. Future editing features must not mutate a shared array during a worker save.
8. **Low: installed environment isolation.** The existing Conda setup script may update dependencies inside Analysis Engines via `pip install -e .`. Check package compatibility with other analysis tools before running it; this update can run in the already-configured environment without reinstalling.

## Benchmark: synthetic MS source, not lab data

Two MS scans × 400,000 mass points each, `float64`, on this Linux container:

| Metric | Embedded v1 session | Incremental v2 session |
|---|---:|---:|
| Main `.hplcms` | 10.202 MiB | 1.23 KiB |
| Companion asset cache | Not applicable | 10.238 MiB |
| Initial save time | 0.496 s | 0.346 s |
| Repeat save after metadata edit | Full archive rewrite | 0.001 s |
| Autosave after metadata edit | Full archive rewrite | 0.001 s |

These values reflect just one synthetic scenario; actual timing depends on number of `.D` injections, available RAM, disk speed and data compressibility. The cumulative footprint of v2 is about the same as v1 for this synthetic example; the important improvement is **incremental saves without GUI blocking**.

## Test gate

Run from the extracted source folder:

```text
PYTHONPATH=src python -m pytest -q
python -m compileall -q src
python tools/check_v617_session_storage.py path/to/your_session.hplcms
```

Windows/Spyder interactive tests are intentionally **not** counted as passing unless executed in that environment. Inspect the included `V617_PERFORMANCE_SESSION_GUIDE.md` before moving, copying or cleaning a v2 session.
