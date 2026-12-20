from __future__ import annotations

"""Agilent HPLC/DAD chromatogram import via the open-source rainbow backend.

The rest of the toolkit sees only :class:`ChromatogramDataset`; rainbow is an
I/O implementation detail.  This keeps plotting/overlay code vendor-neutral and
allows a different Agilent backend to be substituted later without changing the
GUI or scientific processing layer.
"""

from pathlib import Path
import shutil
import tempfile
import zipfile

import numpy as np

from lcms_toolkit.core.models import ChromatogramDataset, Injection, Sequence
from lcms_toolkit.io.agilent_sequence import (
    _find_sequence_root,
    _injection_sort_key,
    _metadata_for_d,
    _safe_extract_zip,
)


def _string_metadata(meta: object) -> dict[str, str]:
    if not isinstance(meta, dict):
        return {}
    out: dict[str, str] = {}
    for key, value in meta.items():
        if value is None:
            continue
        if isinstance(value, (str, int, float, bool)):
            out[str(key)] = str(value)
        else:
            out[str(key)] = repr(value)
    return out


def _load_rainbow_reader():
    """Return the Agilent reader from the *rainbow-api* distribution.

    There is an unrelated PyPI distribution named ``rainbow`` which exposes the
    same import name but does not provide chromatography readers.  Import the
    Agilent backend explicitly and provide a diagnostic that makes this package
    collision obvious instead of failing later with ``module rainbow has no
    attribute read``.
    """
    try:
        import rainbow as rb  # type: ignore
    except ImportError as exc:
        raise ImportError(
            "HPLC visualization requires the 'rainbow-api' package. "
            "Run setup_windows.bat again or install it with: pip install rainbow-api"
        ) from exc

    # Preferred public API.
    reader = getattr(rb, "read", None)
    if callable(reader):
        return reader

    # Some installations may not re-export read() at package top level.
    try:
        from rainbow.agilent import read as agilent_read  # type: ignore
        if callable(agilent_read):
            return agilent_read
    except Exception:
        pass

    # Diagnose the very common PyPI package-name collision.
    try:
        from importlib.metadata import PackageNotFoundError, version
        try:
            api_ver = version("rainbow-api")
        except PackageNotFoundError:
            api_ver = "not installed"
        try:
            other_ver = version("rainbow")
        except PackageNotFoundError:
            other_ver = "not installed"
    except Exception:
        api_ver = "unknown"
        other_ver = "unknown"

    module_path = getattr(rb, "__file__", "unknown")
    raise ImportError(
        "The imported 'rainbow' module is not the chromatography package expected "
        "by the toolkit. This is usually caused by the unrelated PyPI package "
        "named 'rainbow' shadowing 'rainbow-api'.\n\n"
        f"Imported module: {module_path}\n"
        f"rainbow-api distribution: {api_ver}\n"
        f"rainbow distribution: {other_ver}\n\n"
        "Run setup_windows.bat from this toolkit version. It removes the conflicting "
        "package and reinstalls/verifies rainbow-api."
    )


def _dataset_from_rainbow(datafile, d_path: Path) -> ChromatogramDataset | None:
    detector = str(getattr(datafile, "detector", "Unknown") or "Unknown")
    if detector.upper() == "MS":
        return None

    x = np.asarray(getattr(datafile, "xlabels"), dtype=float)
    data = np.asarray(getattr(datafile, "data"), dtype=float)
    if data.ndim == 1:
        data = data[:, None]
    if data.ndim != 2:
        return None
    # rainbow documents rows=time and columns=channel labels. Be forgiving of
    # unusual readers that return the transpose.
    if data.shape[0] != x.size and data.shape[1] == x.size:
        data = data.T
    if data.shape[0] != x.size:
        raise ValueError(
            f"Unexpected HPLC data shape for {getattr(datafile, 'name', 'unknown')}: "
            f"time={x.size}, data={data.shape}"
        )

    raw_labels = getattr(datafile, "ylabels", None)
    if raw_labels is None:
        labels = tuple(str(i + 1) for i in range(data.shape[1]))
    else:
        arr = np.asarray(raw_labels).reshape(-1)
        labels = tuple(str(v) for v in arr)
        if len(labels) != data.shape[1]:
            labels = tuple(str(i + 1) for i in range(data.shape[1]))

    meta = _string_metadata(getattr(datafile, "metadata", {}))
    unit = meta.get("unit", meta.get("units", "Signal"))
    name = str(getattr(datafile, "name", "chromatogram"))
    return ChromatogramDataset(
        name=name,
        detector=detector,
        time_min=x,
        channel_labels=labels,
        data=data,
        unit=unit,
        source_path=d_path / name,
        metadata=meta,
    )


def _find_d_paths(root: Path, source: Path) -> list[Path]:
    if source.is_dir() and source.suffix.lower() == ".d":
        return [source]
    direct = [p for p in root.iterdir() if p.is_dir() and p.suffix.lower() == ".d"]
    if direct:
        return sorted(direct, key=_injection_sort_key)
    return sorted(
        [p for p in root.rglob("*") if p.is_dir() and p.suffix.lower() == ".d"],
        key=lambda p: (str(p.parent).lower(), _injection_sort_key(p)),
    )


def load_agilent_hplc(path: str | Path) -> Sequence:
    """Load Agilent ChemStation/OpenLab-compatible HPLC chromatograms.

    ``path`` may be a sequence ZIP, a sequence directory, or one ``.D`` folder.
    Detector data are decoded by ``rainbow-api`` and converted into the toolkit's
    vendor-neutral :class:`ChromatogramDataset` model.
    """
    rainbow_read = _load_rainbow_reader()
    source = Path(path).expanduser().resolve()
    temp_root: Path | None = None

    if source.is_file() and source.suffix.lower() == ".zip":
        temp_root = Path(tempfile.mkdtemp(prefix="hplc_toolkit_"))
        _safe_extract_zip(source, temp_root)
        try:
            root = _find_sequence_root(temp_root)
        except ValueError:
            # Some sequence exports have another wrapper directory; recurse.
            ddirs = [p for p in temp_root.rglob("*") if p.is_dir() and p.suffix.lower() == ".d"]
            if not ddirs:
                shutil.rmtree(temp_root, ignore_errors=True)
                raise
            root = ddirs[0].parent
    else:
        root = _find_sequence_root(source)

    d_paths = _find_d_paths(root, source)
    injections: list[Injection] = []
    for d_path in d_paths:
        sample_name, method, vial = _metadata_for_d(d_path)
        try:
            datadir = rainbow_read(str(d_path))
        except Exception as exc:
            # Keep the failed dataset visible in the error rather than silently
            # skipping an instrument format we have not validated yet.
            raise ValueError(f"Could not parse HPLC data in {d_path.name}: {exc}") from exc
        if datadir is None:
            continue

        directory_meta = _string_metadata(getattr(datadir, "metadata", {}))
        sample_name = directory_meta.get("sample", sample_name) or sample_name
        method = directory_meta.get("acq_method", method) or method
        vial = directory_meta.get("vialpos", vial) or vial
        inj = Injection(
            name=d_path.name,
            sample_name=sample_name,
            path=d_path,
            method=method,
            vial=vial,
            metadata={"source_type": "agilent_hplc", **directory_meta},
        )
        for datafile in getattr(datadir, "datafiles", []):
            dataset = _dataset_from_rainbow(datafile, d_path)
            if dataset is None:
                continue
            key = dataset.name
            if key in inj.chromatograms:
                base = key
                n = 2
                while f"{base} ({n})" in inj.chromatograms:
                    n += 1
                key = f"{base} ({n})"
            inj.chromatograms[key] = dataset
        if inj.chromatograms:
            injections.append(inj)

    if not injections:
        if temp_root:
            shutil.rmtree(temp_root, ignore_errors=True)
        raise ValueError("No supported HPLC detector chromatograms were found in this dataset")

    return Sequence(
        name=root.name,
        source=source,
        injections=injections,
        temporary_root=temp_root,
    )
