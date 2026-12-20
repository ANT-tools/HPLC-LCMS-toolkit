from __future__ import annotations

"""Unified run loader for Agilent datasets.

v0.4.2 performs a deliberately light first pass: native MS is decoded
immediately, while potentially expensive chromatography/DAD decoding is lazy.
The GUI can therefore present an injection quickly and load chromatography only
when the user first opens that view. Once decoded, chromatograms remain attached
to the Injection and are reused for the rest of the session.
"""

from pathlib import Path
import shutil
import tempfile

from lcms_toolkit.core.models import Injection, Sequence
from lcms_toolkit.io.agilent_ms import read_ms_file
from lcms_toolkit.io.agilent_sequence import (
    _detect_ms_polarities,
    _find_sequence_root,
    _injection_sort_key,
    _metadata_for_d,
    _safe_extract_zip,
)
from lcms_toolkit.io.agilent_hplc import _dataset_from_rainbow, _load_rainbow_reader, _string_metadata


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


def _has_chromatography_files(d_path: Path) -> bool:
    """Cheaply detect likely chromatography/DAD content without parsing it."""
    try:
        for p in d_path.iterdir():
            if p.is_file() and p.suffix.lower() in {".ch", ".uv"}:
                return True
    except OSError:
        pass
    return False



def _rainbow_reader_optional():
    """Compatibility hook used by regression tests and plugin callers.

    v0.4.2 intentionally avoids importing rainbow during the initial discovery
    pass, so the default reader is ``None``. Tests/plugins may inject a reader
    here; when they do, load_agilent_run preserves the older eager behavior.
    """
    return None, ""

def load_agilent_chromatography_for_injection(injection: Injection) -> dict[str, object]:
    """Decode chromatography for one already-discovered injection.

    The function returns plain results rather than mutating the injection so it
    is safe to execute in a Qt background worker. The GUI applies the returned
    datasets on the main thread.
    """
    rainbow_read = _load_rainbow_reader()
    d_path = Path(injection.path)
    datadir = rainbow_read(str(d_path))
    if datadir is None:
        return {"chromatograms": {}, "metadata": {}, "sample_name": injection.sample_name,
                "method": injection.method, "vial": injection.vial}

    directory_meta = _string_metadata(getattr(datadir, "metadata", {}) or {})
    datasets = {}
    for datafile in getattr(datadir, "datafiles", []):
        dataset = _dataset_from_rainbow(datafile, d_path)
        if dataset is None:
            continue
        key = dataset.name
        if key in datasets:
            base = key
            n = 2
            while f"{base} ({n})" in datasets:
                n += 1
            key = f"{base} ({n})"
        datasets[key] = dataset

    return {
        "chromatograms": datasets,
        "metadata": directory_meta,
        "sample_name": str(directory_meta.get("sample", injection.sample_name) or injection.sample_name),
        "method": str(directory_meta.get("acq_method", injection.method) or injection.method),
        "vial": str(directory_meta.get("vialpos", injection.vial) or injection.vial),
    }


def load_agilent_run(path: str | Path) -> Sequence:
    """Discover an Agilent run with fast, lazy chromatography loading.

    Native ChemStation MS channels are decoded on the first pass. HPLC/DAD
    presence is detected from inexpensive file inspection and decoded only when
    requested by the GUI. This substantially reduces time-to-first-spectrum for
    LC-MS and direct-inject sequence archives.
    """
    source = Path(path).expanduser().resolve()
    temp_root: Path | None = None

    if source.is_file() and source.suffix.lower() == ".zip":
        temp_root = Path(tempfile.mkdtemp(prefix="lcms_unified_"))
        _safe_extract_zip(source, temp_root)
        try:
            root = _find_sequence_root(temp_root)
        except ValueError:
            ddirs = [p for p in temp_root.rglob("*") if p.is_dir() and p.suffix.lower() == ".d"]
            if not ddirs:
                shutil.rmtree(temp_root, ignore_errors=True)
                raise
            root = ddirs[0].parent
    else:
        root = _find_sequence_root(source)

    d_paths = _find_d_paths(root, source)
    if not d_paths:
        if temp_root:
            shutil.rmtree(temp_root, ignore_errors=True)
        raise ValueError("No Agilent .D injections were found")

    eager_reader, eager_warning = _rainbow_reader_optional()
    injections: list[Injection] = []
    for d_path in d_paths:
        sample_name, method, vial = _metadata_for_d(d_path)
        chrom_available = _has_chromatography_files(d_path)
        inj = Injection(
            name=d_path.name,
            sample_name=sample_name,
            path=d_path,
            method=method,
            vial=vial,
            metadata={"source_type": "agilent_unified", "chromatography_lazy": "true" if chrom_available else "false"},
            chromatography_available=chrom_available,
            chromatography_loaded=not chrom_available,
        )

        polarities = _detect_ms_polarities(d_path)
        for idx, filename in enumerate(("MSD1.MS", "MSD2.MS")):
            ms_path = d_path / filename
            if not ms_path.exists():
                continue
            polarity = polarities[idx] if idx < len(polarities) else f"signal{idx + 1}"
            inj.channels[polarity] = read_ms_file(ms_path, polarity=polarity, name=ms_path.stem)

        if eager_warning:
            inj.metadata["chromatography_load_warning"] = eager_warning
        if callable(eager_reader):
            try:
                datadir=eager_reader(str(d_path))
                if datadir is not None:
                    directory_meta=_string_metadata(getattr(datadir,"metadata",{}) or {})
                    inj.metadata.update(directory_meta);inj.sample_name=str(directory_meta.get("sample",inj.sample_name) or inj.sample_name);inj.method=str(directory_meta.get("acq_method",inj.method) or inj.method);inj.vial=str(directory_meta.get("vialpos",inj.vial) or inj.vial)
                    for datafile in getattr(datadir,"datafiles",[]):
                        dataset=_dataset_from_rainbow(datafile,d_path)
                        if dataset is not None:inj.chromatograms[dataset.name]=dataset
                    inj.chromatography_available=bool(inj.chromatograms);inj.chromatography_loaded=True
            except Exception as exc:
                inj.metadata["chromatography_load_warning"]=str(exc)
        if inj.channels or inj.chromatography_available or inj.chromatograms:
            injections.append(inj)

    if not injections:
        if temp_root:
            shutil.rmtree(temp_root, ignore_errors=True)
        raise ValueError("No supported MS or chromatographic signals were found")

    return Sequence(name=root.name, source=source, injections=injections, temporary_root=temp_root)
