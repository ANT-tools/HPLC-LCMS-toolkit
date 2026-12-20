from __future__ import annotations

from pathlib import Path
import re
import shutil
import tempfile
import zipfile

from lcms_toolkit.core.models import Injection, Sequence
from lcms_toolkit.io.agilent_ms import read_ms_file


_SAMPLE_RE = re.compile(r"^\s*Sample name\s*:\s*(.*?)\s*$", re.I | re.M)
_FILE_RE = re.compile(r"^\s*File\s*:\s*(.*?)\s*$", re.I | re.M)
_METHOD_RE = re.compile(r"Saving Method\s+(.+?\.M)\b", re.I)
_VIAL_RE = re.compile(r"Instrument running sample\s+Vial\s+([^\s]+)", re.I)


def _injection_sort_key(path: Path):
    # ChemStation names commonly look like 001-0101.D, 002-0201.D, ...
    # where the second block carries sequence-line order before the final
    # injection replicate digits. Fall back to the filename if it differs.
    m = re.match(r"^\d+-(\d+)\.D$", path.name, re.I)
    if m:
        block = m.group(1)
        if len(block) >= 3:
            try:
                return (0, int(block[:-2]), int(block[-2:]), path.name.lower())
            except ValueError:
                pass
    return (1, path.name.lower())


def _detect_ms_polarities(d_path: Path) -> list[str]:
    info = d_path / "MSACQINF.REG"
    if info.exists():
        text = _read_text_forgiving(info)
        # The registry contains the active signal values in method order.
        values = re.findall(r"\b(?:Positive|Negative)\b", text, flags=re.I)
        ordered = []
        for value in values:
            p = value.lower()
            if not ordered or p != ordered[-1]:
                ordered.append(p)
        if len(ordered) >= 2:
            return ordered[:2]
    return ["negative", "positive"]


def _safe_extract_zip(source: Path, destination: Path) -> None:
    with zipfile.ZipFile(source) as zf:
        root = destination.resolve()
        for member in zf.infolist():
            target = (destination / member.filename).resolve()
            if root != target and root not in target.parents:
                raise ValueError(f"Unsafe ZIP member path: {member.filename}")
        zf.extractall(destination)


def _read_text_forgiving(path: Path) -> str:
    raw = path.read_bytes()
    if raw.startswith(b"\xff\xfe"):
        return raw.decode("utf-16le", "ignore").lstrip("\ufeff")
    if raw.startswith(b"\xfe\xff"):
        return raw.decode("utf-16be", "ignore").lstrip("\ufeff")
    # Registry/log files may contain embedded NULs even when their text portions
    # are byte-oriented. Removing them makes the metadata readable without
    # interpreting the binary payload.
    return raw.decode("latin1", "ignore").replace("\x00", "")


def _metadata_for_d(d_path: Path) -> tuple[str, str, str]:
    sample_name = d_path.stem
    method = ""
    vial = ""

    msparms = d_path / "MSPARMS.txt"
    if msparms.exists():
        text = _read_text_forgiving(msparms)
        m = _SAMPLE_RE.search(text)
        if m:
            sample_name = m.group(1).strip() or sample_name

    runlog = d_path / "RUN.LOG"
    if runlog.exists():
        text = _read_text_forgiving(runlog)
        m = _METHOD_RE.search(text)
        if m:
            method = m.group(1).strip()
        m = _VIAL_RE.search(text)
        if m:
            vial = m.group(1).strip("'\"")

    return sample_name, method, vial


def _find_sequence_root(path: Path) -> Path:
    if path.is_dir() and path.suffix.lower() == ".d":
        return path.parent
    if path.is_dir():
        ddirs = list(path.glob("*.D")) + list(path.glob("*.d"))
        if ddirs:
            return path
        children = [p for p in path.iterdir() if p.is_dir()]
        for child in children:
            ddirs = list(child.glob("*.D")) + list(child.glob("*.d"))
            if ddirs:
                return child
    raise ValueError(f"Could not find Agilent .D injections under {path}")


def load_agilent_sequence(path: str | Path) -> Sequence:
    """Open an Agilent sequence directory, a single .D folder, or a ZIP of either."""
    source = Path(path).expanduser().resolve()
    temp_root: Path | None = None

    if source.is_file() and source.suffix.lower() == ".zip":
        temp_root = Path(tempfile.mkdtemp(prefix="lcms_toolkit_"))
        _safe_extract_zip(source, temp_root)
        root = _find_sequence_root(temp_root)
    else:
        root = _find_sequence_root(source)

    d_paths = sorted(
        [p for p in root.iterdir() if p.is_dir() and p.suffix.lower() == ".d"],
        key=_injection_sort_key,
    )
    if source.is_dir() and source.suffix.lower() == ".d":
        d_paths = [source]

    injections: list[Injection] = []
    for d_path in d_paths:
        sample_name, method, vial = _metadata_for_d(d_path)
        inj = Injection(
            name=d_path.name,
            sample_name=sample_name,
            path=d_path,
            method=method,
            vial=vial,
        )

        polarities = _detect_ms_polarities(d_path)
        for idx, filename in enumerate(("MSD1.MS", "MSD2.MS")):
            ms_path = d_path / filename
            if not ms_path.exists():
                continue
            polarity = polarities[idx] if idx < len(polarities) else f"signal{idx + 1}"
            inj.channels[polarity] = read_ms_file(ms_path, polarity=polarity, name=ms_path.stem)
        if inj.channels:
            injections.append(inj)

    seq = Sequence(name=root.name, source=source, injections=injections, temporary_root=temp_root)
    return seq


def cleanup_sequence(sequence: Sequence) -> None:
    if sequence.temporary_root and sequence.temporary_root.exists():
        shutil.rmtree(sequence.temporary_root, ignore_errors=True)
        sequence.temporary_root = None
