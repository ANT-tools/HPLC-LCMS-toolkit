from __future__ import annotations

"""Import exported mass spectra from delimited text/CSV files.

The reader is intentionally conservative: it never invents a polarity and it
keeps the numeric m/z values exactly as exported.  It supports the Agilent
ChemStation-style files supplied during v0.2 development (UTF-16, tab-delimited, no header),
as well as conventional UTF-8 comma/tab/semicolon-delimited two-column files
with optional headers.
"""

from collections import defaultdict
from pathlib import Path
import csv
import io
import re
from typing import Iterable

import numpy as np

from lcms_toolkit.core.models import Injection, MassScan, MSChannel, Sequence


_POLARITY_RE = re.compile(r"(?:^|[_\-\s])(POSITIVE|NEGATIVE|POS|NEG)$", re.I)
_MZ_NAMES = {"mz", "m/z", "mass", "mass-to-charge", "mass to charge", "mass_to_charge"}
_INT_NAMES = {"intensity", "abundance", "relative intensity", "relative_intensity", "signal", "counts"}


def infer_polarity_from_filename(path: str | Path) -> str | None:
    stem = Path(path).stem.strip()
    m = _POLARITY_RE.search(stem)
    if not m:
        return None
    token = m.group(1).lower()
    return "positive" if token in {"pos", "positive"} else "negative"


def sample_name_from_filename(path: str | Path) -> str:
    stem = Path(path).stem.strip()
    return _POLARITY_RE.sub("", stem).rstrip("_- ") or stem


def _decode_text(raw: bytes) -> tuple[str, str]:
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
        return raw.decode("utf-16"), "utf-16"

    # UTF-16 without a BOM is common in old instrument exports. A high NUL-byte
    # fraction is a good, deterministic signal and avoids mangling it as latin-1.
    if raw[:4096].count(b"\x00") > max(4, len(raw[:4096]) // 8):
        for enc in ("utf-16le", "utf-16be"):
            try:
                text = raw.decode(enc)
                if text.count("\ufffd") == 0:
                    return text.lstrip("\ufeff"), enc
            except UnicodeDecodeError:
                pass

    for enc in ("utf-8-sig", "cp1252", "latin1"):
        try:
            return raw.decode(enc), enc
        except UnicodeDecodeError:
            continue
    raise ValueError("Could not decode text file")


def _as_float(value: str) -> float | None:
    value = value.strip().strip('"').replace("\u2212", "-")
    if not value:
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _delimiter_score(text: str, delimiter: str) -> int:
    score = 0
    reader = csv.reader(io.StringIO(text), delimiter=delimiter)
    for row in reader:
        if len(row) < 2:
            continue
        numeric = sum(_as_float(cell) is not None for cell in row)
        if numeric >= 2:
            score += 1
        if score >= 200:
            break
    return score


def _detect_delimiter(text: str) -> str:
    candidates = ["\t", ",", ";"]
    scores = {d: _delimiter_score(text, d) for d in candidates}
    delimiter = max(scores, key=scores.get)
    if scores[delimiter] == 0:
        # Last-resort whitespace parsing is handled by the row parser.
        return "whitespace"
    return delimiter


def _normalized_header(cell: str) -> str:
    return re.sub(r"\s+", " ", cell.strip().lower().replace("_", " "))


def _parse_rows(text: str, delimiter: str) -> tuple[np.ndarray, np.ndarray, bool]:
    if delimiter == "whitespace":
        rows = [re.split(r"\s+", line.strip()) for line in text.splitlines() if line.strip()]
    else:
        rows = list(csv.reader(io.StringIO(text), delimiter=delimiter))

    mz_idx = int_idx = None
    had_header = False

    # Look near the beginning for explicit column labels. Metadata lines above
    # the header are allowed.
    for row in rows[:50]:
        normalized = [_normalized_header(cell) for cell in row]
        for i, name in enumerate(normalized):
            if name in _MZ_NAMES:
                mz_idx = i
            if name in _INT_NAMES:
                int_idx = i
        if mz_idx is not None and int_idx is not None:
            had_header = True
            break

    mz_values: list[float] = []
    intensity_values: list[float] = []

    for row in rows:
        if not row:
            continue
        if mz_idx is not None and int_idx is not None:
            if max(mz_idx, int_idx) >= len(row):
                continue
            x = _as_float(row[mz_idx])
            y = _as_float(row[int_idx])
        else:
            nums = [(i, _as_float(cell)) for i, cell in enumerate(row)]
            nums = [(i, v) for i, v in nums if v is not None]
            if len(nums) < 2:
                continue
            # For headerless spectra, the first two numeric fields are treated
            # as m/z and intensity. Extra numeric columns are preserved nowhere
            # rather than guessed into scientific meaning.
            x, y = nums[0][1], nums[1][1]
        if x is None or y is None or not np.isfinite(x) or not np.isfinite(y):
            continue
        mz_values.append(float(x))
        intensity_values.append(float(y))

    if not mz_values:
        raise ValueError("No numeric m/z–intensity pairs were found in the CSV/text file")

    mz = np.asarray(mz_values, dtype=float)
    intensity = np.asarray(intensity_values, dtype=float)

    order = np.argsort(mz, kind="stable")
    mz = mz[order]
    intensity = intensity[order]

    # Duplicate m/z rows are summed rather than silently discarded.
    unique_mz, inverse = np.unique(mz, return_inverse=True)
    if unique_mz.size != mz.size:
        summed = np.zeros(unique_mz.size, dtype=float)
        np.add.at(summed, inverse, intensity)
        mz, intensity = unique_mz, summed

    return mz, intensity, had_header


def read_csv_spectrum(path: str | Path, *, polarity: str | None = None) -> MSChannel:
    source = Path(path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(source)

    pol = (polarity or infer_polarity_from_filename(source) or "").lower().strip()
    if pol in {"pos", "+"}:
        pol = "positive"
    elif pol in {"neg", "-"}:
        pol = "negative"
    if pol not in {"positive", "negative"}:
        raise ValueError(
            f"Could not determine polarity for {source.name}. "
            "Choose positive or negative when importing the file."
        )

    raw = source.read_bytes()
    text, encoding = _decode_text(raw)
    delimiter = _detect_delimiter(text)
    mz, intensity, had_header = _parse_rows(text, delimiter)

    max_i = float(np.nanmax(intensity)) if intensity.size else 0.0
    normalized_to_100 = bool(max_i > 0 and abs(max_i - 100.0) <= 1e-6)

    scan = MassScan(time_min=0.0, mz=mz, intensity=intensity, tic=None)
    metadata = {
        "source_type": "csv_spectrum",
        "pre_aggregated": "true",
        "persistence_available": "false",
        "encoding": encoding,
        "delimiter": {"\t": "tab", ",": "comma", ";": "semicolon"}.get(delimiter, delimiter),
        "header_detected": str(had_header).lower(),
        "intensity_normalized_to_100": str(normalized_to_100).lower(),
        "mz_min": f"{float(mz.min()):.10g}",
        "mz_max": f"{float(mz.max()):.10g}",
        "point_count": str(int(mz.size)),
    }
    return MSChannel(
        name=source.stem,
        polarity=pol,
        scans=(scan,),
        source_path=source,
        metadata=metadata,
    )


def load_csv_spectra(
    paths: Iterable[str | Path],
    *,
    polarity_overrides: dict[str, str] | None = None,
) -> Sequence:
    """Load one or more exported spectra, grouping POS/NEG filename pairs.

    Files such as SAMPLE_POS.CSV and SAMPLE_NEG.CSV become one Injection with
    positive and negative channels. Files that do not encode polarity in their
    name require an entry in ``polarity_overrides`` keyed by resolved path.
    """
    resolved = [Path(p).expanduser().resolve() for p in paths]
    if not resolved:
        raise ValueError("No CSV files selected")

    overrides = {str(Path(k).expanduser().resolve()): v for k, v in (polarity_overrides or {}).items()}
    grouped: dict[str, list[Path]] = defaultdict(list)
    for path in resolved:
        grouped[sample_name_from_filename(path)].append(path)

    injections: list[Injection] = []
    for sample_name in sorted(grouped, key=str.lower):
        files = sorted(grouped[sample_name], key=lambda p: p.name.lower())
        inj = Injection(
            name=sample_name,
            sample_name=sample_name,
            path=files[0].parent,
            method="CSV/text spectrum export",
            metadata={"source_type": "csv_spectrum", "files": "; ".join(p.name for p in files)},
        )
        for path in files:
            pol = infer_polarity_from_filename(path) or overrides.get(str(path))
            channel = read_csv_spectrum(path, polarity=pol)
            if channel.polarity in inj.channels:
                raise ValueError(
                    f"Multiple {channel.polarity} CSV spectra were grouped as '{sample_name}'. "
                    "Rename files so each sample/polarity pair is unique or import them separately."
                )
            inj.channels[channel.polarity] = channel
        injections.append(inj)

    common_parent = Path(resolved[0]).parent
    name = common_parent.name if len(injections) > 1 else injections[0].sample_name
    return Sequence(name=f"CSV: {name}", source=common_parent, injections=injections)
