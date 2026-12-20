from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import csv
import io
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class TabularDataset:
    name: str
    source_path: Path
    frame: pd.DataFrame
    delimiter: str
    encoding: str

    @property
    def numeric_columns(self) -> list[str]:
        return [str(c) for c in self.frame.columns if pd.api.types.is_numeric_dtype(self.frame[c])]


def _decode_bytes(raw: bytes) -> tuple[str, str]:
    candidates = ["utf-8-sig", "utf-16", "utf-16-le", "utf-16-be", "cp1252", "latin1"]
    for enc in candidates:
        try:
            text = raw.decode(enc)
            if text.count("\x00") < max(2, len(text) // 100):
                return text, enc
        except Exception:
            continue
    return raw.decode("latin1", errors="replace"), "latin1"


def _detect_delimiter(text: str) -> str:
    sample = "\n".join(text.splitlines()[:30])
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;|").delimiter
    except Exception:
        counts = {d: sample.count(d) for d in ["\t", ",", ";", "|"]}
        return max(counts, key=counts.get) if any(counts.values()) else ","


def load_tabular_file(path: str | Path) -> TabularDataset:
    path = Path(path).expanduser().resolve()
    if path.suffix.lower() == ".wdf":
        from lcms_toolkit.io.renishaw_wdf import read_single_wdf
        x, y = read_single_wdf(path)
        frame = pd.DataFrame({"Raman shift (cm^-1)": x, "Intensity": y})
        return TabularDataset(path.stem, path, frame, "binary", "Renishaw WiRE WDF1")
    raw = path.read_bytes()
    text, enc = _decode_bytes(raw)
    delim = _detect_delimiter(text)
    # Let pandas infer header. If every header is numeric-looking, reload as headerless.
    frame = pd.read_csv(io.StringIO(text), sep=delim, engine="python", comment="#")
    if frame.empty:
        raise ValueError(f"No tabular data found in {path.name}")
    def numericish(v):
        try:
            float(str(v).strip())
            return True
        except Exception:
            return False
    if all(numericish(c) for c in frame.columns):
        frame = pd.read_csv(io.StringIO(text), sep=delim, engine="python", comment="#", header=None)
        frame.columns = [f"Column {i+1}" for i in range(frame.shape[1])]
    else:
        frame.columns = [str(c).strip() if str(c).strip() else f"Column {i+1}" for i,c in enumerate(frame.columns)]
    # Convert columns that are overwhelmingly numeric while preserving categorical columns.
    for c in frame.columns:
        converted = pd.to_numeric(frame[c], errors="coerce")
        if converted.notna().sum() >= max(2, int(0.8 * frame[c].notna().sum())):
            frame[c] = converted
    frame = frame.dropna(how="all").reset_index(drop=True)
    # Exported Renishaw Raman TXT uses a commented '#Wave #Intensity' header;
    # never interpret the first numeric measurement as a header row.
    initial = next((line.strip().lower() for line in text.splitlines() if line.strip()), "")
    if initial.startswith("#wave") and "intensity" in initial and len(frame.columns) == 2:
        frame.columns = ["Raman shift (cm^-1)", "Intensity"]
    return TabularDataset(path.stem, path, frame, delim, enc)


def load_tabular_files(paths) -> list[TabularDataset]:
    return [load_tabular_file(p) for p in paths]
