from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable
import uuid
import numpy as np


@dataclass(frozen=True)
class MassScan:
    """One immutable mass spectrum acquired at a single scan time."""

    time_min: float
    mz: np.ndarray
    intensity: np.ndarray
    tic: int | None = None

    def __post_init__(self) -> None:
        mz = np.asarray(self.mz, dtype=float)
        intensity = np.asarray(self.intensity, dtype=float)
        if mz.ndim != 1 or intensity.ndim != 1 or mz.size != intensity.size:
            raise ValueError("m/z and intensity must be 1-D arrays of equal length")
        if not np.all(np.isfinite(mz)) or not np.all(np.isfinite(intensity)):
            raise ValueError("MS spectra must have finite m/z and intensity values")
        # Native scan decoders normally return ordered m/z pairs, but this
        # contract was not enforced and the indexed OligoHunter search relies
        # on increasing m/z. Sort ONCE on construction, never in each search.
        if mz.size > 1 and np.any(mz[1:] < mz[:-1]):
            order = np.argsort(mz, kind="stable")
            mz, intensity = mz[order], intensity[order]
        mz.setflags(write=False)
        intensity.setflags(write=False)
        object.__setattr__(self, "mz", mz)
        object.__setattr__(self, "intensity", intensity)


@dataclass(frozen=True)
class MSChannel:
    """One MS signal/polarity from an injection."""

    name: str
    polarity: str
    scans: tuple[MassScan, ...]
    source_path: Path
    metadata: dict[str, str] = field(default_factory=dict)

    @property
    def scan_count(self) -> int:
        return len(self.scans)

    @property
    def time_range(self) -> tuple[float, float] | None:
        if not self.scans:
            return None
        return self.scans[0].time_min, self.scans[-1].time_min


@dataclass
class Injection:
    """A single Agilent .D injection and its detector channels."""

    name: str
    sample_name: str
    path: Path
    method: str = ""
    vial: str = ""
    channels: dict[str, MSChannel] = field(default_factory=dict)
    chromatograms: dict[str, "ChromatogramDataset"] = field(default_factory=dict)
    metadata: dict[str, str] = field(default_factory=dict)
    chromatography_available: bool = False
    chromatography_loaded: bool = False

    def get_channel(self, polarity: str) -> MSChannel:
        key = polarity.lower().strip()
        if key in {"+", "positive", "pos"}:
            key = "positive"
        elif key in {"-", "negative", "neg"}:
            key = "negative"
        if key not in self.channels:
            raise KeyError(f"No {key} MS channel in {self.name}")
        return self.channels[key]


@dataclass
class Sequence:
    name: str
    source: Path
    injections: list[Injection]
    temporary_root: Path | None = None

    def samples(self) -> Iterable[str]:
        return (inj.sample_name for inj in self.injections)


@dataclass(frozen=True)
class ChromatogramDataset:
    """One detector data set sampled over retention time.

    ``data`` has shape (n_times, n_channels). Single-wavelength detector files
    therefore have one column, while a DAD/PDA spectrum may expose many
    wavelength columns. ``channel_labels`` stores the corresponding wavelength
    or detector labels.
    """

    name: str
    detector: str
    time_min: np.ndarray
    channel_labels: tuple[str, ...]
    data: np.ndarray
    unit: str
    source_path: Path
    metadata: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        t = np.asarray(self.time_min, dtype=float)
        d = np.asarray(self.data, dtype=float)
        if t.ndim != 1:
            raise ValueError("Chromatogram time axis must be 1-D")
        if d.ndim == 1:
            d = d[:, None]
        if d.ndim != 2 or d.shape[0] != t.size:
            raise ValueError("Chromatogram data must be (time, channel)")
        if len(self.channel_labels) != d.shape[1]:
            raise ValueError("channel_labels length must match chromatogram columns")
        t.setflags(write=False)
        d.setflags(write=False)
        object.__setattr__(self, "time_min", t)
        object.__setattr__(self, "data", d)

    @property
    def channel_count(self) -> int:
        return self.data.shape[1]

    @property
    def time_range(self) -> tuple[float, float] | None:
        if self.time_min.size == 0:
            return None
        return float(self.time_min[0]), float(self.time_min[-1])

    def trace(self, index: int = 0) -> "ChromatogramTrace":
        if index < 0 or index >= self.channel_count:
            raise IndexError(index)
        return ChromatogramTrace(
            name=self.name if self.channel_count == 1 else f"{self.name} — {self.channel_labels[index]}",
            time_min=self.time_min,
            signal=self.data[:, index],
            detector=self.detector,
            unit=self.unit,
            channel_label=self.channel_labels[index],
            source_path=self.source_path,
            metadata=dict(self.metadata),
        )


@dataclass(frozen=True)
class ChromatogramTrace:
    """A single displayable HPLC/LC detector trace."""

    name: str
    time_min: np.ndarray
    signal: np.ndarray
    detector: str
    unit: str
    channel_label: str = ""
    source_path: Path | None = None
    metadata: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        t = np.asarray(self.time_min, dtype=float)
        y = np.asarray(self.signal, dtype=float)
        if t.ndim != 1 or y.ndim != 1 or t.size != y.size:
            raise ValueError("Chromatogram time and signal must be equal-length 1-D arrays")
        t.setflags(write=False)
        y.setflags(write=False)
        object.__setattr__(self, "time_min", t)
        object.__setattr__(self, "signal", y)


@dataclass
class DefinedPeak:
    """A user-defined peak selection, separate from its eventual annotation."""

    mz: float
    intensity: float
    source_key: str = ""
    selected: bool = True
    visible: bool = True
    peak_id: str = field(default_factory=lambda: uuid.uuid4().hex)


@dataclass
class PeakAnnotation:
    """Persistent scientific annotation associated with one MS peak."""

    mz: float
    intensity: float
    label: str = ""
    assignment: str = ""
    notes: str = ""
    color: str = "#D62728"
    source_key: str = ""
    visible: bool = True
    label_visible: bool = True
    label_x: float | None = None
    label_y: float | None = None
    marker: str = "line"
    annotation_id: str = field(default_factory=lambda: uuid.uuid4().hex)


@dataclass
class DefinedChromatogramPeak:
    """A user-defined chromatographic peak on one detector trace."""

    rt_min: float
    signal: float
    source_key: str = ""
    channel_label: str = ""
    selected: bool = True
    visible: bool = True
    peak_id: str = field(default_factory=lambda: uuid.uuid4().hex)


@dataclass
class ChromatogramAnnotation:
    """Persistent annotation associated with a chromatographic peak."""

    rt_min: float
    signal: float
    label: str = ""
    assignment: str = ""
    notes: str = ""
    color: str = "#D62728"
    source_key: str = ""
    channel_label: str = ""
    visible: bool = True
    label_visible: bool = True
    label_x: float | None = None
    label_y: float | None = None
    marker: str = "line"
    annotation_id: str = field(default_factory=lambda: uuid.uuid4().hex)


@dataclass
class OverlayTrace:
    """A display trace captured from an MS spectrum or chromatogram."""

    name: str
    kind: str  # 'MS' or 'HPLC'
    x: np.ndarray
    y: np.ndarray
    xlabel: str
    ylabel: str
    color: str = "#4C78A8"
    visible: bool = True
    line_width: float = 1.2
    line_style: str = "Solid"
    opacity: float = 1.0
    vertical_offset: float = 0.0
    metadata: dict[str, str] = field(default_factory=dict)
    trace_id: str = field(default_factory=lambda: uuid.uuid4().hex)

    def __post_init__(self) -> None:
        x = np.asarray(self.x, dtype=float)
        y = np.asarray(self.y, dtype=float)
        if x.ndim != 1 or y.ndim != 1 or x.size != y.size:
            raise ValueError("Overlay trace x/y must be equal-length 1-D arrays")
        self.x = x
        self.y = y
