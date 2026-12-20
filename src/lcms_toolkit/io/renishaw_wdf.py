"""Read single-spectrum Renishaw WiRE WDF1 files without mandatory dependencies.

This intentionally supports only the narrow, validated one-spectrum WDF1 subset.
For hyperspectral maps, line scans, other WDF versions or unusual metadata,
export to text through WiRE or use a dedicated Renishaw reader instead.
"""
from __future__ import annotations

from pathlib import Path
import struct
import numpy as np


def read_single_wdf(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    path = Path(path)
    contents = path.read_bytes()
    if len(contents) < 512 or contents[:4] != b"WDF1":
        raise ValueError(f"{path.name}: not a recognized Renishaw WDF1 file")
    header_size = struct.unpack_from("<Q", contents, 8)[0]
    points = struct.unpack_from("<I", contents, 60)[0]
    capacity = struct.unpack_from("<Q", contents, 64)[0]
    if header_size < 512 or header_size > len(contents) or points < 2 or points > 10_000_000:
        raise ValueError("WDF contains invalid header or point-count metadata")
    if capacity != 1:
        raise ValueError("This lightweight WDF importer supports single spectra only; export maps/series from Renishaw WiRE as TXT/CSV")
    blocks = {}
    pos = int(header_size)
    while pos < len(contents):
        if len(contents) - pos < 16:
            break  # Some WiRE files contain trailing padding or external metadata.
        name = contents[pos:pos + 4]
        size = struct.unpack_from("<Q", contents, pos + 8)[0]
        if size < 16 or pos + size > len(contents):
            raise ValueError(f"Invalid WDF block length at offset {pos}")
        if name in (b"DATA", b"XLST") and name not in blocks:
            blocks[name] = (pos, int(size))
        pos += int(size)
    if b"DATA" not in blocks or b"XLST" not in blocks:
        raise ValueError("WDF file does not contain the expected DATA and XLST blocks")
    data_pos, data_size = blocks[b"DATA"]
    x_pos, x_size = blocks[b"XLST"]
    # The DATA block has a 16-byte prefix; XLST includes two 32-bit axis descriptors.
    if data_size != 16 + 4 * points or x_size != 24 + 4 * points:
        raise ValueError("WDF is not a single, uncompressed 32-bit spectrum; please export it to TXT/CSV in WiRE")
    x = np.frombuffer(contents, dtype="<f4", count=points, offset=x_pos + 24).astype(float)
    y = np.frombuffer(contents, dtype="<f4", count=points, offset=data_pos + 16).astype(float)
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)) or np.unique(x).size < 2:
        raise ValueError("WDF spectrum contains invalid X/Y coordinates")
    return x, y
