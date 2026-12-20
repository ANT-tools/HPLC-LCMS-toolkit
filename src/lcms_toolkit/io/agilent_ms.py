from __future__ import annotations

"""Reader for legacy Agilent ChemStation LC-MS ``*.MS`` files.

The binary layout follows the publicly documented Agilent ChemStation .MS
structure: variable header, 18-byte scan header, 4-byte m/z-intensity pairs,
and 10-byte scan footer. m/z is encoded as unsigned-short / 20; intensity uses
a 14-bit mantissa with a 2-bit power-of-eight exponent.
"""

from pathlib import Path
import struct
import numpy as np

from lcms_toolkit.core.models import MassScan, MSChannel

_MAGIC = 0x01320000
_POWER8 = np.array([1, 8, 64, 512], dtype=np.uint32)


class AgilentMSFormatError(ValueError):
    pass


def _read_len_string(f, offset: int, gap: int = 1) -> str:
    f.seek(offset)
    raw = f.read(1)
    if not raw:
        return ""
    length = raw[0] * gap
    data = f.read(length)
    try:
        return data[::gap].decode("ascii", "ignore").strip()
    except Exception:
        return ""


def read_ms_file(path: str | Path, *, polarity: str, name: str | None = None) -> MSChannel:
    path = Path(path)
    with path.open("rb") as f:
        magic_raw = f.read(4)
        if len(magic_raw) != 4 or struct.unpack(">I", magic_raw)[0] != _MAGIC:
            raise AgilentMSFormatError(f"Unsupported/partial ChemStation MS file: {path}")

        file_type = _read_len_string(f, 0x4, 1)
        if file_type != "MSD Spectral File":
            raise AgilentMSFormatError(
                f"v0.1 supports LC ChemStation MSD Spectral File data; got {file_type!r}"
            )

        f.seek(0x116)
        num_scans_raw = f.read(4)
        if len(num_scans_raw) != 4:
            raise AgilentMSFormatError("Truncated MS header")
        num_scans = struct.unpack(">I", num_scans_raw)[0]

        # At 0x10A the header length is stored in 16-bit words.
        f.seek(0x10A)
        words_raw = f.read(2)
        if len(words_raw) != 2:
            raise AgilentMSFormatError("Missing MS data-start pointer")
        header_words = struct.unpack(">H", words_raw)[0]
        data_start = header_words * 2 - 2
        if data_start <= 0:
            raise AgilentMSFormatError("Invalid MS data-start pointer")
        f.seek(data_start)

        scans: list[MassScan] = []
        for i in range(num_scans):
            seg_len_raw = f.read(2)
            if len(seg_len_raw) != 2:
                raise AgilentMSFormatError(f"Unexpected EOF at scan {i + 1}/{num_scans}")
            _segment_words = struct.unpack(">H", seg_len_raw)[0]

            time_raw = f.read(4)
            if len(time_raw) != 4:
                raise AgilentMSFormatError("Truncated scan time")
            time_ms = struct.unpack(">I", time_raw)[0]

            if len(f.read(6)) != 6:
                raise AgilentMSFormatError("Truncated scan header")
            count_raw = f.read(2)
            if len(count_raw) != 2:
                raise AgilentMSFormatError("Truncated scan pair count")
            pair_count = struct.unpack(">H", count_raw)[0]
            if len(f.read(4)) != 4:
                raise AgilentMSFormatError("Truncated scan header")

            pair_bytes = f.read(pair_count * 4)
            if len(pair_bytes) != pair_count * 4:
                raise AgilentMSFormatError("Truncated m/z-intensity data")

            if pair_count:
                mz_enc = np.ndarray(pair_count, dtype=">u2", buffer=pair_bytes, offset=0, strides=(4,))
                int_enc = np.ndarray(pair_count, dtype=">u2", buffer=pair_bytes, offset=2, strides=(4,))
                mz = mz_enc.astype(np.float64) / 20.0
                heads = int_enc >> 14
                tails = int_enc & 0x3FFF
                intensity = (_POWER8[heads] * tails).astype(np.float64)
            else:
                mz = np.empty(0, dtype=float)
                intensity = np.empty(0, dtype=float)

            footer = f.read(10)
            if len(footer) != 10:
                raise AgilentMSFormatError("Truncated scan footer")
            tic = struct.unpack(">I", footer[-4:])[0]
            scans.append(MassScan(time_min=time_ms / 60000.0, mz=mz, intensity=intensity, tic=tic))

        metadata = {
            "file_type": file_type,
            "date": _read_len_string(f, 0xB2, 1),
            "method": _read_len_string(f, 0xE4, 1),
            "mz_range": _read_len_string(f, 0x140, 1),
        }

    return MSChannel(
        name=name or path.stem,
        polarity=polarity,
        scans=tuple(scans),
        source_path=path,
        metadata=metadata,
    )
