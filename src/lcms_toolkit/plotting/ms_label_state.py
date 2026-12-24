"""Persistent per-spectrum visibility choices for automatically generated m/z labels.

Automatic labels are identified by the measured peak m/z rounded to the
instrument-export scale. Hide/show settings do not modify raw spectra.
"""
from __future__ import annotations

import math


def mz_token(mz: float) -> str:
    value = float(mz)
    if not math.isfinite(value):
        raise ValueError("Peak m/z must be finite")
    return f"{value:.4f}"


def is_hidden(settings: dict[str, set[str]], source: str, mz: float) -> bool:
    return mz_token(mz) in settings.get(str(source), set())


def set_hidden(settings: dict[str, set[str]], source: str, mz: float, hide: bool) -> None:
    key = str(source)
    values = settings.setdefault(key, set())
    token = mz_token(mz)
    if hide:
        values.add(token)
    else:
        values.discard(token)
    if not values:
        settings.pop(key, None)


def as_json(settings: dict[str, set[str]]) -> dict[str, list[str]]:
    return {str(source): sorted(values) for source, values in settings.items() if values}


def from_json(value: object) -> dict[str, set[str]]:
    if not isinstance(value, dict):
        return {}
    output = {}
    for key, tokens in value.items():
        if not isinstance(key, str) or not isinstance(tokens, list):
            continue
        converted = set()
        for token in tokens:
            try:
                converted.add(mz_token(float(token)))
            except (ValueError, TypeError, OverflowError):
                continue
        if converted:
            output[key] = converted
    return output
