"""Inspect or manually prune unused immutable assets in incremental sessions.

Never run pruning while a session is being written. A dry-run is the default.
All `.hplcms` files in the assets directory's parent are inspected, including
.autosave checkpoints. No active session is modified.
"""
from __future__ import annotations

import json
from pathlib import Path
import zipfile


def _references(obj):
    if isinstance(obj,str) and obj.startswith("asset:"):
        yield obj[6:]
    elif isinstance(obj,dict):
        for value in obj.values():yield from _references(value)
    elif isinstance(obj,list):
        for value in obj:yield from _references(value)


def inspect_assets(path: str | Path, *, delete_unused: bool = False) -> dict:
    """Analyze v2 session assets; optionally delete only confirmed unreferenced files.

    Fail-closed if any `.hplcms` file in the containing folder cannot be read.
    This avoids deleting files still in use by an autosave or backup session.
    """
    session=Path(path).expanduser().resolve()
    if not session.is_file():raise FileNotFoundError(session)
    with zipfile.ZipFile(session) as z: state=json.loads(z.read("session.json"))
    if state.get("format_version")!=2:
        raise ValueError("Asset cleanup applies to incremental version-2 sessions only")
    asset_name=state.get("asset_directory")
    if not isinstance(asset_name,str) or Path(asset_name).name!=asset_name or not asset_name.endswith('.assets'):
        raise ValueError("Invalid asset-directory metadata")
    root=session.parent/asset_name
    if not root.is_dir():raise FileNotFoundError(root)
    references=set()
    consumers=[]
    for candidate in sorted(session.parent.glob('*.hplcms')):
        # If a sibling project is corrupted or partly written, never delete.
        with zipfile.ZipFile(candidate) as z:
            meta=json.loads(z.read("session.json"))
        if meta.get('format_version')==2 and meta.get('asset_directory')==asset_name:
            references.update(_references(meta))
            consumers.append(candidate.name)
    files=[p for p in root.iterdir() if p.is_file() and not p.name.startswith('.')]
    unused=[p for p in files if p.name not in references]
    reclaimable=sum(p.stat().st_size for p in unused)
    total=sum(p.stat().st_size for p in files)
    if delete_unused:
        for p in unused:p.unlink()
    return {'directory':str(root),'linked_sessions':consumers,'asset_count':len(files),
            'referenced_count':len(files)-len(unused),
            'total_bytes':total,'reclaimable_bytes':reclaimable,
            'removed_count':len(unused) if delete_unused else 0}
