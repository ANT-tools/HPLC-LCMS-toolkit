"""Versioned, pickle-free, atomic HPLC/LC-MS analysis session archives.

.hplcms is a ZIP with a JSON manifest and NumPy .npy numeric arrays.
Linked sessions retain original source paths but also snapshot *loaded* data;
portable sessions optionally embed original instrument files.  Neither mode
pretends to preserve unparsed/lazy detector channels when source is missing.
"""
from __future__ import annotations

from dataclasses import dataclass, fields
from datetime import datetime, timezone
from io import BytesIO, StringIO
import json
import hashlib
import zlib
import weakref
import threading
import os
from pathlib import Path
import tempfile
import zipfile

import numpy as np
import pandas as pd

from lcms_toolkit.core.models import (Sequence, Injection, MSChannel, MassScan,
    ChromatogramDataset, OverlayTrace, DefinedPeak, PeakAnnotation,
    DefinedChromatogramPeak, ChromatogramAnnotation)
from lcms_toolkit.processing.general_plot import GeneralTrace
from lcms_toolkit.io.tabular import TabularDataset
from lcms_toolkit.plotting.settings import PlotSettings
from lcms_toolkit.chemistry.formula import MoleculeDefinition
from lcms_toolkit.analysis.oligohunter import OligoHunterResult, OligomerHit

VERSION = 1  # Embedded format, retained for backward compatibility
INCREMENTAL_VERSION = 2
EXTENSION = ".hplcms"
ARRAY_FIELDS = {"x", "y", "x_error_low", "x_error_high", "y_error_low", "y_error_high"}


def _plain(obj):
    """Reject arbitrary Python objects; the archive contains only JSON values."""
    if obj is None or isinstance(obj, (str, bool, int, float)):
        return obj
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, (tuple, list)):
        return [_plain(v) for v in obj]
    if isinstance(obj, dict):
        return {str(k):_plain(v) for k,v in obj.items()}
    raise TypeError(f"Session metadata cannot serialize {type(obj).__name__}")


def _fields_without(obj, excluded: set[str]) -> dict:
    return {f.name: _plain(getattr(obj,f.name)) for f in fields(obj) if f.name not in excluded}


class _ArchiveWriter:
    def __init__(self, zip_file):
        self.z = zip_file
        self.index = 0

    def array(self, value):
        if value is None:return None
        array=np.asarray(value)
        if array.dtype.kind not in "bui f".replace(" ", ""):
            raise TypeError("Only numeric arrays may be stored in a session")
        name=f"arrays/{self.index:07d}.npy";self.index+=1
        stream=BytesIO();np.save(stream,array,allow_pickle=False)
        self.z.writestr(name,stream.getvalue())
        return name


class _ArchiveReader:
    def __init__(self, z):self.z=z
    def array(self, name):
        if name is None:return None
        if not isinstance(name,str) or not name.startswith("arrays/") or not name.endswith(".npy") or ".." in Path(name).parts:
            raise ValueError("Invalid numeric array reference")
        return np.load(BytesIO(self.z.read(name)),allow_pickle=False)



# MSChannel and MassScan are frozen models with read-only signal arrays. Cache
# their *immutable content-addressed asset references*, not packed NumPy data.
# This avoids concatenating every scan on each small metadata-only autosave.
_CHANNEL_CACHE_LOCK = threading.Lock()
_CHANNEL_ASSET_CACHE = {}  # id(channel): (weakref, asset folder, mz ref, intensity ref)


def _channel_asset_refs(channel, root):
    with _CHANNEL_CACHE_LOCK:
        saved = _CHANNEL_ASSET_CACHE.get(id(channel))
        if saved and saved[0]() is channel and saved[1] == str(root):
            return saved[2], saved[3]
    return None


def _remember_channel_assets(channel, root, mz_ref, intensity_ref):
    key = id(channel)
    def clear(ref):
        with _CHANNEL_CACHE_LOCK:
            value = _CHANNEL_ASSET_CACHE.get(key)
            if value is not None and value[0] is ref:
                _CHANNEL_ASSET_CACHE.pop(key, None)
    with _CHANNEL_CACHE_LOCK:
        _CHANNEL_ASSET_CACHE[key] = (weakref.ref(channel, clear), str(root), mz_ref, intensity_ref)



class _IncrementalAssetWriter:
    """Content-addressed, lossless assets shared by normal saves and autosaves.

    A v2 .hplcms is a small JSON manifest. Data arrays and CSV tables are
    written once as immutable compressed assets alongside the session. Each
    subsequent save only hashes data and updates the manifest; no existing
    assets are recompressed. Hashing/copying must run outside the Qt GUI thread.
    """
    def __init__(self, asset_root: Path):
        self.root = Path(asset_root)
        self.root.mkdir(parents=True, exist_ok=True)

    def _store(self, data: bytes, ext: str) -> str:
        digest = hashlib.sha256(data).hexdigest()
        name = f"{digest}{ext}.z"
        final = self.root / name
        if not final.exists():
            fd, tmp = tempfile.mkstemp(prefix=".asset-", suffix=".tmp", dir=self.root)
            try:
                with os.fdopen(fd, "wb") as stream:
                    stream.write(zlib.compress(data, level=1))
                    stream.flush()
                    os.fsync(stream.fileno())
                os.replace(tmp, final)
            finally:
                if Path(tmp).exists(): Path(tmp).unlink()
        return f"asset:{name}"

    def array(self, value):
        if value is None:return None
        array=np.asarray(value)
        if array.dtype.kind not in "buif":
            raise TypeError("Only numeric arrays may be stored in a session")
        stream=BytesIO();np.save(stream,array,allow_pickle=False)
        return self._store(stream.getvalue(), ".npy")

    def table(self, text: str, _name: str) -> str:
        return self._store(text.encode("utf-8"), ".csv")

    def channel_scans(self, channel):
        existing = _channel_asset_refs(channel, self.root)
        if existing is not None:
            if all((self.root / ref[6:]).is_file() for ref in existing):
                return existing
        mz = self.array(np.concatenate([scan.mz for scan in channel.scans])
                        if channel.scans else np.array([], dtype=float))
        intensity = self.array(np.concatenate([scan.intensity for scan in channel.scans])
                               if channel.scans else np.array([], dtype=float))
        _remember_channel_assets(channel, self.root, mz, intensity)
        return mz, intensity


class _IncrementalAssetReader:
    def __init__(self, asset_root: Path):
        self.root=Path(asset_root)

    def _load(self, ref: str, ext: str) -> bytes:
        if not isinstance(ref, str) or not ref.startswith("asset:"):
            raise ValueError("Invalid incremental session asset reference")
        name=ref[6:]
        # Strictly validate the digest-based name to reject traversals and
        # arbitrary file reads from a supplied project manifest.
        import re
        if not re.fullmatch(r"[0-9a-f]{64}"+re.escape(ext)+r"\.z", name):
            raise ValueError("Invalid incremental session asset filename")
        path=self.root/name
        if not path.is_file():
            raise FileNotFoundError(f"Missing linked session asset {name}. Keep the session's .assets folder alongside the .hplcms file; or use Save portable session.")
        raw=zlib.decompress(path.read_bytes())
        if hashlib.sha256(raw).hexdigest()!=name[:64]:
            raise ValueError(f"Session asset checksum mismatch: {name}")
        return raw

    def array(self, ref):
        if ref is None:return None
        return np.load(BytesIO(self._load(ref, ".npy")),allow_pickle=False)

    def table(self, ref):
        return self._load(ref, ".csv").decode("utf-8")


def _molecule(obj):
    if obj is None:return None
    return {"name":obj.name,"formula":obj.formula,"exact_mass":float(obj.exact_mass),
            "average_mass":obj.average_mass,"source":obj.source,"metadata":dict(obj.metadata)}


def _restore_molecule(obj):
    return MoleculeDefinition(**obj) if obj else None


def _original_sources(datasets,sequence):
    paths=[]
    if sequence:
        paths.append(sequence.source)
        paths.extend(i.path for i in sequence.injections)
    paths.extend(d.source_path for d in datasets)
    result=[]
    for p in paths:
        try:p=Path(p).expanduser().resolve()
        except Exception:continue
        if not p.exists() or any(p==v or v in p.parents for v in result):continue
        result=[v for v in result if p not in v.parents]
        result.append(p)
    return result


def _embed_originals(z, datasets, sequence):
    mapping={};errors=[]
    for i,p in enumerate(_original_sources(datasets,sequence)):
        prefix=f"originals/{i:04d}"
        try:
            if p.is_file():
                arc=f"{prefix}/{p.name}";z.write(p,arc);mapping[str(p)]=arc
            elif p.is_dir():
                mapping[str(p)]=f"{prefix}/{p.name}"
                for fn in p.rglob("*"):
                    if fn.is_symlink():continue
                    if fn.is_file():z.write(fn, f"{prefix}/{p.name}/"+fn.relative_to(p).as_posix())
        except (OSError,PermissionError) as exc:
            errors.append(f"Could not package {p}: {exc}")
    return mapping,errors


def save_project(path, *, general_traces=(), general_datasets=(), sequence=None,
                 overlay_traces=(), annotations=(), chrom_annotations=(), defined_peaks=(),
                 chrom_defined_peaks=(), plot_settings=None, ui_state=None,
                 results_df=None, molecule=None, chemdraw_molecule=None, oligo_result=None,
                 include_originals=False, storage="embedded", asset_root=None):
    """Write a complete, reloadable analysis snapshot atomically.

    If include_originals=True, include source files/folders where accessible;
    the entire loaded numerical state is saved regardless of this setting.
    """
    path=Path(path).expanduser().resolve()
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.suffix.lower()!=EXTENSION:
        path=path.with_suffix(EXTENSION)
    if storage not in {"embedded", "incremental"}:
        raise ValueError(f"Unsupported session storage mode: {storage}")
    if storage == "incremental" and include_originals:
        raise ValueError("Portable original data must use embedded session storage")
    assets = (Path(asset_root).expanduser().resolve() if asset_root is not None
              else path.with_suffix(".assets")) if storage == "incremental" else None
    if assets is not None and assets.parent != path.parent:
        raise ValueError("Linked assets must be in the same folder as the session")
    tmp_fd,tmp_name=tempfile.mkstemp(prefix=f".{path.stem}.",suffix=".tmp",dir=path.parent)
    os.close(tmp_fd)
    try:
        with zipfile.ZipFile(tmp_name,"w",compression=zipfile.ZIP_DEFLATED,
                             compresslevel=1 if assets else 5,allowZip64=True) as z:
            w=_IncrementalAssetWriter(assets) if assets is not None else _ArchiveWriter(z)
            state={"format":"HPLC-LCMS-Toolkit session",
                   "format_version":INCREMENTAL_VERSION if assets else VERSION,
                   "asset_directory":assets.name if assets is not None else None,
                   "application_version":"6.1.7", "created_utc":datetime.now(timezone.utc).isoformat(),
                   "source_mode":"incremental-linked" if assets else ("portable" if include_originals else "linked"),
                   "plot_settings":(plot_settings or PlotSettings()).to_dict(),
                   "ui_state":_plain(ui_state or {}),
                   "molecule":_molecule(molecule),"chemdraw_molecule":_molecule(chemdraw_molecule),
                   "oligo_result":None if oligo_result is None else {
                       **_fields_without(oligo_result,{"hits"}),
                       "hits":[_fields_without(h,set()) for h in oligo_result.hits]},
                   "general_traces":[],"general_datasets":[],"overlay_traces":[],
                   "annotations":[_fields_without(a,set()) for a in annotations],
                   "chrom_annotations":[_fields_without(a,set()) for a in chrom_annotations],
                   "defined_peaks":[_fields_without(a,set()) for a in defined_peaks],
                   "chrom_defined_peaks":[_fields_without(a,set()) for a in chrom_defined_peaks]}
            for tr in general_traces:
                entry=_fields_without(tr,ARRAY_FIELDS)
                for attr in ARRAY_FIELDS:entry[attr]=w.array(getattr(tr,attr))
                state["general_traces"].append(entry)
            for i,ds in enumerate(general_datasets):
                name=f"tables/{i:05d}.csv"
                if assets is not None:name=w.table(ds.frame.to_csv(index=False),name)
                else:z.writestr(name,ds.frame.to_csv(index=False))
                state["general_datasets"].append(dict(name=ds.name,source_path=str(ds.source_path),
                        encoding=ds.encoding,delimiter=ds.delimiter,table=name))
            for tr in overlay_traces:
                entry=_fields_without(tr,{"x","y"})
                entry.update(x=w.array(tr.x),y=w.array(tr.y))
                state["overlay_traces"].append(entry)
            if results_df is not None and not results_df.empty:
                name="tables/results.csv"
                if assets is not None:name=w.table(results_df.to_csv(index=False),name)
                else:z.writestr(name,results_df.to_csv(index=False))
                state["results_table"]=name
            if sequence is not None:
                sd=dict(name=sequence.name,source=str(sequence.source),injections=[])
                for inj in sequence.injections:
                    ij=_fields_without(inj,{"channels","chromatograms"})
                    ij["channels"]={}
                    for key,ch in inj.channels.items():
                        # Pack variable-length scans into two numeric buffers,
                        # rather than writing tens of thousands of tiny .npy
                        # ZIP members for long LC-MS acquisitions.
                        cd=_fields_without(ch,{"scans"})
                        lengths=[len(scan.mz) for scan in ch.scans]
                        cd["scan_lengths"]=lengths
                        cd["scan_times"]=[float(scan.time_min) for scan in ch.scans]
                        cd["scan_tics"]=[None if scan.tic is None else int(scan.tic) for scan in ch.scans]
                        if assets is not None:
                            cd["scan_mz"], cd["scan_intensity"] = w.channel_scans(ch)
                        else:
                            cd["scan_mz"]=w.array(np.concatenate([sc.mz for sc in ch.scans]) if ch.scans else np.array([],dtype=float))
                            cd["scan_intensity"]=w.array(np.concatenate([sc.intensity for sc in ch.scans]) if ch.scans else np.array([],dtype=float))
                        ij["channels"][key]=cd
                    ij["chromatograms"]={}
                    for key,d in inj.chromatograms.items():
                        dd=_fields_without(d,{"time_min","data"})
                        dd["time_min"]=w.array(d.time_min);dd["data"]=w.array(d.data)
                        ij["chromatograms"][key]=dd
                    sd["injections"].append(ij)
                state["sequence"]=sd
            else:state["sequence"]=None
            if include_originals:
                srcmap,warnings=_embed_originals(z,general_datasets,sequence)
                state["embedded_originals"]=srcmap;state["originals_warnings"]=warnings
            z.writestr("session.json",json.dumps(state,ensure_ascii=False,indent=2,allow_nan=False))
        os.replace(tmp_name,path)
    finally:
        if Path(tmp_name).exists():Path(tmp_name).unlink()
    return path


@dataclass
class LoadedProject:
    plot_settings: PlotSettings
    general_traces: list[GeneralTrace]
    general_datasets: list[TabularDataset]
    sequence: Sequence | None
    overlay_traces: list[OverlayTrace]
    annotations: list[PeakAnnotation]
    chrom_annotations: list[ChromatogramAnnotation]
    defined_peaks: list[DefinedPeak]
    chrom_defined_peaks: list[DefinedChromatogramPeak]
    results_df: pd.DataFrame
    oligo_result: OligoHunterResult | None
    molecule: MoleculeDefinition | None
    chemdraw_molecule: MoleculeDefinition | None
    ui_state: dict
    warnings: list[str]
    extraction_directory: tempfile.TemporaryDirectory | None = None
    storage_mode: str = "embedded"

    def cleanup(self):
        if self.extraction_directory:
            self.extraction_directory.cleanup();self.extraction_directory=None


def load_project(path) -> LoadedProject:
    """Load only safe JSON / CSV / .npy. Never unpickle arbitrary code."""
    path=Path(path).expanduser().resolve()
    temporary=None
    try:
        with zipfile.ZipFile(path,"r") as z:
            st=json.loads(z.read("session.json"))
            if st.get("format")!="HPLC-LCMS-Toolkit session" or st.get("format_version") not in {VERSION,INCREMENTAL_VERSION}:
                raise ValueError("Incompatible or invalid HPLC-LCMS session format")
            if st.get("format_version")==INCREMENTAL_VERSION:
                directory=st.get("asset_directory")
                if not isinstance(directory,str) or not directory.endswith(".assets") or Path(directory).name!=directory:
                    raise ValueError("Invalid incremental session asset directory")
                assets_reader=_IncrementalAssetReader(path.parent/directory)
            else:
                assets_reader=None
            warnings=list(st.get("originals_warnings",[]))
            embedded=st.get("embedded_originals",{})
            replacements={}
            if embedded:
                temporary=tempfile.TemporaryDirectory(prefix="hplcms_session_")
                base=Path(temporary.name)
                # Archive entries are generated by our writer; validate all to
                # block path traversal in externally supplied session files.
                for item in z.infolist():
                    if item.filename.startswith("originals/"):
                        rel=Path(item.filename)
                        if rel.is_absolute() or any(p in {"..",""} for p in rel.parts):
                            raise ValueError("Unsafe embedded original file path")
                        dest=(base/rel).resolve()
                        if not dest.is_relative_to(base.resolve()):raise ValueError("Unsafe embedded original path")
                        if not item.is_dir():
                            dest.parent.mkdir(parents=True,exist_ok=True)
                            with z.open(item) as src,open(dest,"wb") as out:
                                import shutil
                                shutil.copyfileobj(src,out)
                replacements={k: str(base/v) for k,v in embedded.items()}
            def source(v):
                raw=str(v)
                if raw in replacements:return Path(replacements[raw])
                # If the original belonged to an embedded .D directory,
                # remap a nested detector file to its copied parent.
                for old,new in replacements.items():
                    if raw.startswith(old+os.sep):return Path(new)/Path(raw).relative_to(old)
                return Path(raw)
            r=assets_reader or _ArchiveReader(z)
            def read_table(ref):
                return r.table(ref) if assets_reader is not None else z.read(ref).decode("utf-8")
            traces=[]
            for item in st.get("general_traces",[]):
                fields_=dict(item)
                for k in ARRAY_FIELDS:fields_[k]=r.array(fields_.get(k))
                traces.append(GeneralTrace(**fields_))
            datasets=[]
            for item in st.get("general_datasets",[]):
                datasets.append(TabularDataset(name=item["name"],source_path=source(item["source_path"]),
                    frame=pd.read_csv(StringIO(read_table(item["table"]))),
                    delimiter=item["delimiter"],encoding=item["encoding"]))
            # Keep trace/table source identity aligned even when a project made
            # on Linux is opened on Windows or portable originals are relocated.
            for original,dataset in zip(st.get("general_datasets",[]),datasets):
                for tr in traces:
                    if tr.source == original["source_path"]:
                        tr.source = str(dataset.source_path)
            overlays=[]
            for item in st.get("overlay_traces",[]):
                v=dict(item);v["x"]=r.array(v["x"]);v["y"]=r.array(v["y"])
                overlays.append(OverlayTrace(**v))
            sequence=None
            if st.get("sequence") is not None:
                sd=st["sequence"]
                injections=[]
                for ij in sd["injections"]:
                    channels={}
                    for key,cd in ij.get("channels",{}).items():
                        if "scan_lengths" in cd:
                            lengths=[int(n) for n in cd["scan_lengths"]]
                            mz_all=r.array(cd["scan_mz"]);intensity_all=r.array(cd["scan_intensity"])
                            if any(n<0 for n in lengths) or sum(lengths)!=len(mz_all) or len(intensity_all)!=len(mz_all):
                                raise ValueError("Corrupted packed MS channel lengths")
                            offsets=np.cumsum([0]+lengths)
                            scans=tuple(MassScan(time_min=t,tic=tic,
                                mz=mz_all[offsets[i]:offsets[i+1]],intensity=intensity_all[offsets[i]:offsets[i+1]])
                                for i,(t,tic) in enumerate(zip(cd["scan_times"],cd["scan_tics"])))
                            if len(scans)!=len(lengths):raise ValueError("Corrupted MS scan metadata")
                        else:
                            # Read support for early format-v1 sessions written
                            # before scan packing was introduced.
                            scans=tuple(MassScan(time_min=sc["time_min"],tic=sc.get("tic"),
                                                  mz=r.array(sc["mz"]),intensity=r.array(sc["intensity"])) for sc in cd["scans"])
                        channels[key]=MSChannel(name=cd["name"],polarity=cd["polarity"],scans=scans,
                            source_path=source(cd["source_path"]),metadata=cd.get("metadata",{}))
                        if assets_reader is not None and "scan_lengths" in cd:
                            _remember_channel_assets(channels[key],assets_reader.root,
                                cd["scan_mz"],cd["scan_intensity"])
                    chromatograms={}
                    for key,dd in ij.get("chromatograms",{}).items():
                        chromatograms[key]=ChromatogramDataset(name=dd["name"],detector=dd["detector"],
                            time_min=r.array(dd["time_min"]),channel_labels=tuple(dd["channel_labels"]),data=r.array(dd["data"]),
                            unit=dd["unit"],source_path=source(dd["source_path"]),metadata=dd.get("metadata",{}))
                    inj=Injection(name=ij["name"],sample_name=ij["sample_name"],path=source(ij["path"]),
                          method=ij.get("method",""),vial=ij.get("vial",""),channels=channels,chromatograms=chromatograms,
                          metadata=ij.get("metadata",{}),chromatography_available=ij.get("chromatography_available",False),
                          chromatography_loaded=ij.get("chromatography_loaded",False))
                    if inj.chromatography_available and not inj.chromatography_loaded and not inj.path.exists():
                        inj.chromatography_available=False
                        warnings.append(f"Lazy chromatography unavailable: original {ij['path']} cannot be found")
                    injections.append(inj)
                sequence=Sequence(name=sd["name"],source=source(sd["source"]),injections=injections)
            results=pd.DataFrame()
            if st.get("results_table"):
                results=pd.read_csv(StringIO(read_table(st["results_table"])))
            return LoadedProject(plot_settings=PlotSettings.from_dict(st["plot_settings"]),
                 general_traces=traces,general_datasets=datasets,sequence=sequence,overlay_traces=overlays,
                 annotations=[PeakAnnotation(**v) for v in st.get("annotations",[])],
                 chrom_annotations=[ChromatogramAnnotation(**v) for v in st.get("chrom_annotations",[])],
                 defined_peaks=[DefinedPeak(**v) for v in st.get("defined_peaks",[])],
                 chrom_defined_peaks=[DefinedChromatogramPeak(**v) for v in st.get("chrom_defined_peaks",[])],
                 results_df=results,oligo_result=(OligoHunterResult(**{
                     **{k:v for k,v in st["oligo_result"].items() if k!="hits"},
                     "hits":[OligomerHit(**v) for v in st["oligo_result"]["hits"]]})
                     if st.get("oligo_result") else None),molecule=_restore_molecule(st.get("molecule")),
                 chemdraw_molecule=_restore_molecule(st.get("chemdraw_molecule")),
                 ui_state=st.get("ui_state",{}),warnings=warnings,extraction_directory=temporary,
                 storage_mode="incremental" if assets_reader is not None else "embedded")
    except BaseException:
        if temporary:temporary.cleanup()
        raise
