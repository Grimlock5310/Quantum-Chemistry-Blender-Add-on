"""Content-addressed cache for derived artifacts.

A cache entry is keyed by the **content signatures of its inputs** plus a hash
of the settings that produced it.  Regenerating a cube, editing a source file
or changing an isovalue therefore invalidates exactly the entries that depend
on it, and nothing else.

Nothing is ever written outside the configured cache directory, and source
calculation folders are never touched.
"""

from __future__ import annotations

import json
import hashlib
import os
import shutil
import time
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from . import paths as qpaths

CACHE_VERSION = 2
INDEX_NAME = "cache_index.json"


def stable_hash(obj: Any) -> str:
    """Deterministic short hash of any JSON-serialisable settings object."""
    payload = json.dumps(_canonical(obj), sort_keys=True, separators=(",", ":"),
                         ensure_ascii=True)
    return hashlib.blake2b(payload.encode("utf-8"), digest_size=10).hexdigest()


def _canonical(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _canonical(v) for k, v in sorted(obj.items())}
    if isinstance(obj, (list, tuple)):
        return [_canonical(v) for v in obj]
    if isinstance(obj, float):
        # Avoid 0.1 vs 0.10000000000000001 producing different keys.
        return round(obj, 10)
    if isinstance(obj, (str, int, bool)) or obj is None:
        return obj
    return str(obj)


class CacheEntry:
    def __init__(self, key: str, path: str, kind: str,
                 sources: Dict[str, Optional[str]],
                 settings_hash: str, meta: Optional[Dict[str, Any]] = None):
        self.key = key
        self.path = path
        self.kind = kind
        self.sources = sources          # source path -> content signature
        self.settings_hash = settings_hash
        self.meta: Dict[str, Any] = meta or {}
        self.created = time.time()

    def exists(self) -> bool:
        return os.path.isfile(qpaths.extended(self.path))

    def size(self) -> int:
        try:
            return os.path.getsize(qpaths.extended(self.path))
        except OSError:
            return 0

    def is_stale(self) -> Tuple[bool, str]:
        """Re-check every source signature."""
        if not self.exists():
            return True, "cached file is missing"
        for src, sig in self.sources.items():
            if sig is None:
                continue
            if not os.path.exists(qpaths.extended(src)):
                return True, "source no longer exists: %s" % os.path.basename(src)
            now = qpaths.file_signature(src)
            if now != sig:
                return True, "source changed: %s" % os.path.basename(src)
        return False, ""

    def as_dict(self) -> Dict[str, Any]:
        return {"key": self.key, "path": self.path, "kind": self.kind,
                "sources": self.sources, "settings_hash": self.settings_hash,
                "meta": self.meta, "created": self.created,
                "size": self.size()}

    @staticmethod
    def from_dict(d: Dict[str, Any]) -> "CacheEntry":
        e = CacheEntry(d["key"], d["path"], d.get("kind", ""),
                       d.get("sources", {}), d.get("settings_hash", ""),
                       d.get("meta", {}))
        e.created = d.get("created", time.time())
        return e


class Cache:
    """A directory of derived files plus a JSON index."""

    def __init__(self, directory: str):
        self.directory = qpaths.ensure_directory(directory)
        self.index_path = os.path.join(self.directory, INDEX_NAME)
        self.entries: Dict[str, CacheEntry] = {}
        self.version = CACHE_VERSION
        self.load()

    # -- persistence ------------------------------------------------------
    def load(self) -> None:
        self.entries = {}
        if not os.path.isfile(qpaths.extended(self.index_path)):
            return
        try:
            with open(qpaths.extended(self.index_path), "r",
                      encoding="utf-8") as fh:
                data = json.load(fh)
        except (OSError, ValueError):
            return
        if data.get("cache_version") != CACHE_VERSION:
            # A format change invalidates everything; files are left on disk so
            # nothing is destroyed without the user asking.
            return
        for d in data.get("entries", []):
            try:
                e = CacheEntry.from_dict(d)
                self.entries[e.key] = e
            except (KeyError, TypeError):
                continue

    def save(self) -> None:
        payload = {
            "cache_version": CACHE_VERSION,
            "updated": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "entries": [e.as_dict() for e in self.entries.values()],
        }
        tmp = self.index_path + ".tmp"
        try:
            with open(qpaths.extended(tmp), "w", encoding="utf-8",
                      newline="\n") as fh:
                json.dump(payload, fh, indent=1)
            os.replace(qpaths.extended(tmp), qpaths.extended(self.index_path))
        except OSError:
            pass

    # -- keys -------------------------------------------------------------
    def make_key(self, kind: str, sources: Sequence[str],
                 settings: Optional[Dict[str, Any]] = None) -> Tuple[str, Dict[str, Optional[str]], str]:
        sigs = {qpaths.normalize(s): qpaths.file_signature(s) for s in sources}
        shash = stable_hash(settings or {})
        blob = {"kind": kind, "sources": sigs, "settings": shash}
        return stable_hash(blob), sigs, shash

    # -- access -----------------------------------------------------------
    def get(self, key: str) -> Optional[CacheEntry]:
        e = self.entries.get(key)
        if e is None:
            return None
        stale, _ = e.is_stale()
        if stale:
            return None
        return e

    def lookup(self, kind: str, sources: Sequence[str],
               settings: Optional[Dict[str, Any]] = None
               ) -> Tuple[str, Optional[CacheEntry]]:
        key, _, _ = self.make_key(kind, sources, settings)
        return key, self.get(key)

    def path_for(self, kind: str, key: str, extension: str,
                 label: str = "") -> str:
        sub = qpaths.ensure_directory(os.path.join(self.directory, kind))
        stem = qpaths.sanitize_component(
            "%s_%s" % (label or kind, key[:12]), max_length=90)
        ext = extension if extension.startswith(".") else "." + extension
        return os.path.join(sub, stem + ext)

    def store(self, key: str, path: str, kind: str,
              sources: Sequence[str], settings: Optional[Dict[str, Any]] = None,
              meta: Optional[Dict[str, Any]] = None) -> CacheEntry:
        sigs = {qpaths.normalize(s): qpaths.file_signature(s) for s in sources}
        e = CacheEntry(key, qpaths.normalize(path), kind, sigs,
                       stable_hash(settings or {}), meta)
        self.entries[key] = e
        self.save()
        return e

    def adopt(self, kind: str, produced: str, sources: Sequence[str],
              settings: Optional[Dict[str, Any]] = None,
              meta: Optional[Dict[str, Any]] = None,
              label: str = "") -> CacheEntry:
        """Register an already-produced file, moving it into the cache tree."""
        key, sigs, shash = self.make_key(kind, sources, settings)
        target = self.path_for(kind, key, os.path.splitext(produced)[1], label)
        if not qpaths.same_file(produced, target):
            qpaths.ensure_directory(os.path.dirname(target))
            shutil.move(qpaths.extended(produced), qpaths.extended(target))
        return self.store(key, target, kind, sources, settings, meta)

    # -- maintenance ------------------------------------------------------
    def stale_entries(self) -> List[Tuple[CacheEntry, str]]:
        out = []
        for e in self.entries.values():
            stale, why = e.is_stale()
            if stale:
                out.append((e, why))
        return out

    def purge_stale(self, delete_files: bool = True) -> int:
        n = 0
        for e, _ in self.stale_entries():
            if delete_files and e.exists():
                try:
                    os.remove(qpaths.extended(e.path))
                except OSError:
                    pass
            self.entries.pop(e.key, None)
            n += 1
        if n:
            self.save()
        return n

    def clear(self, delete_files: bool = True) -> int:
        n = len(self.entries)
        if delete_files:
            for e in list(self.entries.values()):
                if e.exists():
                    try:
                        os.remove(qpaths.extended(e.path))
                    except OSError:
                        pass
        self.entries.clear()
        self.save()
        return n

    def total_size(self) -> int:
        return sum(e.size() for e in self.entries.values())

    def summary(self) -> Dict[str, Any]:
        kinds: Dict[str, int] = {}
        for e in self.entries.values():
            kinds[e.kind] = kinds.get(e.kind, 0) + 1
        return {"directory": self.directory, "entries": len(self.entries),
                "total_size": self.total_size(),
                "total_size_human": qpaths.human_size(self.total_size()),
                "by_kind": kinds, "stale": len(self.stale_entries())}

    def workdir(self, name: str = "work") -> str:
        """A scratch directory for external tools, inside the cache."""
        return qpaths.ensure_directory(os.path.join(self.directory, name))

    def cleanup_workdir(self, name: str = "work") -> None:
        d = os.path.join(self.directory, name)
        if os.path.isdir(qpaths.extended(d)):
            shutil.rmtree(qpaths.extended(d), ignore_errors=True)
