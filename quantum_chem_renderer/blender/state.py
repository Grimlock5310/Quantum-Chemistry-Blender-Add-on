"""Runtime state that must not be serialised into the .blend file.

Parsed ORCA outputs, cube arrays and the project inventory are large, are
derived from files on disk, and would go stale the moment the calculation is
re-run.  They live here, keyed by project root, and are rebuilt by rescanning.

Also holds the strings backing dynamic ``EnumProperty`` callbacks.  Blender
does not keep a reference to enum item strings, so they must stay alive here
or the UI shows garbage.
"""

from __future__ import annotations

import threading
from typing import Any, Dict, List, Optional, Tuple

from ..qcr import cache as qcache
from ..qcr import manifest as qmanifest
from ..qcr import paths as qpaths

#: project root key -> discovery.Project
PROJECTS: Dict[str, Any] = {}
#: project root key -> qcr.cache.Cache
CACHES: Dict[str, Any] = {}
#: project root key -> qcr.manifest.Manifest
MANIFESTS: Dict[str, Any] = {}
#: absolute cube path -> qcr.cube.CubeFile (bounded LRU)
CUBES: Dict[str, Any] = {}
_CUBE_ORDER: List[str] = []
CUBE_CACHE_LIMIT = 6

#: keeps enum item tuples alive for Blender
ENUM_CACHE: Dict[str, List[Tuple[str, str, str]]] = {}

#: log lines shown in the Diagnostics panel
LOG: List[Tuple[str, str]] = []
LOG_LIMIT = 400

#: running background job, if any
ACTIVE_JOB: Optional[Any] = None

_LOCK = threading.Lock()


def log(level: str, message: str) -> None:
    """Append a user-facing log line.  Safe to call from worker threads."""
    with _LOCK:
        LOG.append((level.upper(), str(message)))
        if len(LOG) > LOG_LIMIT:
            del LOG[: len(LOG) - LOG_LIMIT]


def log_lines(n: int = 40, level: Optional[str] = None) -> List[Tuple[str, str]]:
    with _LOCK:
        rows = [r for r in LOG if level is None or r[0] == level]
        return rows[-n:]


def clear_log() -> None:
    with _LOCK:
        LOG.clear()


def project_key(root: str) -> str:
    return qpaths.key(root)


def get_project(root: str):
    return PROJECTS.get(project_key(root))


def set_project(root: str, project) -> None:
    PROJECTS[project_key(root)] = project


def clear_project(root: str) -> None:
    PROJECTS.pop(project_key(root), None)


def get_cache(cache_root: str, project_name: str = "project"):
    """One cache directory per project, under the configured cache root."""
    import os
    directory = os.path.join(qpaths.normalize(cache_root),
                             qpaths.sanitize_component(project_name))
    key = qpaths.key(directory)
    c = CACHES.get(key)
    if c is None:
        c = qcache.Cache(directory)
        CACHES[key] = c
    return c


def get_manifest(cache, project_name: str = "", project_root: str = "",
                 addon_version: str = "", blender_version: str = ""):
    key = qpaths.key(cache.directory)
    m = MANIFESTS.get(key)
    if m is None:
        path = qmanifest.default_path(cache.directory)
        import os
        if os.path.isfile(qpaths.extended(path)):
            try:
                m = qmanifest.Manifest.load(path)
            except (OSError, ValueError):
                m = None
        if m is None:
            m = qmanifest.Manifest(project_name, project_root, addon_version,
                                   blender_version)
        MANIFESTS[key] = m
    return m


def save_manifest(cache) -> Optional[str]:
    m = MANIFESTS.get(qpaths.key(cache.directory))
    if m is None:
        return None
    return m.save(qmanifest.default_path(cache.directory))


def get_cube(path: str, loader):
    """Bounded cache of parsed cubes; ``loader(path)`` builds a missing one."""
    key = qpaths.key(path)
    cf = CUBES.get(key)
    if cf is not None:
        try:
            _CUBE_ORDER.remove(key)
        except ValueError:
            pass
        _CUBE_ORDER.append(key)
        return cf
    cf = loader(path)
    CUBES[key] = cf
    _CUBE_ORDER.append(key)
    while len(_CUBE_ORDER) > CUBE_CACHE_LIMIT:
        old = _CUBE_ORDER.pop(0)
        CUBES.pop(old, None)
    return cf


def forget_cube(path: str) -> None:
    key = qpaths.key(path)
    CUBES.pop(key, None)
    try:
        _CUBE_ORDER.remove(key)
    except ValueError:
        pass


def clear_all() -> None:
    PROJECTS.clear()
    CACHES.clear()
    MANIFESTS.clear()
    CUBES.clear()
    _CUBE_ORDER.clear()
    ENUM_CACHE.clear()


def memory_summary() -> Dict[str, int]:
    total = 0
    for cf in CUBES.values():
        try:
            for g in cf.all_grids():
                total += int(g.data.nbytes)
        except Exception:
            pass
    return {"cubes_loaded": len(CUBES), "cube_bytes": total,
            "projects": len(PROJECTS)}
