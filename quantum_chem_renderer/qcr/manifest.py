"""Machine-readable project manifest.

The manifest is the answer to "how exactly was this figure made?".  It records

* the add-on and Blender versions,
* every source file with a content signature,
* every external command that was run, verbatim, with its exit status,
* every derived artifact and the settings that produced it,
* every grid resampling, so no density subtraction is untraceable,
* every figure, with its isovalue, colour range, colour map and camera.

It is written as JSON with a declared schema version and is intended to be
kept next to the figures and, ideally, deposited with the paper.
"""

from __future__ import annotations

import json
import os
import platform
import time
from typing import Any, Dict, List, Optional, Sequence

from . import paths as qpaths

SCHEMA_VERSION = "1.0"
MANIFEST_NAME = "qcr_manifest.json"


def _now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%S")


class Manifest:
    def __init__(self, project_name: str = "", project_root: str = "",
                 addon_version: str = "", blender_version: str = ""):
        self.data: Dict[str, Any] = {
            "schema": "quantum-chemistry-renderer-manifest",
            "schema_version": SCHEMA_VERSION,
            "created": _now(),
            "updated": _now(),
            "project": {
                "name": project_name,
                "root": qpaths.normalize(project_root) if project_root else "",
            },
            "environment": {
                "addon_version": addon_version,
                "blender_version": blender_version,
                "platform": platform.platform(),
                "python": platform.python_version(),
            },
            "external_tools": {},
            "sources": [],
            "commands": [],
            "artifacts": [],
            "operations": [],
            "figures": [],
            "validation": [],
            "notes": [],
        }

    # -- recording --------------------------------------------------------
    def set_project(self, name: str, root: str,
                    summary: Optional[Dict[str, Any]] = None) -> None:
        self.data["project"]["name"] = name
        self.data["project"]["root"] = qpaths.normalize(root)
        if summary is not None:
            self.data["project"]["inventory"] = summary
        self._touch()

    def set_tool(self, name: str, path: str, version: Optional[str] = None,
                 detected: bool = False) -> None:
        self.data["external_tools"][name] = {
            "path": qpaths.normalize(path) if path else "",
            "version": version,
            "auto_detected": bool(detected),
        }
        self._touch()

    def add_source(self, path: str, role: str = "",
                   extra: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        p = qpaths.normalize(path)
        for s in self.data["sources"]:
            if qpaths.key(s["path"]) == qpaths.key(p):
                if role and role not in s.get("roles", []):
                    s.setdefault("roles", []).append(role)
                return s
        try:
            size = os.path.getsize(qpaths.extended(p))
            mtime = time.strftime("%Y-%m-%dT%H:%M:%S",
                                  time.localtime(os.path.getmtime(qpaths.extended(p))))
        except OSError:
            size, mtime = 0, None
        rec: Dict[str, Any] = {
            "path": p,
            "name": os.path.basename(p),
            "roles": [role] if role else [],
            "size_bytes": size,
            "modified": mtime,
            "signature": qpaths.file_signature(p),
        }
        if extra:
            rec.update(extra)
        self.data["sources"].append(rec)
        self._touch()
        return rec

    def add_command(self, run: Any, purpose: str = "") -> Dict[str, Any]:
        """Record a :class:`qcr.tools.ToolRun` (or an equivalent dict)."""
        rec = run.as_dict() if hasattr(run, "as_dict") else dict(run)
        rec["purpose"] = purpose
        rec["timestamp"] = _now()
        self.data["commands"].append(rec)
        self._touch()
        return rec

    def add_artifact(self, path: str, kind: str,
                     sources: Sequence[str] = (),
                     settings: Optional[Dict[str, Any]] = None,
                     meta: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        rec: Dict[str, Any] = {
            "path": qpaths.normalize(path),
            "name": os.path.basename(path),
            "kind": kind,
            "sources": [os.path.basename(s) for s in sources],
            "source_paths": [qpaths.normalize(s) for s in sources],
            "settings": settings or {},
            "created": _now(),
        }
        if meta:
            rec["meta"] = meta
        try:
            rec["size_bytes"] = os.path.getsize(qpaths.extended(path))
        except OSError:
            rec["size_bytes"] = 0
        self.data["artifacts"].append(rec)
        self._touch()
        return rec

    def add_operation(self, operation: str, detail: Dict[str, Any]) -> None:
        """Record a numerical transformation (resampling, subtraction, ...)."""
        self.data["operations"].append(
            {"operation": operation, "timestamp": _now(), **detail})
        self._touch()

    def add_figure(self, path: str, property_id: str,
                   settings: Dict[str, Any],
                   sources: Sequence[str] = (),
                   legend: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        rec = {
            "path": qpaths.normalize(path),
            "name": os.path.basename(path),
            "property": property_id,
            "settings": settings,
            "sources": [os.path.basename(s) for s in sources],
            "legend": legend or {},
            "created": _now(),
        }
        self.data["figures"].append(rec)
        self._touch()
        return rec

    def add_validation(self, check: str, passed: bool, message: str = "",
                       detail: Optional[Dict[str, Any]] = None) -> None:
        self.data["validation"].append({
            "check": check, "passed": bool(passed), "message": message,
            "detail": detail or {}, "timestamp": _now()})
        self._touch()

    def add_note(self, text: str) -> None:
        self.data["notes"].append({"text": text, "timestamp": _now()})
        self._touch()

    def _touch(self) -> None:
        self.data["updated"] = _now()

    # -- queries ----------------------------------------------------------
    def failed_commands(self) -> List[Dict[str, Any]]:
        return [c for c in self.data["commands"]
                if c.get("timed_out") or not c.get("outputs")]

    def failed_validations(self) -> List[Dict[str, Any]]:
        return [v for v in self.data["validation"] if not v.get("passed")]

    def summary(self) -> Dict[str, Any]:
        return {
            "project": self.data["project"].get("name"),
            "sources": len(self.data["sources"]),
            "commands": len(self.data["commands"]),
            "artifacts": len(self.data["artifacts"]),
            "figures": len(self.data["figures"]),
            "operations": len(self.data["operations"]),
            "failed_validations": len(self.failed_validations()),
        }

    # -- persistence ------------------------------------------------------
    def save(self, path: str) -> str:
        path = qpaths.normalize(path)
        d = os.path.dirname(path)
        if d:
            qpaths.ensure_directory(d)
        tmp = path + ".tmp"
        with open(qpaths.extended(tmp), "w", encoding="utf-8", newline="\n") as fh:
            json.dump(self.data, fh, indent=2, ensure_ascii=False,
                      default=_json_default)
        os.replace(qpaths.extended(tmp), qpaths.extended(path))
        return path

    @staticmethod
    def load(path: str) -> "Manifest":
        with open(qpaths.extended(qpaths.normalize(path)), "r",
                  encoding="utf-8") as fh:
            data = json.load(fh)
        m = Manifest()
        m.data = data
        m.data.setdefault("schema_version", "unknown")
        for key in ("external_tools", "sources", "commands", "artifacts",
                    "operations", "figures", "validation", "notes"):
            m.data.setdefault(key, [] if key != "external_tools" else {})
        return m

    def merge(self, other: "Manifest") -> None:
        """Combine another manifest (used when batching a compound series)."""
        for key in ("sources", "commands", "artifacts", "operations",
                    "figures", "validation", "notes"):
            self.data[key].extend(other.data.get(key, []))
        self.data["external_tools"].update(other.data.get("external_tools", {}))
        self._touch()

    def human_report(self) -> str:
        d = self.data
        lines = ["Quantum Chemistry Renderer -- project manifest",
                 "Project      : %s" % d["project"].get("name", "?"),
                 "Folder       : %s" % d["project"].get("root", "?"),
                 "Created      : %s   Updated: %s"
                 % (d.get("created"), d.get("updated")),
                 "Add-on       : %s   Blender: %s"
                 % (d["environment"].get("addon_version"),
                    d["environment"].get("blender_version")),
                 ""]
        if d["external_tools"]:
            lines.append("External tools:")
            for name, t in sorted(d["external_tools"].items()):
                lines.append("  %-12s %s%s" % (
                    name, t.get("path") or "(not configured)",
                    "  [%s]" % t["version"] if t.get("version") else ""))
            lines.append("")
        lines.append("Sources     : %d" % len(d["sources"]))
        lines.append("Commands    : %d" % len(d["commands"]))
        lines.append("Artifacts   : %d" % len(d["artifacts"]))
        lines.append("Figures     : %d" % len(d["figures"]))
        ops = d.get("operations", [])
        if ops:
            lines.append("")
            lines.append("Numerical operations:")
            for o in ops[:20]:
                lines.append("  - %s %s" % (o.get("operation"),
                                            o.get("expression", "")))
        bad = self.failed_validations()
        if bad:
            lines.append("")
            lines.append("Validation failures:")
            for v in bad:
                lines.append("  ! %s: %s" % (v["check"], v["message"]))
        return "\n".join(lines)


def _json_default(o: Any) -> Any:
    try:
        import numpy as np
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
    except Exception:
        pass
    return str(o)


def default_path(cache_directory: str) -> str:
    return os.path.join(qpaths.normalize(cache_directory), MANIFEST_NAME)
