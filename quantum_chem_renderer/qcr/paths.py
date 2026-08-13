"""Windows-safe path handling.

Three things bite on Windows and all of them are handled here rather than
scattered through the code base:

* **Spaces** -- never solved by quoting inside a string, because the add-on
  never builds command strings.  Arguments always go to ``subprocess`` as a
  list; see :mod:`qcr.tools`.
* **Long paths** -- ``C:\\Users\\...`` chains under ``OneDrive`` plus a project
  cache easily exceed 260 characters.  :func:`extended` produces the
  ``\\\\?\\`` prefixed form that the Win32 API accepts, and it is applied when
  opening files, not when displaying them.
* **Case and separators** -- comparisons use :func:`key` so that
  ``C:/Job/a.out`` and ``c:\\job\\A.OUT`` are recognised as one file.
"""

from __future__ import annotations

import hashlib
import os
import re
import sys
import unicodedata
from typing import Iterable, List, Optional

IS_WINDOWS = sys.platform.startswith("win")

_INVALID = r'<>:"|?*' if IS_WINDOWS else ""
_RESERVED = {
    "CON", "PRN", "AUX", "NUL",
    *("COM%d" % i for i in range(1, 10)),
    *("LPT%d" % i for i in range(1, 10)),
}


def normalize(path: str) -> str:
    """Absolute, separator-normalised path.  Keeps the display form readable."""
    if not path:
        return ""
    p = os.path.expandvars(os.path.expanduser(str(path)))
    try:
        p = os.path.abspath(p)
    except (ValueError, OSError):
        pass
    return os.path.normpath(p)


def extended(path: str) -> str:
    """Return a form safe to pass to ``open()`` for long Windows paths."""
    if not IS_WINDOWS or not path:
        return path
    p = os.path.abspath(path)
    if p.startswith("\\\\?\\"):
        return p
    if p.startswith("\\\\"):          # UNC share
        return "\\\\?\\UNC\\" + p[2:]
    if len(p) < 250:
        return p
    return "\\\\?\\" + p


def key(path: str) -> str:
    """Canonical comparison key (case-insensitive on Windows)."""
    p = normalize(path)
    return p.lower() if IS_WINDOWS else p


def same_file(a: str, b: str) -> bool:
    if key(a) == key(b):
        return True
    try:
        return os.path.samefile(a, b)
    except OSError:
        return False


def is_within(child: str, parent: str) -> bool:
    """True if ``child`` lies inside ``parent`` (used to protect source data)."""
    c, p = key(child), key(parent).rstrip("\\/")
    return c == p or c.startswith(p + os.sep.lower()) or \
        c.startswith(p + "/") or c.startswith(p + "\\")


def sanitize_component(name: str, replacement: str = "_",
                       max_length: int = 120) -> str:
    """Make one path component safe as a Windows filename.

    Used for the generated figure names, which embed compound, property,
    state, orbital and settings and must never collide or contain a character
    Explorer refuses.
    """
    s = unicodedata.normalize("NFKC", str(name))
    s = "".join(replacement if (ch in _INVALID or ord(ch) < 32) else ch for ch in s)
    s = s.replace("/", replacement).replace("\\", replacement)
    s = re.sub(r"\s+", "_", s.strip())
    s = re.sub(re.escape(replacement) + r"{2,}", replacement, s)
    s = s.strip(" ._")
    if not s:
        s = "unnamed"
    root = s.split(".")[0].upper()
    if IS_WINDOWS and root in _RESERVED:
        s = "_" + s
    if len(s) > max_length:
        digest = hashlib.sha1(s.encode("utf-8")).hexdigest()[:8]
        s = s[: max_length - 9] + "_" + digest
    return s


def unique_path(directory: str, stem: str, extension: str,
                overwrite: bool = False) -> str:
    """Collision-free output path.

    With ``overwrite=False`` (the default for batch renders) an existing file
    is never clobbered: ``name.png`` becomes ``name_001.png``.
    """
    directory = normalize(directory)
    os.makedirs(extended(directory), exist_ok=True)
    ext = extension if extension.startswith(".") else "." + extension
    stem = sanitize_component(stem)
    candidate = os.path.join(directory, stem + ext)
    if overwrite or not os.path.exists(extended(candidate)):
        return candidate
    for i in range(1, 10000):
        candidate = os.path.join(directory, "%s_%03d%s" % (stem, i, ext))
        if not os.path.exists(extended(candidate)):
            return candidate
    raise OSError("Could not find a free filename for '%s' in '%s'."
                  % (stem, directory))


def file_signature(path: str, chunk: int = 1 << 20,
                   full: bool = False) -> Optional[str]:
    """Content signature used for cache invalidation.

    For files below 32 MB the whole content is hashed.  Above that, the size,
    mtime and the first and last megabyte are hashed -- fast, and sufficient
    to notice a regenerated cube (whose header and tail both change).
    """
    p = extended(path)
    try:
        st = os.stat(p)
    except OSError:
        return None
    h = hashlib.blake2b(digest_size=16)
    h.update(str(st.st_size).encode())
    if full or st.st_size <= 32 << 20:
        try:
            with open(p, "rb") as fh:
                while True:
                    b = fh.read(chunk)
                    if not b:
                        break
                    h.update(b)
        except OSError:
            return None
    else:
        h.update(str(int(st.st_mtime)).encode())
        try:
            with open(p, "rb") as fh:
                h.update(fh.read(chunk))
                fh.seek(-chunk, os.SEEK_END)
                h.update(fh.read(chunk))
        except OSError:
            return None
    return h.hexdigest()


def human_size(n: Optional[int]) -> str:
    if n is None:
        return "?"
    x = float(n)
    for unit in ("B", "kB", "MB", "GB", "TB"):
        if x < 1024 or unit == "TB":
            return "%.0f %s" % (x, unit) if unit == "B" else "%.1f %s" % (x, unit)
        x /= 1024.0
    return "%.1f TB" % x


def ensure_directory(path: str) -> str:
    p = normalize(path)
    os.makedirs(extended(p), exist_ok=True)
    return p


def list_files(directory: str, extensions: Optional[Iterable[str]] = None,
               recursive: bool = True, max_files: int = 200000) -> List[str]:
    """Enumerate files without following symlinks or touching contents."""
    directory = normalize(directory)
    exts = {e.lower() if e.startswith(".") else "." + e.lower()
            for e in (extensions or ())}
    out: List[str] = []
    if not os.path.isdir(extended(directory)):
        return out
    for root, dirs, files in os.walk(extended(directory), followlinks=False):
        dirs[:] = [d for d in dirs if not d.startswith(".")]
        for f in files:
            if exts:
                low = f.lower()
                if not any(low.endswith(e) for e in exts):
                    continue
            out.append(os.path.join(root, f))
            if len(out) >= max_files:
                return out
        if not recursive:
            break
    return out


def relative_to(path: str, base: str) -> str:
    """Display-friendly relative path, falling back to the absolute form."""
    try:
        return os.path.relpath(normalize(path), normalize(base))
    except ValueError:
        return normalize(path)
