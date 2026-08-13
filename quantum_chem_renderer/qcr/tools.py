"""External-tool adapters: ORCA utilities, Multiwfn, optional viewers.

Safety rules enforced here, not left to callers
-----------------------------------------------
* ``shell=True`` is never used.  Arguments are always a list, so spaces in
  ``C:\\Program Files\\...`` need no quoting and cannot be re-parsed.
* Every run has a timeout.  ``orca_plot`` and Multiwfn spin forever on
  "Invalid input" when their stdin reaches EOF, so a missing timeout is a
  guaranteed hang, not a hypothetical one.
* Source calculation files are never modified.  Tools run in a **copy** inside
  the project cache.
* Success is decided by *the expected output file existing*, not by the exit
  code -- ORCA utilities return non-zero on a clean exit and zero after a
  fatal error.
* The complete argv, working directory, stdin script and output transcript are
  recorded for the manifest and shown verbatim when something fails.

Version handling
----------------
Menus move between releases (ORCA 6.1's ``orca_plot`` exits with ``12``;
ORCA 5's with ``11``).  Adapters therefore declare a menu map per major
version and pick one from the detected version, defaulting to the newest.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import time
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from . import paths as qpaths

IS_WINDOWS = sys.platform.startswith("win")
EXE = ".exe" if IS_WINDOWS else ""

#: Companion files ORCA 6 needs beside a .gbw.  It resolves them from the base
#: name stored *inside* the gbw, so a renamed copy silently fails -- the stem
#: must be preserved when staging.
GBW_COMPANIONS = (".densities", ".densitiesinfo", ".cis", ".scfp", ".scfr",
                  ".nto", ".unso", ".uno", ".loc", ".bibtex", ".property.txt",
                  ".xyz")


class ToolError(Exception):
    """Raised when an external program fails; carries the full transcript."""

    def __init__(self, message: str, run: Optional["ToolRun"] = None):
        super().__init__(message)
        self.run = run

    def detailed(self) -> str:
        if self.run is None:
            return str(self)
        return "%s\n\n%s" % (self, self.run.report())


class Cancelled(Exception):
    """Raised when the user cancels a long-running external job."""


class CancelToken:
    """Cooperative cancellation shared between the UI and worker threads."""

    def __init__(self):
        self._cancelled = False

    def cancel(self) -> None:
        self._cancelled = True

    @property
    def cancelled(self) -> bool:
        return self._cancelled

    def check(self) -> None:
        if self._cancelled:
            raise Cancelled("Operation cancelled by the user.")


#: A menu-driven program whose stdin has run out prints its "invalid input"
#: message forever.  Observed with ORCA 6.1's ``orca_plot``: 163 million lines
#: in 30 minutes.  Two independent guards stop that: a cap on how much output
#: is retained, and detection of a line repeating far beyond anything a real
#: run produces.
DEFAULT_MAX_OUTPUT_BYTES = 4 << 20
DEFAULT_MAX_REPEATED_LINES = 400


class ToolRun:
    """A complete, reproducible record of one external invocation."""

    def __init__(self, argv: Sequence[str], cwd: str, stdin_text: str = ""):
        self.argv = list(argv)
        self.cwd = cwd
        self.stdin_text = stdin_text
        self.returncode: Optional[int] = None
        self.stdout: str = ""
        self.duration_s: float = 0.0
        self.timed_out: bool = False
        self.stalled: bool = False
        self.stall_reason: str = ""
        self.truncated_output: bool = False
        self.outputs: List[str] = []
        self.started: float = 0.0

    def command_line(self) -> str:
        """Display form only -- never used to launch anything."""
        def q(a: str) -> str:
            return '"%s"' % a if (" " in a or "\t" in a) else a
        return " ".join(q(a) for a in self.argv)

    def report(self, tail_lines: int = 40) -> str:
        status = ""
        if self.timed_out:
            status = "  (TIMED OUT)"
        elif self.stalled:
            status = "  (STALLED: %s)" % self.stall_reason
        lines = ["Command : %s" % self.command_line(),
                 "Folder  : %s" % self.cwd,
                 "Exit    : %s%s" % (self.returncode, status),
                 "Time    : %.1f s" % self.duration_s]
        if self.stdin_text:
            keys = self.stdin_text.strip().splitlines()
            lines.append("Input   : %s" % " ".join(keys))
        if self.outputs:
            lines.append("Outputs : %s" % ", ".join(
                os.path.basename(o) for o in self.outputs))
        tail = self.stdout.strip().splitlines()[-tail_lines:]
        if tail:
            lines.append("--- program output (last %d lines) ---" % len(tail))
            lines.extend(tail)
        return "\n".join(lines)

    def as_dict(self) -> Dict[str, object]:
        return {
            "argv": list(self.argv),
            "cwd": self.cwd,
            "stdin": self.stdin_text,
            "returncode": self.returncode,
            "timed_out": self.timed_out,
            "stalled": self.stalled,
            "stall_reason": self.stall_reason,
            "truncated_output": self.truncated_output,
            "duration_s": round(self.duration_s, 3),
            "outputs": [os.path.basename(o) for o in self.outputs],
            "stdout_tail": "\n".join(self.stdout.strip().splitlines()[-25:]),
        }


def run_process(argv: Sequence[str], cwd: str, stdin_text: str = "",
                timeout: float = 1800.0,
                cancel: Optional[CancelToken] = None,
                on_line: Optional[Callable[[str], None]] = None,
                poll_interval: float = 0.25,
                max_output_bytes: int = DEFAULT_MAX_OUTPUT_BYTES,
                max_repeated_lines: int = DEFAULT_MAX_REPEATED_LINES) -> ToolRun:
    """Run a program safely and capture everything.

    Never uses a shell.  Polls so that ``cancel`` is honoured promptly and the
    caller (a Blender modal operator or a worker thread) can report progress.

    Two guards bound a runaway menu-driven program: output is retained only up
    to ``max_output_bytes``, and a line repeating more than
    ``max_repeated_lines`` times in a row aborts the run immediately rather
    than waiting out the timeout.  Without them a program that exhausts its
    stdin can emit tens of millions of identical lines and exhaust memory.
    """
    argv = [str(a) for a in argv]
    cwd = qpaths.normalize(cwd)
    os.makedirs(qpaths.extended(cwd), exist_ok=True)
    if not os.path.isfile(qpaths.extended(argv[0])):
        raise ToolError("Executable not found: %s" % argv[0])

    run = ToolRun(argv, cwd, stdin_text)
    run.started = time.time()

    creationflags = 0
    if IS_WINDOWS:
        creationflags = getattr(subprocess, "CREATE_NO_WINDOW", 0)

    try:
        proc = subprocess.Popen(
            argv, cwd=cwd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, creationflags=creationflags,
            close_fds=True)
    except OSError as exc:
        raise ToolError("Could not start '%s': %s" % (argv[0], exc), run)

    chunks: List[bytes] = []
    try:
        if stdin_text:
            try:
                proc.stdin.write(stdin_text.encode("ascii", "replace"))
            except (BrokenPipeError, OSError):
                pass
        try:
            proc.stdin.close()
        except OSError:
            pass

        deadline = time.time() + timeout
        import threading

        stall = threading.Event()
        state = {"bytes": 0, "last": b"", "repeat": 0}

        def _reader():
            try:
                for raw in iter(proc.stdout.readline, b""):
                    if state["bytes"] < max_output_bytes:
                        chunks.append(raw)
                        state["bytes"] += len(raw)
                    elif not run.truncated_output:
                        run.truncated_output = True
                        chunks.append(
                            b"\n[output truncated: exceeded %d bytes]\n"
                            % max_output_bytes)

                    stripped = raw.strip()
                    if stripped and stripped == state["last"]:
                        state["repeat"] += 1
                        if state["repeat"] > max_repeated_lines:
                            run.stalled = True
                            run.stall_reason = (
                                "the program repeated %r more than %d times; "
                                "it is almost certainly waiting for input that "
                                "the keystroke script does not provide"
                                % (stripped.decode("utf-8", "replace")[:60],
                                   max_repeated_lines))
                            stall.set()
                            return
                    else:
                        state["last"] = stripped
                        state["repeat"] = 0

                    if on_line is not None and not run.truncated_output:
                        try:
                            on_line(raw.decode("utf-8", "replace").rstrip())
                        except Exception:
                            pass
            except (OSError, ValueError):
                pass

        t = threading.Thread(target=_reader, daemon=True)
        t.start()

        while True:
            if proc.poll() is not None:
                break
            if stall.is_set():
                _terminate(proc)
                break
            if cancel is not None and cancel.cancelled:
                _terminate(proc)
                run.duration_s = time.time() - run.started
                run.stdout = b"".join(chunks).decode("utf-8", "replace")
                raise Cancelled("Cancelled: %s" % os.path.basename(argv[0]))
            if time.time() > deadline:
                _terminate(proc)
                run.timed_out = True
                break
            time.sleep(poll_interval)
        t.join(timeout=5.0)
    finally:
        try:
            if proc.stdout:
                proc.stdout.close()
        except OSError:
            pass

    run.returncode = proc.returncode
    run.duration_s = time.time() - run.started
    run.stdout = b"".join(chunks).decode("utf-8", "replace")
    return run


def _terminate(proc) -> None:
    try:
        proc.terminate()
        proc.wait(timeout=5)
    except Exception:
        try:
            proc.kill()
        except Exception:
            pass


# ---------------------------------------------------------------------------
# Discovery of installed programs
# ---------------------------------------------------------------------------
ORCA_UTILITIES = ("orca", "orca_plot", "orca_2mkl", "orca_2aim", "orca_mapspc",
                  "orca_2json", "orca_vpot", "orca_chelpg")

_WINDOWS_HINTS = (
    r"C:\ORCA", r"C:\Program Files\ORCA", r"C:\Program Files\orca",
    r"C:\orca", r"D:\ORCA", r"C:\Multiwfn", r"C:\Program Files\Multiwfn",
)


def detect_orca_directory() -> Optional[str]:
    """Find an ORCA installation without touching the registry."""
    env = os.environ.get("ORCA_DIR") or os.environ.get("ORCA_PATH")
    if env and os.path.isfile(os.path.join(env, "orca_plot" + EXE)):
        return qpaths.normalize(env)
    which = shutil.which("orca_plot" + EXE) or shutil.which("orca" + EXE)
    if which:
        return qpaths.normalize(os.path.dirname(which))
    roots = []
    for hint in _WINDOWS_HINTS:
        parent = os.path.dirname(hint)
        base = os.path.basename(hint).lower()
        if os.path.isdir(parent):
            try:
                for entry in os.listdir(parent):
                    if entry.lower().startswith(base):
                        roots.append(os.path.join(parent, entry))
            except OSError:
                pass
        if os.path.isdir(hint):
            roots.append(hint)
    for r in sorted(set(roots), reverse=True):
        if os.path.isfile(os.path.join(r, "orca_plot" + EXE)):
            return qpaths.normalize(r)
    return None


def detect_multiwfn() -> Optional[str]:
    env = os.environ.get("Multiwfnpath") or os.environ.get("MULTIWFNPATH")
    candidates: List[str] = []
    if env:
        candidates.extend([os.path.join(env, "Multiwfn" + EXE),
                           os.path.join(env, "Multiwfn_noGUI" + EXE)])
    w = shutil.which("Multiwfn" + EXE) or shutil.which("Multiwfn_noGUI" + EXE)
    if w:
        candidates.append(w)
    for hint in (r"C:\Multiwfn", r"C:\Program Files\Multiwfn",
                 os.path.expanduser("~/Multiwfn")):
        parent = os.path.dirname(hint)
        base = os.path.basename(hint).lower()
        dirs = [hint]
        if os.path.isdir(parent):
            try:
                dirs.extend(os.path.join(parent, e) for e in os.listdir(parent)
                            if e.lower().startswith(base))
            except OSError:
                pass
        for d in dirs:
            if not os.path.isdir(d):
                continue
            for name in ("Multiwfn" + EXE, "Multiwfn_noGUI" + EXE):
                candidates.append(os.path.join(d, name))
            try:
                for sub in os.listdir(d):
                    p = os.path.join(d, sub)
                    if os.path.isdir(p):
                        for name in ("Multiwfn" + EXE, "Multiwfn_noGUI" + EXE):
                            candidates.append(os.path.join(p, name))
            except OSError:
                pass
    for c in candidates:
        if c and os.path.isfile(qpaths.extended(c)):
            return qpaths.normalize(c)
    return None


def detect_vmd() -> Optional[str]:
    w = shutil.which("vmd" + EXE)
    if w:
        return qpaths.normalize(w)
    for hint in (r"C:\Program Files\University of Illinois\VMD\vmd.exe",
                 r"C:\Program Files (x86)\University of Illinois\VMD\vmd.exe"):
        if os.path.isfile(hint):
            return qpaths.normalize(hint)
    return None


def orca_utility(orca_dir: str, name: str) -> Optional[str]:
    if not orca_dir:
        return None
    p = os.path.join(qpaths.normalize(orca_dir), name + EXE)
    return p if os.path.isfile(qpaths.extended(p)) else None


def validate_executable(path: str) -> Tuple[bool, str]:
    if not path:
        return False, "not configured"
    p = qpaths.normalize(path)
    if not os.path.exists(qpaths.extended(p)):
        return False, "file does not exist"
    if os.path.isdir(qpaths.extended(p)):
        return False, "path is a folder, not a program"
    if IS_WINDOWS and not p.lower().endswith((".exe", ".bat", ".cmd")):
        return False, "not an executable (.exe) on Windows"
    if not os.access(qpaths.extended(p), os.X_OK) and not IS_WINDOWS:
        return False, "file is not executable"
    return True, "ok"


_ORCA_VERSION_RE = re.compile(r"Program Version\s+(\d+)\.(\d+)\.?(\d*)")


def orca_version(orca_dir: str, timeout: float = 60.0
                 ) -> Optional[Tuple[int, int, int]]:
    """Read the ORCA version from ``orca`` startup output."""
    exe = orca_utility(orca_dir, "orca")
    if not exe:
        return None
    tmp = qpaths.normalize(os.path.join(orca_dir, "..")) if False else None
    try:
        run = run_process([exe], cwd=os.path.dirname(exe), timeout=timeout)
    except ToolError:
        return None
    m = _ORCA_VERSION_RE.search(run.stdout)
    if not m:
        return None
    return (int(m.group(1)), int(m.group(2)),
            int(m.group(3)) if m.group(3) else 0)


_MULTIWFN_VERSION_RE = re.compile(r"Multiwfn\s+([0-9]+\.[0-9]+(?:\.[0-9]+)?)")


def multiwfn_version(exe: str, timeout: float = 60.0) -> Optional[str]:
    if not exe or not os.path.isfile(qpaths.extended(exe)):
        return None
    try:
        run = run_process([exe], cwd=os.path.dirname(exe), stdin_text="q\n",
                          timeout=timeout)
    except (ToolError, Cancelled):
        return None
    m = _MULTIWFN_VERSION_RE.search(run.stdout)
    if m:
        return m.group(1)
    m2 = re.search(r"Version\s+([0-9][^\s,]*)", run.stdout)
    return m2.group(1) if m2 else None


def version_from_path(exe: str) -> Optional[str]:
    """Cheap version guess from an installation folder name."""
    if not exe:
        return None
    m = re.search(r"(\d+\.\d+(?:\.\d+)?)", os.path.dirname(exe).replace("\\", "/"))
    return m.group(1) if m else None


# ---------------------------------------------------------------------------
# Staging
# ---------------------------------------------------------------------------
def stage_gbw(gbw_path: str, workdir: str,
              extra: Sequence[str] = ()) -> Tuple[str, List[str]]:
    """Copy a ``.gbw`` and its companion files into ``workdir``.

    The **stem is preserved**: ORCA 6 resolves ``<stem>.densitiesinfo`` from
    the name recorded inside the gbw, so a renamed copy fails with a bare
    "CANNOT OPEN FILE" that is very hard to diagnose.  Originals are only ever
    read.
    """
    gbw_path = qpaths.normalize(gbw_path)
    if not os.path.isfile(qpaths.extended(gbw_path)):
        raise ToolError("GBW file not found: %s" % gbw_path)
    workdir = qpaths.ensure_directory(workdir)
    src_dir = os.path.dirname(gbw_path)
    stem = os.path.splitext(os.path.basename(gbw_path))[0]

    copied: List[str] = []
    dest_gbw = os.path.join(workdir, os.path.basename(gbw_path))
    if not qpaths.same_file(gbw_path, dest_gbw):
        _copy_if_newer(gbw_path, dest_gbw)
    copied.append(dest_gbw)

    for suffix in list(GBW_COMPANIONS) + list(extra):
        src = os.path.join(src_dir, stem + suffix)
        if os.path.isfile(qpaths.extended(src)):
            dst = os.path.join(workdir, stem + suffix)
            _copy_if_newer(src, dst)
            copied.append(dst)
    return dest_gbw, copied


def _copy_if_newer(src: str, dst: str) -> None:
    try:
        s = os.stat(qpaths.extended(src))
        d = os.stat(qpaths.extended(dst))
        if d.st_size == s.st_size and d.st_mtime >= s.st_mtime:
            return
    except OSError:
        pass
    shutil.copy2(qpaths.extended(src), qpaths.extended(dst))


# ---------------------------------------------------------------------------
# orca_plot
# ---------------------------------------------------------------------------
#: Plot types as listed by ORCA 6.1's ``orca_plot`` submenu 1.
ORCA_PLOT_TYPES = {
    "mo": 1,
    "density": 2,          # (scf) electron density        -> scfp
    "spin_density": 3,     # (scf) spin density            -> scfr
    "natural_orbitals": 4,
    "corresponding_orbitals": 5,
    "atomic_orbitals": 6,
    "mdci_density": 7,
    "mdci_spin_density": 8,
    "esp": 43,             # Electrostatic Potential
}

#: Plot types that read a *stored density* rather than an orbital.  After the
#: type is chosen, orca_plot offers the default density file and asks
#:
#:     The default name of the density would be: <stem>.scfr
#:     Is this the one you want (y/n)?
#:
#: Answering anything else makes it ask for a filename instead, and once stdin
#: is exhausted it loops on "Invalid input" forever.  This confirmation is the
#: single most important keystroke in the whole adapter.
ORCA_PLOT_DENSITY_TYPES = frozenset({
    "density", "spin_density", "mdci_density", "mdci_spin_density",
})

#: Suffix of the stored density each type reads, used to check availability
#: before launching anything.
ORCA_PLOT_DENSITY_SUFFIX = {
    "density": "scfp",
    "spin_density": "scfr",
    "mdci_density": "mdcip",
    "mdci_spin_density": "mdcir",
}

#: Main-menu item numbers, per ORCA major version.
ORCA_PLOT_MENU = {
    6: {"type": 1, "orbital": 2, "operator": 3, "ngrid": 4, "format": 5,
        "cis_difference": 6, "cis_transition": 7, "ao_vs_mo": 8,
        "list_densities": 9, "algebra": 10, "generate": 11, "exit": 12},
    5: {"type": 1, "orbital": 2, "operator": 3, "ngrid": 4, "format": 5,
        "cis_difference": 6, "cis_transition": 7, "list_densities": 9,
        "generate": 10, "exit": 11},
}
ORCA_PLOT_FORMAT_CUBE = 7


class OrcaPlot:
    """Adapter around ``orca_plot -i``.

    Every generation verifies that the expected ``.cube`` really appeared and
    that its header names the orbital that was requested -- a cheap guard
    against off-by-one orbital indexing, which is the single most common way
    to publish the wrong picture.
    """

    def __init__(self, exe: str, version: Optional[Tuple[int, int, int]] = None,
                 timeout: float = 3600.0):
        self.exe = qpaths.normalize(exe)
        self.version = version
        self.timeout = timeout

    @property
    def major(self) -> int:
        return self.version[0] if self.version else 6

    @property
    def menu(self) -> Dict[str, int]:
        return ORCA_PLOT_MENU.get(self.major, ORCA_PLOT_MENU[6])

    def _keys(self, items: Sequence[object]) -> str:
        return "\n".join(str(i) for i in items) + "\n"

    def generate(self, gbw: str, workdir: str, plot_type: str = "mo",
                 orbital: Optional[int] = None, operator: int = 0,
                 ngrid: int = 80, output_name: Optional[str] = None,
                 cancel: Optional[CancelToken] = None,
                 on_line: Optional[Callable[[str], None]] = None
                 ) -> Tuple[str, ToolRun]:
        """Generate one cube.  Returns ``(cube_path, run_record)``."""
        m = self.menu
        if plot_type not in ORCA_PLOT_TYPES:
            raise ToolError("Unknown orca_plot plot type %r. Known types: %s"
                            % (plot_type, ", ".join(sorted(ORCA_PLOT_TYPES))))
        # Refuse an impossible request before launching anything: orca_plot
        # cannot be told "no" once it is running.
        wanted = ORCA_PLOT_DENSITY_SUFFIX.get(plot_type)
        if wanted:
            stored = available_densities(gbw)
            if stored is not None and wanted not in stored:
                raise ToolError(
                    "'%s' does not contain a '%s' density, so %s cannot be "
                    "plotted from it.\nStored densities: %s.\n%s"
                    % (os.path.basename(gbw), wanted,
                       plot_type.replace("_", " "),
                       ", ".join(stored) or "(none)",
                       "A spin density only exists for an unrestricted "
                       "(open-shell) calculation; this one is closed-shell."
                       if plot_type == "spin_density" else
                       "Re-run the calculation so the density is saved."))

        staged_gbw, _ = stage_gbw(gbw, workdir)
        stem = os.path.splitext(os.path.basename(staged_gbw))[0]

        keys: List[object] = [m["ngrid"], int(ngrid),
                              m["format"], ORCA_PLOT_FORMAT_CUBE,
                              m["type"], ORCA_PLOT_TYPES[plot_type]]
        if plot_type == "mo":
            if orbital is None:
                raise ToolError("An orbital index is required for an MO plot.")
            if operator:
                keys += [m["operator"], int(operator)]
            keys += [m["orbital"], int(orbital)]
        elif plot_type in ORCA_PLOT_DENSITY_TYPES:
            # Accept the default density file; see ORCA_PLOT_DENSITY_TYPES.
            keys += ["y"]
        keys += [m["generate"], m["exit"]]

        before = set(_cubes_in(workdir))
        run = run_process([self.exe, os.path.basename(staged_gbw), "-i"],
                          cwd=workdir, stdin_text=self._keys(keys),
                          timeout=self.timeout, cancel=cancel, on_line=on_line)
        after = set(_cubes_in(workdir))
        new = sorted(after - before)
        if not new:
            new = [p for p in sorted(after) if _is_expected_cube(
                p, stem, plot_type, orbital, operator)]
        if not new:
            if run.stalled:
                raise ToolError(
                    "orca_plot stopped responding to the keystroke script and "
                    "was aborted.\n%s\n"
                    "The menu numbering of ORCA %s probably differs from the "
                    "built-in map; the exact keys sent are listed below."
                    % (run.stall_reason,
                       ".".join(str(v) for v in self.version) if self.version
                       else "(version unknown)"), run)
            raise ToolError(
                "orca_plot did not produce a cube file.\n"
                "This usually means the .gbw is missing its companion "
                "'.densities'/'.densitiesinfo' files, or the requested "
                "density is not stored in this calculation.", run)
        cube = new[-1]
        run.outputs = [cube]

        if plot_type == "mo" and orbital is not None:
            _verify_orbital_cube(cube, orbital, operator, run)

        if output_name:
            target = os.path.join(workdir, output_name)
            if not qpaths.same_file(cube, target):
                shutil.move(qpaths.extended(cube), qpaths.extended(target))
                cube = target
                run.outputs = [cube]
        return cube, run

    def list_densities(self, gbw: str, workdir: str,
                       cancel: Optional[CancelToken] = None
                       ) -> Tuple[List[str], ToolRun]:
        """Ask orca_plot which densities this job actually stored.

        Feeds the diagnostics panel so the UI can say *why* spin density is
        unavailable instead of failing later.
        """
        m = self.menu
        staged_gbw, _ = stage_gbw(gbw, workdir)
        keys = [m.get("list_densities", 9), m["exit"]]
        run = run_process([self.exe, os.path.basename(staged_gbw), "-i"],
                          cwd=workdir, stdin_text=self._keys(keys),
                          timeout=min(self.timeout, 300.0), cancel=cancel)
        avail: List[str] = []
        for ln in run.stdout.splitlines():
            mm = re.match(r"\s*(\d+)\s*-\s+(.+?)\s+\.{3,}\s+\((\S+)\s*\)\s+"
                          r"(=>\s*AVAILABLE|-\s*NOT AVAILABLE)", ln)
            if mm and "NOT" not in mm.group(4):
                avail.append(mm.group(2).strip())
        return avail, run

    def probe_plot_types(self, gbw: str, workdir: str,
                         cancel: Optional[CancelToken] = None
                         ) -> Dict[str, bool]:
        """Availability map keyed by the names in :data:`ORCA_PLOT_TYPES`."""
        m = self.menu
        staged_gbw, _ = stage_gbw(gbw, workdir)
        keys = [m["type"], ORCA_PLOT_TYPES["mo"], m["exit"]]
        run = run_process([self.exe, os.path.basename(staged_gbw), "-i"],
                          cwd=workdir, stdin_text=self._keys(keys),
                          timeout=min(self.timeout, 300.0), cancel=cancel)
        out: Dict[str, bool] = {}
        name_map = {v: k for k, v in ORCA_PLOT_TYPES.items()}
        for ln in run.stdout.splitlines():
            mm = re.match(r"\s*(\d+)\s*-\s+(.+?)\s{2,}", ln)
            if not mm:
                continue
            idx = int(mm.group(1))
            if idx not in name_map:
                continue
            out[name_map[idx]] = ("NOT AVAILABLE" not in ln)
        out.setdefault("mo", True)
        return out


_DENSITY_NAME = re.compile(rb"[ -~]{4,}")


def available_densities(gbw_path: str) -> Optional[Sequence[str]]:
    """Suffixes of the densities stored beside a ``.gbw`` (``scfp``, ``scfr``…).

    ORCA 6 lists them as plain ASCII strings inside ``<stem>.densitiesinfo``,
    so this costs one small file read and needs no subprocess.  Returns
    ``None`` when the file is absent, which means "cannot tell" rather than
    "nothing available".

    This is what lets the add-on refuse a spin-density request against a
    closed-shell wavefunction *before* launching anything, instead of leaving
    ``orca_plot`` looping on input it will never receive.
    """
    info = os.path.splitext(qpaths.normalize(gbw_path))[0] + ".densitiesinfo"
    if not os.path.isfile(qpaths.extended(info)):
        return None
    try:
        with open(qpaths.extended(info), "rb") as fh:
            blob = fh.read(1 << 20)
    except OSError:
        return None
    out = []
    for match in _DENSITY_NAME.findall(blob):
        text = match.decode("ascii", "replace")
        if "." in text:
            suffix = text.rsplit(".", 1)[1].strip()
            if suffix and suffix.isalnum() and suffix not in out:
                out.append(suffix)
    return out


def _cubes_in(directory: str) -> List[str]:
    try:
        return [os.path.join(directory, f) for f in os.listdir(directory)
                if f.lower().endswith((".cube", ".cub"))]
    except OSError:
        return []


def _is_expected_cube(path: str, stem: str, plot_type: str,
                      orbital: Optional[int], operator: int) -> bool:
    name = os.path.basename(path).lower()
    if not name.startswith(stem.lower()):
        return False
    if plot_type == "mo" and orbital is not None:
        return (".mo%d%s." % (orbital, "b" if operator else "a")) in name
    return True


def _verify_orbital_cube(path: str, orbital: int, operator: int,
                         run: ToolRun) -> None:
    """Confirm the cube header names the orbital we asked for."""
    try:
        with open(qpaths.extended(path), "r", errors="replace") as fh:
            fh.readline()
            comment = fh.readline()
    except OSError:
        return
    m = re.search(r"[Mm]olecular orbital\s+(\d+)\s+of operator\s+(\d+)", comment)
    if not m:
        return
    got_mo, got_op = int(m.group(1)), int(m.group(2))
    if got_mo != int(orbital) or got_op != int(operator):
        raise ToolError(
            "orca_plot produced orbital %d (operator %d) but %d (operator %d) "
            "was requested. Refusing to use a cube of the wrong orbital.\n"
            "Cube header: %s" % (got_mo, got_op, orbital, operator,
                                 comment.strip()), run)


# ---------------------------------------------------------------------------
# Other ORCA utilities
# ---------------------------------------------------------------------------
def run_orca_2mkl(exe: str, gbw: str, workdir: str, molden: bool = True,
                  cancel: Optional[CancelToken] = None) -> Tuple[str, ToolRun]:
    """``orca_2mkl <stem> -molden`` -> ``<stem>.molden.input``."""
    staged, _ = stage_gbw(gbw, workdir)
    stem = os.path.splitext(os.path.basename(staged))[0]
    argv = [qpaths.normalize(exe), stem] + (["-molden"] if molden else [])
    run = run_process(argv, cwd=workdir, timeout=1800.0, cancel=cancel)
    out = os.path.join(workdir, stem + (".molden.input" if molden else ".mkl"))
    if not os.path.isfile(qpaths.extended(out)):
        raise ToolError("orca_2mkl did not produce '%s'." % os.path.basename(out), run)
    run.outputs = [out]
    return out, run


def run_orca_2aim(exe: str, gbw: str, workdir: str,
                  cancel: Optional[CancelToken] = None) -> Tuple[str, ToolRun]:
    """``orca_2aim <stem>`` -> ``<stem>.wfn`` (input for QTAIM analysis)."""
    staged, _ = stage_gbw(gbw, workdir)
    stem = os.path.splitext(os.path.basename(staged))[0]
    run = run_process([qpaths.normalize(exe), stem], cwd=workdir,
                      timeout=1800.0, cancel=cancel)
    for ext in (".wfn", ".wfx"):
        out = os.path.join(workdir, stem + ext)
        if os.path.isfile(qpaths.extended(out)):
            run.outputs = [out]
            return out, run
    raise ToolError("orca_2aim did not produce a .wfn/.wfx file.", run)


def run_orca_mapspc(exe: str, out_file: str, workdir: str,
                    spectrum: str = "ABS", fwhm_cm: float = 3000.0,
                    x_min: Optional[float] = None, x_max: Optional[float] = None,
                    n_points: int = 2000, unit: str = "",
                    cancel: Optional[CancelToken] = None
                    ) -> Tuple[List[str], ToolRun]:
    """``orca_mapspc <out> ABS -w<fwhm> -n<points> [-x0.. -x1..]``.

    Produces ``<out>.ABS.dat`` and ``<out>.ABS.stk`` beside a *copy* of the
    output file inside the work directory, never next to the original.
    """
    workdir = qpaths.ensure_directory(workdir)
    local = os.path.join(workdir, os.path.basename(out_file))
    if not qpaths.same_file(out_file, local):
        _copy_if_newer(out_file, local)
    argv = [qpaths.normalize(exe), os.path.basename(local), spectrum,
            "-w%g" % fwhm_cm, "-n%d" % int(n_points)]
    if unit:
        argv.append("-" + unit)
    if x_min is not None:
        argv.append("-x0%g" % x_min)
    if x_max is not None:
        argv.append("-x1%g" % x_max)
    run = run_process(argv, cwd=workdir, timeout=600.0, cancel=cancel)
    produced = [os.path.join(workdir, f) for f in os.listdir(workdir)
                if f.startswith(os.path.basename(local) + "." + spectrum)]
    if not produced:
        raise ToolError(
            "orca_mapspc produced no spectrum files. Check that '%s' contains "
            "an %s spectrum section." % (os.path.basename(out_file), spectrum),
            run)
    run.outputs = sorted(produced)
    return run.outputs, run


# ---------------------------------------------------------------------------
# Multiwfn
# ---------------------------------------------------------------------------
class Multiwfn:
    """Adapter driving Multiwfn through its menu with a keystroke script.

    Scripts are declared as data (one keystroke per element) so a version that
    renumbers a menu is fixed by editing a table, not the control flow.
    Comments in a user-supplied script are stripped before sending, because
    Multiwfn would treat them as menu input.
    """

    def __init__(self, exe: str, version: Optional[str] = None,
                 timeout: float = 7200.0, settings_dir: Optional[str] = None):
        self.exe = qpaths.normalize(exe)
        self.version = version
        self.timeout = timeout
        self.settings_dir = settings_dir or os.path.dirname(self.exe)

    def run_script(self, input_file: str, keys: Sequence[object], workdir: str,
                   expected: Sequence[str] = (),
                   cancel: Optional[CancelToken] = None,
                   on_line: Optional[Callable[[str], None]] = None,
                   copy_input: bool = True) -> ToolRun:
        workdir = qpaths.ensure_directory(workdir)
        target = input_file
        if copy_input:
            target = os.path.join(workdir, os.path.basename(input_file))
            if not qpaths.same_file(input_file, target):
                _copy_if_newer(input_file, target)
        # Multiwfn looks for settings.ini next to the executable or in cwd.
        ini = os.path.join(self.settings_dir, "settings.ini")
        local_ini = os.path.join(workdir, "settings.ini")
        if os.path.isfile(qpaths.extended(ini)) and \
                not os.path.isfile(qpaths.extended(local_ini)):
            try:
                shutil.copy2(qpaths.extended(ini), qpaths.extended(local_ini))
            except OSError:
                pass
        script = "\n".join(str(k) for k in keys) + "\n"
        run = run_process([self.exe, os.path.basename(target)], cwd=workdir,
                          stdin_text=script, timeout=self.timeout,
                          cancel=cancel, on_line=on_line)
        missing = [e for e in expected
                   if not os.path.isfile(qpaths.extended(os.path.join(workdir, e)))]
        if missing:
            raise ToolError(
                "Multiwfn finished but did not write: %s\n"
                "The menu numbers may differ in Multiwfn %s; check the "
                "keystroke script in the log below."
                % (", ".join(missing), self.version or "(unknown version)"), run)
        run.outputs = [os.path.join(workdir, e) for e in expected]
        return run

    # -- canned analyses --------------------------------------------------
    def qtaim_topology(self, wfn: str, workdir: str,
                       search_triangles: bool = True,
                       search_pyramids: bool = False,
                       export_paths: bool = True,
                       cancel: Optional[CancelToken] = None,
                       on_line: Optional[Callable[[str], None]] = None
                       ) -> ToolRun:
        """Topology analysis writing ``CPprop.txt`` (and optionally paths).

        Nuclear, bond, ring (and pyramid-centre cage) searches are all run so
        the Poincare-Hopf relation has a chance of closing; a bond-plus-nuclear
        search alone routinely misses ring and cage points.
        """
        keys: List[object] = [2, 2, 3]
        if search_triangles:
            keys.append(4)
        if search_pyramids:
            keys.append(5)
        expected = ["CPprop.txt"]
        if export_paths:
            keys += [8]              # generate paths connecting (3,-3)/(3,-1)
        keys += [7, 0]               # properties of all CPs -> CPprop.txt
        if export_paths:
            keys += [-5, 6, 0]       # export paths.pdb, back
            expected.append("paths.pdb")
        keys += [-10, "q"]
        try:
            return self.run_script(wfn, keys, workdir, expected=expected,
                                   cancel=cancel, on_line=on_line)
        except ToolError:
            if not export_paths:
                raise
            # Path export menus move between versions; the critical points are
            # what the figure needs, so retry without them rather than fail.
            keys = [2, 2, 3] + ([4] if search_triangles else []) + \
                ([5] if search_pyramids else []) + [7, 0, -10, "q"]
            run = self.run_script(wfn, keys, workdir, expected=["CPprop.txt"],
                                  cancel=cancel, on_line=on_line)
            run.stdout += ("\n[Quantum Chemistry Renderer] Bond-path export "
                           "was skipped: this Multiwfn build did not accept "
                           "the export menu sequence.\n")
            return run

    def nci_analysis(self, wfn: str, workdir: str, quality: int = 2,
                     cancel: Optional[CancelToken] = None,
                     on_line: Optional[Callable[[str], None]] = None) -> ToolRun:
        """NCI/RDG analysis writing ``func1.cub`` (sign(l2)rho) and
        ``func2.cub`` (RDG)."""
        keys = [20, 1, int(quality), 3, 0, 0, "q"]
        return self.run_script(wfn, keys, workdir,
                               expected=["func1.cub", "func2.cub"],
                               cancel=cancel, on_line=on_line)

    def cdft(self, wfn: str, workdir: str,
             cancel: Optional[CancelToken] = None,
             on_line: Optional[Callable[[str], None]] = None) -> ToolRun:
        """Conceptual-DFT module writing ``CDFT.txt``.

        Requires ``N.wfn``, ``N+1.wfn`` and ``N-1.wfn`` in the work directory.
        """
        keys = [22, 2, 0, "q"]
        return self.run_script(wfn, keys, workdir, expected=["CDFT.txt"],
                               cancel=cancel, on_line=on_line)

    def export_cube(self, wfn: str, workdir: str, function: int = 1,
                    quality: int = 2, output: str = "density.cub",
                    cancel: Optional[CancelToken] = None) -> ToolRun:
        """Main menu 5: calculate a real-space function on a grid and export."""
        keys = [5, int(function), int(quality), 2, output, 0, "q"]
        return self.run_script(wfn, keys, workdir, expected=[output],
                               cancel=cancel)


def strip_script_comments(text: str) -> List[str]:
    """Turn a commented keystroke script into the bare keys Multiwfn expects."""
    keys: List[str] = []
    for raw in (text or "").splitlines():
        line = raw.split("#", 1)[0].strip()
        if line:
            keys.append(line)
    return keys
