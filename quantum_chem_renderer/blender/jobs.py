"""Background job execution without freezing Blender.

The split is strict:

* **Worker thread** -- file parsing, numpy work, ``subprocess`` calls.  It may
  not touch ``bpy.data`` at all.
* **Main thread** (the modal operator's timer) -- everything that creates or
  modifies Blender data, driven by the result the worker returns.

That boundary is the reason long cube reads and Multiwfn runs keep the UI
responsive, and the reason the add-on does not crash: Blender's RNA is not
thread-safe, and violating this is the classic way to get a silent hard crash
rather than an exception.
"""

from __future__ import annotations

import queue
import threading
import time
import traceback
from typing import Any, Callable, Dict, List, Optional

import bpy

from ..qcr.tools import Cancelled, CancelToken
from . import state


class Progress:
    """Thread-safe progress reporter handed to the worker function."""

    def __init__(self):
        self._q: "queue.Queue[Any]" = queue.Queue()
        self.fraction = 0.0
        self.message = ""

    def report(self, fraction: Optional[float] = None, message: str = "") -> None:
        self._q.put(("progress", fraction, message))

    def log(self, message: str, level: str = "INFO") -> None:
        self._q.put(("log", level, message))

    def drain(self) -> List[Any]:
        out = []
        while True:
            try:
                out.append(self._q.get_nowait())
            except queue.Empty:
                break
        return out


class BackgroundJob:
    """One unit of off-thread work."""

    def __init__(self, label: str,
                 work: Callable[[Progress, CancelToken], Any],
                 finish: Optional[Callable[[Any], str]] = None,
                 on_error: Optional[Callable[[BaseException], None]] = None):
        self.label = label
        self.work = work
        self.finish = finish
        self.on_error = on_error
        self.progress = Progress()
        self.cancel = CancelToken()
        self.result: Any = None
        self.error: Optional[BaseException] = None
        self.traceback: str = ""
        self.done = threading.Event()
        self.started = 0.0
        self.finished = 0.0
        self._thread: Optional[threading.Thread] = None

    def start(self) -> None:
        self.started = time.time()

        def runner():
            try:
                self.result = self.work(self.progress, self.cancel)
            except BaseException as exc:          # noqa: BLE001 - reported to UI
                self.error = exc
                self.traceback = traceback.format_exc()
            finally:
                self.finished = time.time()
                self.done.set()

        self._thread = threading.Thread(target=runner, daemon=True,
                                        name="QCR-%s" % self.label)
        self._thread.start()

    @property
    def elapsed(self) -> float:
        end = self.finished or time.time()
        return end - self.started if self.started else 0.0

    def request_cancel(self) -> None:
        self.cancel.cancel()


class QCR_OT_run_job(bpy.types.Operator):
    """Modal driver for the currently queued background job."""

    bl_idname = "qcr.run_job"
    bl_label = "Run Background Job"
    bl_options = {"REGISTER", "INTERNAL"}

    _timer = None
    _job: Optional[BackgroundJob] = None

    @classmethod
    def poll(cls, context):
        return state.ACTIVE_JOB is not None

    def execute(self, context):
        return self.invoke(context, None)

    def invoke(self, context, event):
        job = state.ACTIVE_JOB
        if job is None:
            return {"CANCELLED"}
        self._job = job
        props = context.scene.qcr
        props.job_running = True
        props.job_label = job.label
        props.job_progress = 0.0
        props.last_error = ""
        state.log("INFO", "Started: %s" % job.label)
        job.start()
        wm = context.window_manager
        self._timer = wm.event_timer_add(0.15, window=context.window)
        wm.modal_handler_add(self)
        return {"RUNNING_MODAL"}

    def modal(self, context, event):
        job = self._job
        props = context.scene.qcr
        if job is None:
            return self._end(context, {"CANCELLED"})

        if event.type == "ESC":
            job.request_cancel()
            state.log("WARNING", "Cancellation requested for '%s'." % job.label)
            props.job_label = job.label + " (cancelling...)"
            return {"RUNNING_MODAL"}

        if event.type != "TIMER":
            return {"PASS_THROUGH"}

        for item in job.progress.drain():
            if item[0] == "progress":
                if item[1] is not None:
                    props.job_progress = max(0.0, min(1.0, float(item[1])))
                if item[2]:
                    props.job_label = "%s -- %s" % (job.label, item[2])
            else:
                state.log(item[1], item[2])
        _redraw()

        if not job.done.is_set():
            return {"RUNNING_MODAL"}

        # -- worker finished; everything below runs on the main thread ----
        if job.error is not None:
            if isinstance(job.error, Cancelled):
                state.log("WARNING", "Cancelled: %s" % job.label)
                self.report({"WARNING"}, "Cancelled.")
            else:
                msg = str(job.error) or job.error.__class__.__name__
                props.last_error = msg
                state.log("ERROR", "%s failed: %s" % (job.label, msg))
                for line in job.traceback.strip().splitlines()[-6:]:
                    state.log("ERROR", "  " + line)
                self.report({"ERROR"}, msg[:400])
                if job.on_error is not None:
                    try:
                        job.on_error(job.error)
                    except Exception:
                        pass
            return self._end(context, {"CANCELLED"})

        message = ""
        if job.finish is not None:
            try:
                message = job.finish(job.result) or ""
            except BaseException as exc:          # noqa: BLE001
                props.last_error = str(exc)
                state.log("ERROR", "%s: building the scene failed: %s"
                          % (job.label, exc))
                for line in traceback.format_exc().strip().splitlines()[-8:]:
                    state.log("ERROR", "  " + line)
                self.report({"ERROR"}, str(exc)[:400])
                return self._end(context, {"CANCELLED"})

        state.log("INFO", "Finished: %s (%.1f s)" % (job.label, job.elapsed))
        if message:
            self.report({"INFO"}, message[:400])
        return self._end(context, {"FINISHED"})

    def _end(self, context, result):
        wm = context.window_manager
        if self._timer is not None:
            wm.event_timer_remove(self._timer)
            self._timer = None
        props = context.scene.qcr
        props.job_running = False
        props.job_progress = 0.0
        props.job_label = ""
        state.ACTIVE_JOB = None
        self._job = None
        _redraw()
        return result


class QCR_OT_cancel_job(bpy.types.Operator):
    bl_idname = "qcr.cancel_job"
    bl_label = "Cancel"
    bl_description = "Ask the running job to stop at the next safe point"
    bl_options = {"REGISTER", "INTERNAL"}

    @classmethod
    def poll(cls, context):
        return state.ACTIVE_JOB is not None

    def execute(self, context):
        job = state.ACTIVE_JOB
        if job is not None:
            job.request_cancel()
            self.report({"INFO"}, "Cancelling '%s'..." % job.label)
        return {"FINISHED"}


def submit(context, label: str,
           work: Callable[[Progress, CancelToken], Any],
           finish: Optional[Callable[[Any], str]] = None,
           on_error: Optional[Callable[[BaseException], None]] = None) -> bool:
    """Queue a job and start the modal driver.

    Returns False if another job is already running -- jobs are deliberately
    serialised, because they share the cache directory and the work folder.
    """
    if state.ACTIVE_JOB is not None:
        return False
    state.ACTIVE_JOB = BackgroundJob(label, work, finish, on_error)
    bpy.ops.qcr.run_job("INVOKE_DEFAULT")
    return True


def run_blocking(label: str, work: Callable[[Progress, CancelToken], Any]) -> Any:
    """Run a job synchronously.

    Used in ``--background`` mode, where modal operators never receive timer
    events, so the asynchronous path would hang forever.
    """
    progress = Progress()
    cancel = CancelToken()
    state.log("INFO", "Started (blocking): %s" % label)
    result = work(progress, cancel)
    for item in progress.drain():
        if item[0] == "log":
            state.log(item[1], item[2])
    state.log("INFO", "Finished: %s" % label)
    return result


def is_background() -> bool:
    return bool(bpy.app.background)


def _redraw() -> None:
    screen = getattr(bpy.context, "screen", None)
    if screen is None:
        return
    for area in screen.areas:
        if area.type in {"VIEW_3D", "PROPERTIES"}:
            area.tag_redraw()


CLASSES = (QCR_OT_run_job, QCR_OT_cancel_job)
