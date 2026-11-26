"""L0 common: ``Log``, the run log every op writes to (ARCHITECTURE.md §5.4).

A ``Log`` keeps one list of records. Each record is a dict with ``time`` (``None`` for a
continuation without a timestamp), ``level`` (``info``, ``warning``, ``error``),
``message``, ``end``, ``step`` (the step index stamped by ``@op``, else ``None``), ``op``
(the innermost op running) and ``depth`` (sections open). ``log_text`` is rendered from
the records on demand, indented two spaces per open section.

Start and finish lines are written only by :meth:`Log.section`: ``@op`` opens one per op
call, and a composite op opens one per sub-step it runs.

Where shown records go is set on the ``Log`` (``sink``), else by the innermost
:func:`log_to` block, else ``sys.stdout``. Callers never redirect stdout.

The message helpers (variants removed, column added or changed, sub-step run or skipped,
shape) write a line and
also append a structured event to ``events``; ``@op`` moves the events of a call into its
step record (§4.9). Nothing parses the rendered text.
"""
from __future__ import annotations

import contextlib
import contextvars
import sys
import time
from typing import Any, Dict, Iterator, List, Optional, TextIO

LEVELS = ("info", "warning", "error")
_PREFIX = {"info": "", "warning": "#WARNING! ", "error": "#ERROR! "}
_SINK: contextvars.ContextVar[Optional[TextIO]] = contextvars.ContextVar("gwaslab_log_sink", default=None)
_DEPTH: contextvars.ContextVar[int] = contextvars.ContextVar("gwaslab_log_depth", default=0)
_OP: contextvars.ContextVar[Optional[str]] = contextvars.ContextVar("gwaslab_log_op", default=None)


@contextlib.contextmanager
def log_to(stream: TextIO) -> Iterator[TextIO]:
    """Send the shown records of every ``Log`` without its own sink to ``stream`` in this block."""
    token = _SINK.set(stream)
    try:
        yield stream
    finally:
        _SINK.reset(token)


def _now() -> str:
    return time.strftime("%Y/%m/%d %H:%M:%S")


def _render(record: Dict[str, Any]) -> str:
    if not record.get("time"):  # continuation of the previous line
        return record["message"] + record.get("end", "\n")
    return record["time"] + " " + "  " * record.get("depth", 0) + record["message"] + record.get("end", "\n")


class Section:
    """An open section; ``detail`` is appended to its finish line."""

    def __init__(self, title: str) -> None:
        self.title = title
        self.detail = ""


class Log:
    """The run log of one object or one call.

    Parameters
    ----------
    verbose : bool
        Show ``info`` records. ``warning`` and ``error`` records are always shown.
    sink : file-like, optional
        Where shown records are written; see the module docstring.
    """

    def __init__(self, verbose: bool = True, sink: Optional[TextIO] = None) -> None:
        self.records: List[Dict[str, Any]] = []
        self.events: List[Dict[str, Any]] = []
        self.verbose = verbose
        self.sink = sink
        self.step: Optional[int] = None
        self._muted = 0
        self._last_shape: Optional[tuple] = None

    @property
    def stream(self) -> TextIO:
        """The effective destination for this log in the current context."""
        return self.sink or _SINK.get() or sys.stdout

    # ------------------------------------------------------------------ records
    def _emit(self, level: str, message: tuple, end: str, show_time: bool, verbose: bool) -> None:
        record = {
            "time": _now() if show_time else None,
            "level": level,
            "message": _PREFIX[level] + " ".join(map(str, message)),
            "end": end,
            "step": self.step,
            "op": _OP.get(),
            "depth": _DEPTH.get(),
        }
        self.records.append(record)
        if level != "info" or (verbose and self.shows_info):
            self.stream.write(_render(record))

    def write(self, *message: Any, end: str = "\n", show_time: bool = True, verbose: bool = True) -> None:
        """Record an ``info`` line; shown when ``verbose`` and the log is verbose and not muted."""
        self._emit("info", message, end, show_time, verbose)

    def warning(self, *message: Any, end: str = "\n", show_time: bool = True, verbose: bool = True) -> None:
        """Record a ``warning`` line (always shown; ``verbose`` is accepted and ignored)."""
        self._emit("warning", message, end, show_time, verbose)

    def error(self, *message: Any, end: str = "\n", show_time: bool = True, verbose: bool = True) -> None:
        """Record an ``error`` line (always shown; ``verbose`` is accepted and ignored)."""
        self._emit("error", message, end, show_time, verbose)

    @property
    def shows_info(self) -> bool:
        """True when ``info`` records are shown now (the log is verbose and not muted)."""
        return self.verbose and not self._muted

    @contextlib.contextmanager
    def muted(self) -> Iterator["Log"]:
        """Keep ``info`` records in this block but do not show them."""
        self._muted += 1
        try:
            yield self
        finally:
            self._muted -= 1

    def muted_if(self, flag: bool) -> contextlib.AbstractContextManager:
        """``muted()`` when ``flag``, else a no-op context (for an L4 entry point's ``verbose=False``)."""
        return self.muted() if flag else contextlib.nullcontext(self)

    @contextlib.contextmanager
    def section(self, title: str, *, op: Optional[str] = None, version: Optional[str] = None,
                verbose: bool = True) -> Iterator[Section]:
        """Write ``Start <title> ...``, indent what is written inside, then ``Finished <name> in <s>``.

        ``op`` names the op running inside (stamped on records and events) and is the
        ``<name>`` of the finish line; otherwise ``<name>`` is ``title``. Set
        ``Section.detail`` to add to the finish line. An exception writes ``Failed <name>``
        and propagates.
        """
        name = op or title
        self.write(f"Start {title} ..." + (f" ({version})" if version else ""), verbose=verbose)
        handle = Section(title)
        started = time.perf_counter()
        depth = _DEPTH.set(_DEPTH.get() + 1)
        current = _OP.set(op) if op else None
        try:
            yield handle
        except BaseException as exc:
            _DEPTH.reset(depth)
            depth = None
            self.error(f"Failed {name} after {time.perf_counter() - started:.3f}s: {type(exc).__name__}")
            raise
        finally:
            if depth is not None:
                _DEPTH.reset(depth)
            if current is not None:
                _OP.reset(current)
        detail = f": {handle.detail}" if handle.detail else ""
        self.write(f"Finished {name} in {time.perf_counter() - started:.3f}s{detail}", verbose=verbose)

    # ------------------------------------------------------------------ reading
    @property
    def log_text(self) -> str:
        """The records rendered as text."""
        return "".join(_render(r) for r in self.records)

    def text_since(self, start: int) -> str:
        """The records from ``records[start]`` on, rendered as text (``start = len(log.records)``)."""
        return "".join(_render(r) for r in self.records[start:])

    def for_step(self, index: int) -> str:
        """The records written during step ``index`` (§4.9), rendered as text."""
        return "".join(_render(r) for r in self.records if r.get("step") == index)

    def show(self) -> None:
        """Write the whole log to the sink."""
        (self.sink or _SINK.get() or sys.stdout).write(self.log_text)

    def save(self, path: str, verbose: bool = True) -> None:
        """Write the rendered log to ``path``."""
        self.write(" -Save log file to : ", path, verbose=verbose)
        with open(path, "w") as f:
            f.write(self.log_text)

    def combine(self, log: "Log", pre: bool = True) -> None:
        """Add the records and events of ``log`` before (``pre``) or after this log's own."""
        if pre:
            self.records = log.records + self.records
            self.events = log.events + self.events
        else:
            self.records = self.records + log.records
            self.events = self.events + log.events

    # ------------------------------------------------------------------ pickling
    def __getstate__(self) -> Dict[str, Any]:
        state = dict(self.__dict__)
        state["sink"] = None  # streams do not pickle
        state["_muted"] = 0
        return state

    def __setstate__(self, state: Dict[str, Any]) -> None:
        if "records" not in state:  # before v5: log_text (+ log_entries)
            state = _legacy_state(state)
        self.__init__()
        self.__dict__.update(state)

    # ------------------------------------------------------------------ message helpers
    def _event(self, kind: str, **fields: Any) -> None:
        self.events.append({"kind": kind, "step": self.step, "op": _OP.get(), **fields})

    def log_variants_removed(self, count: int, reason: Optional[str] = None, verbose: bool = True, indent: int = 0,
                             message: Optional[str] = None) -> None:
        """Record variants removed (with an optional reason); emits a ``rows_removed`` event.

        ``message`` replaces the default log line (the event is the same)."""
        what = f"Removed variants {reason}" if reason else "Removed variants"
        self.write(message if message is not None else f"{' ' * 2 * indent} -{what}: {count}", verbose=verbose)
        self._event("rows_removed", n=int(count), reason=reason)

    def log_substep(self, name: str, ran: bool, reason: Optional[str] = None, verbose: bool = True) -> None:
        """Record whether a composite op ran sub-step ``name``; a skip writes a line. Emits ``substep``."""
        if not ran:
            self.write(f" -Skipped {name}" + (f": {reason}" if reason else ""), verbose=verbose)
        self._event("substep", name=name, ran=bool(ran), reason=reason)

    def log_column_added(self, column_name: str, verbose: bool = True, indent: int = 0) -> None:
        """Record a column added; emits a ``column_added`` event."""
        self.write(f"{' ' * 2 * indent} -Added column: {column_name}", verbose=verbose)
        self._event("column_added", column=str(column_name))

    def log_datatype_change(self, column: str, from_dtype: str, to_dtype: str, success: bool = True,
                            status: Optional[str] = None, verbose: bool = True, indent: int = 0) -> None:
        """Record a dtype conversion (``status``: attempt, success, failed); a success emits ``column_changed``."""
        pad = " " * 2 * indent
        status = status or ("success" if success else "failed")
        if status == "attempt":
            self.write(f"{pad} -Trying to convert datatype for {column}: {from_dtype} -> {to_dtype}...", verbose=verbose)
        elif status == "success":
            self.write(f"{pad} -Converted datatype for {column}: {from_dtype} -> {to_dtype}", verbose=verbose)
            self._event("column_changed", column=str(column), dtype=[str(from_dtype), str(to_dtype)])
        elif status == "failed":
            self.write(f"{pad} -Failed to convert datatype for {column}: {from_dtype} -> {to_dtype}", verbose=verbose)
        else:
            self.write(f"{pad} -Datatype conversion for {column}: {from_dtype} -> {to_dtype} ({status})", verbose=verbose)

    def log_dataframe_shape(self, sumstats: Any, verbose: bool = True, indent: int = 0) -> None:
        """Record the table's shape and memory, unless both are unchanged since the last call."""
        try:
            shape = (len(sumstats), len(sumstats.columns))
            memory_mb = sumstats.memory_usage().sum() / 1024 / 1024
        except (AttributeError, TypeError):
            self.warning("Error: cannot get Dataframe shape...")
            return
        key = (shape, round(memory_mb, 2))
        if key == self._last_shape:
            return
        self._last_shape = key
        self.write(f"{' ' * 2 * indent} -Current Dataframe shape : {shape[0]} x {shape[1]} ; "
                   f"Memory usage: {memory_mb:.2f} MB", verbose=verbose)


_STAMP = len("2024/01/01 00:00:00")


def _legacy_state(state: Dict[str, Any]) -> Dict[str, Any]:
    """Turn a pre-v5 pickled ``Log`` (``log_text``, ``log_entries``) into records."""
    import re

    stamped = re.compile(r"^\d{4}/\d\d/\d\d \d\d:\d\d:\d\d ")
    records = []
    for line in str(state.get("log_text", "")).splitlines():
        has_time = bool(stamped.match(line))
        message = line[_STAMP + 1:] if has_time else line
        level = "warning" if message.startswith("#WARNING!") else "error" if message.startswith("#ERROR!") else "info"
        records.append({"time": line[:_STAMP] if has_time else None, "level": level,
                        "message": message, "end": "\n", "step": None, "op": None, "depth": 0})
    kept = {k: v for k, v in state.items() if k not in ("log_text", "log_entries", "_sumstats_obj")}
    return {**kept, "records": records}
