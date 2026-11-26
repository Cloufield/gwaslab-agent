"""L0 common: the one door to external programs (ARCHITECTURE.md §3 Ownership, rule 3).

Every PLINK, bcftools, MAGMA, Rscript, ... call goes through :func:`run_process` (or :func:`stream_process` for
output read as it is produced); no other module imports ``subprocess``. A string runs through
the shell (scripts, pipes, redirects); a list runs the program directly.

A missing program raises :class:`~gwaslab_agent.common.errors.DependencyError` (CLI exit code 4);
a failing one returns a result with ``ok`` false, or raises
:class:`~gwaslab_agent.common.errors.OpError` with ``check=True``.
"""

from __future__ import annotations

import os
import shlex
import subprocess
import time
from contextlib import contextmanager
from dataclasses import dataclass
from typing import IO, Iterator, Mapping, Optional, Sequence, Union

from gwaslab_agent.common.errors import DependencyError, OpError

Args = Union[str, Sequence[str]]
#: Exit code of a shell that could not find the program.
NOT_FOUND = 127
#: Lines of output kept in the message of a failure.
TAIL_LINES = 20


@dataclass
class ProcessResult:
    """Outcome of one external program run."""

    command: str
    returncode: int
    output: str  # standard output, with standard error interleaved unless ``merge_stderr=False``
    seconds: float
    timed_out: bool = False
    stderr: str = ""  # standard error when kept apart (``merge_stderr=False``)

    @property
    def ok(self) -> bool:
        return self.returncode == 0 and not self.timed_out

    def tail(self, n: int = TAIL_LINES) -> str:
        """Last ``n`` lines of the output and standard error (for error messages)."""
        return "\n".join((self.output + self.stderr).strip().splitlines()[-n:])


def _command(args: Args) -> str:
    return args if isinstance(args, str) else shlex.join(str(a) for a in args)


def _program(args: Args) -> str:
    if isinstance(args, str):
        parts = args.split()
        return parts[0] if parts else ""
    return str(args[0]) if len(args) else ""


def _missing(args: Args, detail: str = "") -> DependencyError:
    tool = os.path.basename(_program(args)) or "unknown"
    return DependencyError(f"external tool not found: {tool}{f' ({detail})' if detail else ''}",
                           hint_command=f"install {tool} and put it on PATH")


def run_process(
    args: Args,
    *,
    cwd: Optional[str] = None,
    timeout: Optional[float] = None,
    env: Optional[Mapping[str, str]] = None,
    stdout_path: Optional[str] = None,
    merge_stderr: bool = True,
    check: bool = False,
) -> ProcessResult:
    """Run an external program and wait for it.

    Parameters
    ----------
    args : str or sequence of str
        A shell command line (str) or the program and its arguments (list, no shell).
    cwd : str, optional
        Working directory.
    timeout : float, optional
        Seconds before the program is stopped; the result then has ``timed_out`` set.
    env : mapping, optional
        Extra environment variables on top of the current environment.
    stdout_path : str, optional
        Write standard output to this file instead of capturing it.
    merge_stderr : bool
        Interleave standard error with standard output (as a terminal shows it); when false,
        standard error is kept in ``ProcessResult.stderr``.
    check : bool
        Raise :class:`OpError` when the program fails or times out.

    Returns
    -------
    ProcessResult

    Raises
    ------
    DependencyError
        The program does not exist (list form), or the shell reports it missing with ``check``.
    OpError
        ``check`` is set and the program failed or timed out.
    """
    command = _command(args)
    full_env = {**os.environ, **env} if env else None
    stderr = subprocess.STDOUT if merge_stderr else subprocess.PIPE
    start = time.time()
    out_file: Optional[IO[str]] = open(stdout_path, "w") if stdout_path else None
    try:
        proc = subprocess.run(args, shell=isinstance(args, str), cwd=cwd, env=full_env, text=True,
                              stdout=out_file if out_file else subprocess.PIPE, stderr=stderr,
                              timeout=timeout, check=False)
        result = ProcessResult(command, proc.returncode, proc.stdout or "", time.time() - start,
                               stderr=proc.stderr or "")
    except FileNotFoundError as exc:
        raise _missing(args, str(exc)) from exc
    except subprocess.TimeoutExpired as exc:
        partial = exc.output.decode() if isinstance(exc.output, bytes) else (exc.output or "")
        result = ProcessResult(command, -1, partial + f"\ntimed out after {timeout}s", time.time() - start,
                               timed_out=True)
    finally:
        if out_file:
            out_file.close()
    if check and not result.ok:
        if result.returncode == NOT_FOUND:
            raise _missing(args, result.tail(3))
        why = f"timed out after {timeout}s" if result.timed_out else f"exit code {result.returncode}"
        raise OpError(f"{_program(args)} failed ({why}): {command}\n{result.tail()}")
    return result


@contextmanager
def stream_process(args: Args, *, cwd: Optional[str] = None, bufsize: int = -1) -> Iterator[IO[str]]:
    """Run a program and yield its standard output as a text stream while it runs.

    The program is waited for when the block ends; a non-zero exit raises :class:`OpError`
    with its standard error.

    Examples
    --------
    >>> with stream_process(["bcftools", "query", "-f", "%POS\\n", "x.vcf.gz"]) as out:  # doctest: +SKIP
    ...     df = pd.read_csv(out, sep="\\t", header=None)
    """
    try:
        proc = subprocess.Popen(args, shell=isinstance(args, str), cwd=cwd, text=True, bufsize=bufsize,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    except FileNotFoundError as exc:
        raise _missing(args, str(exc)) from exc
    try:
        yield proc.stdout
    except BaseException:
        proc.kill()
        proc.wait()
        raise
    proc.stdout.close()
    err = proc.stderr.read()
    proc.stderr.close()
    if proc.wait() != 0:
        if proc.returncode == NOT_FOUND:
            raise _missing(args, err.strip()[-500:])
        raise OpError(f"{_program(args)} failed (exit code {proc.returncode}): {_command(args)}\n{err.strip()[-2000:]}")
