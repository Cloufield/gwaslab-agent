"""L0 common: GWASLab exception types and CLI exit codes (ARCHITECTURE.md §4.5)."""

from __future__ import annotations

from typing import Optional


class GwaslabError(Exception):
    """Base class of every error GWASLab raises on purpose.

    Parameters
    ----------
    message : str
        What went wrong, in one sentence.
    hint_op : str, optional
        ``<group>.<op>`` that fixes the problem.
    hint_command : str, optional
        Full CLI command that fixes the problem.
    """

    exit_code = 1

    def __init__(self, message: str, *, hint_op: Optional[str] = None, hint_command: Optional[str] = None) -> None:
        super().__init__(message)
        self.message = message
        self.hint_op = hint_op
        self.hint_command = hint_command

    def to_dict(self) -> dict:
        """Return the error as the ``error`` object of the CLI result."""
        out: dict = {"type": type(self).__name__, "message": self.message}
        if self.hint_op or self.hint_command:
            out["hint"] = {"op": self.hint_op, "command": self.hint_command}
        return out


class UsageError(GwaslabError):
    """Bad command, unknown op, invalid parameter, or wrong number of studies."""

    exit_code = 2


class InputError(GwaslabError):
    """Missing or unreadable input, wrong format, or a missing required column."""

    exit_code = 3


class DependencyError(GwaslabError):
    """Missing external tool, optional package, reference file or network."""

    exit_code = 4


class OpError(GwaslabError):
    """The op failed on valid input."""

    exit_code = 5


EXIT_OK = 0
EXIT_BUG = 1
