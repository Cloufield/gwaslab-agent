"""Report GWAS-SSF validation after exporting a file."""

from pathlib import Path

from gwaslab_agent.common.errors import DependencyError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import run_process
from gwaslab_agent.extension.gwas_sumstats_tools.validate_ssf import validate_ssf_file


def validate_ssf_output(output_file: Path, gwas_ssf_path: Path | None = None, *, log: Log) -> None:
    """Log the result of the built-in validator or an explicitly selected CLI."""
    try:
        if gwas_ssf_path is not None:
            _validate_with_cli(output_file, gwas_ssf_path, log)
            return

        valid, message, errors = validate_ssf_file(output_file, log=log)
        if valid:
            log.write(f"GWAS-SSF validation passed: {message}")
        else:
            log.warning(f"GWAS-SSF validation failed: {message}")
            for error in errors or []:
                if error != message:
                    log.warning(f"  - {error}")
    except Exception as exc:  # noqa: BLE001 — the save has already published the files
        log.warning(f"GWAS-SSF validation could not run: {exc}")


def _validate_with_cli(output_file: Path, cli: Path, log: Log) -> None:
    try:
        result = run_process([str(cli), "validate", str(output_file)], timeout=120, merge_stderr=False)
    except (DependencyError, OSError) as exc:
        log.warning(f"Official GWAS-SSF validation could not run: {exc}")
        return
    if result.timed_out:
        log.warning("Official GWAS-SSF validation timed out")
    elif result.ok:
        log.write("Official GWAS-SSF validation passed")
        if result.output.strip():
            log.write(result.output.strip())
    elif any(line.strip() == "Validation status: False" for line in result.output.splitlines()):
        log.warning("Official GWAS-SSF validation rejected the file")
        log.warning(result.tail())
    else:
        log.warning("Official GWAS-SSF validator failed to run")
        if result.output or result.stderr:
            log.warning(result.tail())
