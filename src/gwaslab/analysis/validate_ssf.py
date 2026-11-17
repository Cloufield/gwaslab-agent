"""Validate a written SSF file with the gwas-ssf CLI, falling back to the built-in validator."""


def validate_ssf_output(output_file, gwas_ssf_path=None, *, log, verbose=True):
    """Validate an SSF output file written by ``Sumstats.to_format(fmt="ssf")``.

    Tries the ``gwas-ssf validate`` CLI first and falls back to the built-in
    validator when the CLI is missing, crashes or reports an invalid file.
    Results are written to the log; nothing is raised.

Parameters
----------
output_file : str
    Path of the SSF file to validate.
gwas_ssf_path : str, optional
    Path to the ``gwas-ssf`` executable.
log : gwaslab.Log, default Log()
    Logging object.
verbose : bool, default True
    Print progress messages.

Returns
-------
None
"""
    try:
        import os
        from gwaslab.common.errors import DependencyError
        from gwaslab.common.process import run_process
        from pathlib import Path
        
        output_path = Path(output_file)
        if not output_path.exists():
            log.write(f"Output file not found for validation: {output_file}", verbose=verbose)
            return
        
        log.write("Validating SSF format output...", verbose=verbose)
        
        # Try to use gwas-ssf CLI first
        if gwas_ssf_path:
            # Use user-specified path
            gwas_ssf_paths = [gwas_ssf_path]
        else:
            # Default: try system PATH
            gwas_ssf_paths = ["gwas-ssf"]
        
        cli_validation_passed = False
        cli_was_invoked = False
        for cli_path in gwas_ssf_paths:
            if os.path.exists(cli_path) or cli_path == "gwas-ssf":
                try:
                    result = run_process([cli_path, "validate", str(output_path)], timeout=120, merge_stderr=False)
                except DependencyError:
                    continue
                if result.timed_out:
                    continue
                cli_was_invoked = True
                cli_validation_passed = result.ok and "Traceback" not in result.stderr
                if cli_validation_passed:
                    log.write("✓ SSF validation successful (via gwas-ssf CLI)", verbose=verbose)
                    if result.output.strip():
                        log.write(result.output.strip(), verbose=verbose)
                else:
                    log.warning("✗ SSF validation failed (via gwas-ssf CLI)", verbose=verbose)
                    if result.output.strip():
                        log.warning(result.tail(), verbose=verbose)
                break

        # Fallback when CLI missing, crashed (Traceback), or reported invalid file
        if not cli_validation_passed:
            try:
                from gwaslab.extension.gwas_sumstats_tools.validate_ssf import validate_ssf_file

                if cli_was_invoked:
                    log.write(
                        "Falling back to built-in SSF validator (CLI error or non-zero exit)...",
                        verbose=verbose,
                    )
                else:
                    log.write(
                        "Using built-in SSF validator (gwas-ssf CLI not available)...",
                        verbose=verbose,
                    )
                is_valid, message, errors = validate_ssf_file(
                    filename=output_path,
                    log=log,
                    verbose=verbose,
                    minimum_rows=100_000,
                    pval_zero=False
                )
                
                if is_valid:
                    log.write(f"✓ SSF validation successful: {message}", verbose=verbose)
                else:
                    log.warning(f"✗ SSF validation failed: {message}", verbose=verbose)
                    if errors:
                        for error in errors[:10]:  # Show first 10 errors
                            log.warning(f"  - {error}", verbose=verbose)
                        if len(errors) > 10:
                            log.warning(f"  ... and {len(errors) - 10} more errors", verbose=verbose)
            except ImportError as e:
                log.write(f"Warning: SSF validation not available (CLI and built-in validator both unavailable): {e}", verbose=verbose)
            except Exception as e:  # noqa: BLE001 — validation never fails the save; problems are logged
                log.warning(f"Error during SSF validation: {e}", verbose=verbose)
                
    except Exception as e:  # noqa: BLE001 — validation never fails the save; problems are logged
        log.warning(f"Error during SSF validation: {e}", verbose=verbose)
