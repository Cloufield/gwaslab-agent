"""L2 harmonize: write reference run plans, compute profiles and reference file details to the log."""

from __future__ import annotations

from typing import Any

from gwaslab.common.formatting import format_bytes, format_duration


def write_reference_file_info(log: Any, info: Any, ref_type: str = "file", *, verbose: bool = True) -> None:
    """Write the reference path with size, index and storage profile."""
    path = getattr(info, "path", str(info))
    profile = getattr(info, "storage_profile", None)
    profile_label = info.profile_label() if hasattr(info, "profile_label") else str(profile)
    rec = getattr(info, "record_count", None)
    parts = [f" -Reference {ref_type}: {path}", f"({format_bytes(getattr(info, 'size_bytes', 0))}"]
    if getattr(info, "indexed", False):
        parts.append(", indexed")
    parts.append(f", {profile_label}")
    if rec is not None:
        parts.append(f", {rec:,} records")
    parts.append(")")
    log.write("".join(parts), verbose=verbose)


def write_compute_profile(log: Any, profile: Any, *, verbose: bool = True) -> None:
    """Write the number of cores, the speed tier and the clock speed."""
    tier = profile.tier_label() if hasattr(profile, "tier_label") else getattr(profile, "tier", "?")
    mhz = getattr(profile, "cpu_mhz", None)
    mhz_s = f", {mhz:.0f} MHz" if mhz else ""
    log.write(f" -Compute: {getattr(profile, 'logical_cores', '?')} logical cores, tier {tier}{mhz_s}", verbose=verbose)


def write_run_plan(log: Any, plan: Any, *, verbose: bool = True) -> None:
    """Write the plan's steps with time estimates and the total."""
    log.write(f" -Run plan ({getattr(plan, 'operation', 'reference run')}):", verbose=verbose)
    for i, step in enumerate(getattr(plan, "steps", []), 1):
        lo, hi = getattr(step, "estimate_seconds_low", 0), getattr(step, "estimate_seconds_high", 0)
        est = f"est. {format_duration(lo)}–{format_duration(hi)}"
        cal_note = " [calibrated]" if getattr(step, "calibrated", False) else ""
        log.write(f"  {i}. {getattr(step, 'name', 'step')} ({getattr(step, 'detail', '')}) — {est}{cal_note}",
                  verbose=verbose)
    lo = getattr(plan, "total_estimate_low", 0)
    hi = getattr(plan, "total_estimate_high", 0)
    note = "calibrated" if getattr(plan, "calibrated_from_n", 0) else "heuristic; ETA refines during run"
    log.write(f" -Total estimated: ~{format_duration(lo)}–{format_duration(hi)} ({note})", verbose=verbose)
