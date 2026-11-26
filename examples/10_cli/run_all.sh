#!/usr/bin/env bash
# =============================================================================
# run_all.sh — Run every example CLI script in order
# =============================================================================
# The scripts use the v5 grammar (ARCHITECTURE.md §4.3):
#   gwaslab <group> <op> --in s.gsf --out s.gsf ...    one op on a GSF file
#   gwaslab-agent run <pipeline> --in RAW --out-dir DIR       a built-in or YAML pipeline
#
# Usage (from anywhere):
#   bash examples/10_cli/run_all.sh
#   cd examples/10_cli && bash run_all.sh
#
# Network: 06_extract.sh queries the GWAS Catalog and 08_utility.sh downloads sumstats.
#   OFFLINE=1 bash run_all.sh     # 06 skips its GWAS Catalog steps; 08 is skipped
#
# Requires: pip install gwaslab-agent; python3 for build_ref_from_sumstats.py (02, 07);
#   bcftools on PATH for rsID assignment / strand inference (02, 07).
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

SCRIPTS=(
  01_basic_qc.sh
  02_harmonize.sh
  03_liftover.sh
  04_format_conversion.sh
  05_plot.sh
  06_extract.sh
  07_pipeline.sh
  09_variant_filters.sh
  10_fill.sh
)

if [[ "${OFFLINE:-}" != "1" ]]; then
  SCRIPTS+=(08_utility.sh)
else
  echo "OFFLINE=1 — skipping 08_utility.sh (network)"
fi

for s in "${SCRIPTS[@]}"; do
  echo ""
  echo "######################################################################"
  echo "# Running ${s}"
  echo "######################################################################"
  bash "./${s}"
done

echo ""
echo "######################################################################"
echo "# All selected scripts finished OK"
echo "######################################################################"
