#!/usr/bin/env bash
# =============================================================================
# 08_utility.sh — Discovery, configuration and reference commands
# =============================================================================
#   gwaslab version
#   gwaslab list ops|pipelines|formats|refs
#   gwaslab describe <group>.<op> | <pipeline>
#   gwaslab config get-default-directory | set-default-directory
#   gwaslab reference get-path | check-format | check-available-ref | download-ref | download-sumstats ...
#
# Every command prints one JSON object on stdout (pipe it to `jq` or `python -m json.tool`).
#
# Usage:
#   bash 08_utility.sh
#
# Requires:
#   pip install gwaslab; network for update-formatbook and download-sumstats
# =============================================================================

set -euo pipefail

OUT="output/08_utility"
mkdir -p "$OUT"

echo "=== Installed version ==="
gwaslab version

echo ""
echo "=== Ops, pipelines and formats ==="
gwaslab list ops > "$OUT/ops.json"
gwaslab list pipelines
gwaslab list formats

echo ""
echo "=== Schema of one op and of one pipeline ==="
gwaslab describe qc.basic_check
gwaslab describe qc-standard

echo ""
echo "=== Usage of one op (human-readable, on stderr) ==="
gwaslab qc basic-check --help

echo ""
echo "=== Data directory ==="
gwaslab config get-default-directory

echo ""
echo "=== Resolve the path of a reference keyword (false when not downloaded) ==="
gwaslab reference get-path --name hg19_fa
gwaslab reference get-path --name hg38_fa

echo ""
echo "=== Column mapping of a format ==="
gwaslab reference check-format --path ssf

echo ""
echo "=== Reference keywords: catalog and downloaded files ==="
gwaslab reference check-available-ref > "$OUT/available_ref.json"
gwaslab list refs

echo ""
echo "=== Update the formatbook from upstream (network; non-fatal) ==="
gwaslab reference update-formatbook || true

echo ""
echo "=== Download sumstats from the GWAS Catalog (GCST90270926) ==="
gwaslab reference download-sumstats --accession GCST90270926 --directory "$OUT/"

echo ""
echo "Done."
