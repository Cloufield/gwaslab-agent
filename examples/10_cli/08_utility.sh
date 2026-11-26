#!/usr/bin/env bash
# =============================================================================
# 08_utility.sh — Discovery, configuration and reference commands
# =============================================================================
#   gwaslab-agent version
#   gwaslab-agent list ops|pipelines|formats|refs
#   gwaslab-agent describe <group>.<op> | <pipeline>
#   gwaslab-agent config get-default-directory | set-default-directory
#   gwaslab-agent reference get-path | check-format | check-available-ref | download-ref | download-sumstats ...
#
# Every command prints one JSON object on stdout (pipe it to `jq` or `python -m json.tool`).
#
# Usage:
#   bash 08_utility.sh
#
# Requires:
#   pip install gwaslab-agent; network for update-formatbook and download-sumstats
# =============================================================================

set -euo pipefail

OUT="output/08_utility"
mkdir -p "$OUT"

echo "=== Installed version ==="
gwaslab-agent version

echo ""
echo "=== Ops, pipelines and formats ==="
gwaslab-agent list ops > "$OUT/ops.json"
gwaslab-agent list pipelines
gwaslab-agent list formats

echo ""
echo "=== Schema of one op and of one pipeline ==="
gwaslab-agent describe qc.basic_check
gwaslab-agent describe qc-standard

echo ""
echo "=== Usage of one op (human-readable, on stderr) ==="
gwaslab-agent qc basic-check --help

echo ""
echo "=== Data directory ==="
gwaslab-agent config get-default-directory

echo ""
echo "=== Resolve the path of a reference keyword (false when not downloaded) ==="
gwaslab-agent reference get-path --name hg19_fa
gwaslab-agent reference get-path --name hg38_fa

echo ""
echo "=== Column mapping of a format ==="
gwaslab-agent reference check-format --path ssf

echo ""
echo "=== Reference keywords: catalog and downloaded files ==="
gwaslab-agent reference check-available-ref > "$OUT/available_ref.json"
gwaslab-agent list refs

echo ""
echo "=== Update the formatbook from upstream (network; non-fatal) ==="
gwaslab-agent reference update-formatbook || true

echo ""
echo "=== Download sumstats from the GWAS Catalog (GCST90270926) ==="
gwaslab-agent reference download-sumstats --accession GCST90270926 --directory "$OUT/"

echo ""
echo "Done."
