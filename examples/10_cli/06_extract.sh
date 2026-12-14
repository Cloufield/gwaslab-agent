#!/usr/bin/env bash
# =============================================================================
# 06_extract.sh — Extract lead / novel variants
# =============================================================================
# Lead variants by distance clumping, and novel loci compared with a known-loci table
# or with the GWAS Catalog.
#
#   gwaslab-agent ops get-lead --in s.gsf [--sig-level P] [--window-kb KB] --out leads.tsv
#   gwaslab-agent analysis get-novel --in s.gsf --known-path known.tsv | --efo EFO... --out novel.tsv
#   gwaslab-agent run lead-and-novel --in RAW --set known_path=known.tsv --out-dir DIR
#
# Usage:
#   bash 06_extract.sh
#
# Requires:
#   pip install gwaslab-agent
#   Internet access for --efo (queries the GWAS Catalog API); set OFFLINE=1 to skip those steps
# =============================================================================

set -euo pipefail

INPUT="../../test/raw/realistic_sumstats.tsv"
OUT="output/06_extract"
mkdir -p "$OUT"

gwaslab-agent io load --path "$INPUT" --fmt auto --build 19 --out "$OUT/s.gsf" --quiet
gwaslab-agent qc basic-check --in "$OUT/s.gsf" --remove --out "$OUT/s.gsf" --quiet

# --------------------------------------------------------------------------
# Lead variants
# --------------------------------------------------------------------------
echo "=== [1] Lead variants (default P < 5e-8, window 500 kb) ==="
gwaslab-agent ops get-lead --in "$OUT/s.gsf" --out "$OUT/lead_variants.tsv"

echo ""
echo "=== [2] Relaxed threshold (P < 1e-5) ==="
gwaslab-agent ops get-lead --in "$OUT/s.gsf" --sig-level 1e-5 --out "$OUT/lead_relaxed.tsv"

echo ""
echo "=== [3] Narrower window (250 kb) ==="
gwaslab-agent ops get-lead --in "$OUT/s.gsf" --window-kb 250 --out "$OUT/lead_250kb.tsv"

# --------------------------------------------------------------------------
# Novel variants against a local known-loci table (offline)
# --------------------------------------------------------------------------
printf 'CHR\tPOS\tSNPID\n1\t10949000\tknown_locus_1\n' > "$OUT/known.tsv"

echo ""
echo "=== [4] Novel loci against a known-loci table ==="
gwaslab-agent analysis get-novel --in "$OUT/s.gsf" --known-path "$OUT/known.tsv" --out "$OUT/novel_known.tsv"

echo ""
echo "=== [5] Built-in pipeline: basic check, leads, novel loci ==="
gwaslab-agent run lead-and-novel --in "$INPUT" --set known_path="$OUT/known.tsv" --out-dir "$OUT/lead_and_novel"

# --------------------------------------------------------------------------
# Novel variants against the GWAS Catalog (network)
# --------------------------------------------------------------------------
if [[ "${OFFLINE:-}" == "1" ]]; then
  echo "OFFLINE=1 — skipping GWAS Catalog queries"
  exit 0
fi

echo ""
echo "=== [6] Novel loci for a trait (MONDO_0001126) ==="
gwaslab-agent analysis get-novel --in "$OUT/s.gsf" --efo MONDO_0001126 --out "$OUT/novel_trait1.tsv"

echo ""
echo "=== [7] Only the novel loci ==="
gwaslab-agent analysis get-novel --in "$OUT/s.gsf" --efo MONDO_0001126 --only-novel --out "$OUT/novel_only.tsv"

echo ""
echo "=== [8] Several traits ==="
gwaslab-agent analysis get-novel --in "$OUT/s.gsf" --efo MONDO_0001126 MONDO_0005412 --out "$OUT/novel_multi_trait.tsv"

echo ""
echo "Done. Output files written under $OUT/"
