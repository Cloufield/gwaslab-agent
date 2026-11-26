#!/usr/bin/env bash
# =============================================================================
# 04_format_conversion.sh — Format conversion
# =============================================================================
# Read sumstats in one format and write them in another.
#
#   gwaslab-agent list formats
#   gwaslab-agent reference check-format --path ldsc
#   gwaslab-agent io save --in s.gsf --fmt ldsc|vcf|ssf|gwaslab ... --out PREFIX
#   gwaslab-agent run format-convert --in RAW --set to_fmt=ldsc --out-dir DIR
#
# Usage:
#   bash 04_format_conversion.sh
#
# Requires:
#   pip install gwaslab-agent
# =============================================================================

set -euo pipefail

INPUT="../../test/raw/dirty_sumstats.tsv"
OUT="output/04_format_conversion"
mkdir -p "$OUT"

# --------------------------------------------------------------------------
# List / inspect formats
# --------------------------------------------------------------------------
echo "=== Available formats ==="
gwaslab-agent list formats

echo ""
echo "=== Column mapping of the LDSC format ==="
gwaslab-agent reference check-format --path ldsc

echo ""
echo "=== Column mapping of the VCF format ==="
gwaslab-agent reference check-format --path vcf

# --------------------------------------------------------------------------
# Load + QC once; every conversion reads the GSF
# --------------------------------------------------------------------------
echo ""
echo "=== Load, set build 19 (VCF headers and HapMap3 need it), QC ==="
gwaslab-agent io load --path "$INPUT" --fmt auto --build 19 --out "$OUT/s.gsf" --quiet
gwaslab-agent qc basic-check --in "$OUT/s.gsf" --remove --out "$OUT/s.gsf" --quiet

echo ""
echo "=== [1] LDSC format (plain text) ==="
gwaslab-agent io save --in "$OUT/s.gsf" --fmt ldsc --no-gzip --out "$OUT/converted"

echo ""
echo "=== [2] LDSC format (gzipped, the default) ==="
gwaslab-agent io save --in "$OUT/s.gsf" --fmt ldsc --out "$OUT/converted_gz"

echo ""
echo "=== [3] VCF (plain text) ==="
gwaslab-agent io save --in "$OUT/s.gsf" --fmt vcf --no-gzip --out "$OUT/converted"

echo ""
echo "=== [4] VCF + bgzip + tabix index ==="
gwaslab-agent io save --in "$OUT/s.gsf" --fmt vcf --bgzip --tabix --out "$OUT/converted_bgz"

echo ""
echo "=== [5] GWAS-SSF ==="
gwaslab-agent io save --in "$OUT/s.gsf" --fmt ssf --out "$OUT/converted"

echo ""
echo "=== [6] gwaslab TSV (plain) ==="
gwaslab-agent io save --in "$OUT/s.gsf" --fmt gwaslab --no-gzip --out "$OUT/converted"

echo ""
echo "=== [7] HapMap3 variants only (LDSC) ==="
gwaslab-agent io save --in "$OUT/s.gsf" --fmt ldsc --hapmap3 --out "$OUT/hapmap3"

echo ""
echo "=== [8] Built-in pipelines: format-convert and ldsc-munge ==="
gwaslab-agent run format-convert --in "$INPUT" --set to_fmt=ssf --out-dir "$OUT/format_convert"
gwaslab-agent run ldsc-munge --in "../../test/raw/realistic_sumstats.tsv" --set build=19 --out-dir "$OUT/ldsc_munge"

echo ""
echo "Done. Output files written under $OUT/"
