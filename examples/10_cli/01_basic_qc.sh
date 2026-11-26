#!/usr/bin/env bash
# =============================================================================
# 01_basic_qc.sh — Basic quality control
# =============================================================================
# Load a raw sumstats file once into GSF (lossless), then run QC ops on the GSF.
# Every command prints one JSON result on stdout; the log goes to stderr.
#
#   gwaslab-agent io load    --path RAW --fmt auto --out s.gsf
#   gwaslab-agent qc basic-check --in s.gsf [--remove] [--remove-dup] --out s.gsf
#   gwaslab-agent io save    --in s.gsf --fmt gwaslab --out cleaned
#   gwaslab-agent run qc-standard --in RAW --out-dir DIR      (the same steps as one pipeline)
#
# Usage:
#   bash 01_basic_qc.sh
#
# Requires:
#   pip install gwaslab-agent
# =============================================================================

set -euo pipefail

INPUT="../../test/raw/dirty_sumstats.tsv"
OUT="output/01_basic_qc"
mkdir -p "$OUT"

echo "=== [1] Load the raw file into GSF ==="
gwaslab-agent io load --path "$INPUT" --fmt auto --out "$OUT/raw.gsf"

echo ""
echo "=== [2] Basic check without --remove (fixes and normalizes; rows are not dropped) ==="
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --out "$OUT/checked.gsf"

echo ""
echo "=== [3] Basic check + remove bad-quality variants ==="
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --remove --out "$OUT/removed.gsf"

echo ""
echo "=== [4] Basic check + remove duplicated and multi-allelic variants ==="
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --remove-dup --out "$OUT/no_dup.gsf"

echo ""
echo "=== [5] Full QC (remove + remove-dup; indel normalization is on by default) ==="
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --remove --remove-dup --out "$OUT/cleaned.gsf"

echo ""
echo "=== [6] Write the cleaned sumstats as gzipped gwaslab TSV ==="
gwaslab-agent io save --in "$OUT/cleaned.gsf" --fmt gwaslab --out "$OUT/cleaned"

echo ""
echo "=== [7] Quick test: load only the first 30 rows, quiet log ==="
gwaslab-agent io load --path "$INPUT" --fmt auto --nrows 30 --out "$OUT/first30.gsf" --quiet
gwaslab-agent qc basic-check --in "$OUT/first30.gsf" --remove --out "$OUT/first30.gsf" --quiet

echo ""
echo "=== [8] Validate a command without running it (--dry-run) ==="
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --remove --out "$OUT/never_written.gsf" --dry-run

echo ""
echo "=== [9] The same QC as the built-in pipeline qc-standard ==="
gwaslab-agent run qc-standard --in "$INPUT" --out-dir "$OUT/qc_standard"

echo ""
echo "Done. Output files written under $OUT/"
