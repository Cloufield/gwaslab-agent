#!/usr/bin/env bash
# =============================================================================
# 03_liftover.sh — Genome build liftover
# =============================================================================
# Lift sumstats from one genome build to another.
#
#   gwaslab-agent io load --path RAW --build 19 --out s.gsf      (record the source build)
#   gwaslab-agent harmonize liftover --in s.gsf --to-build 38 --out s.gsf
#   gwaslab-agent run liftover --in RAW --set from_build=19 --set to_build=38 --out-dir DIR
#
# IMPORTANT: the source build must match the coordinates in the file. Set it at load
# time (--build) or with `gwaslab-agent qc set-build`, or pass --from-build to liftover.
# `gwaslab-agent ops infer-build` detects hg19 / hg38 from HapMap3 SNPs.
#
# Usage:
#   bash 03_liftover.sh
#
# Requires:
#   pip install gwaslab-agent
# =============================================================================

set -euo pipefail

# hg19 coordinates
INPUT="../../test/raw/to_harmonize.tsv"
OUT="output/03_liftover"
mkdir -p "$OUT"

echo "=== [1] Load with build 19, lift to hg38 ==="
gwaslab-agent io load --path "$INPUT" --fmt auto --build 19 --out "$OUT/hg19.gsf"
gwaslab-agent harmonize liftover --in "$OUT/hg19.gsf" --to-build 38 --out "$OUT/hg38.gsf"

echo ""
echo "=== [2] Source build given on the liftover command (file loaded without a build) ==="
gwaslab-agent io load --path "$INPUT" --fmt auto --out "$OUT/unknown_build.gsf" --quiet
gwaslab-agent harmonize liftover --in "$OUT/unknown_build.gsf" --from-build 19 --to-build 38 --out "$OUT/hg38_b.gsf"

echo ""
echo "=== [3] Infer the build from HapMap3 SNPs, then lift ==="
gwaslab-agent ops infer-build --in "$OUT/unknown_build.gsf" --out "$OUT/inferred.gsf"
gwaslab-agent harmonize liftover --in "$OUT/inferred.gsf" --from-build 19 --to-build 38 --out "$OUT/inferred_hg38.gsf"

echo ""
echo "=== [4] QC (remove bad variants), then lift, removing unmapped variants ==="
gwaslab-agent qc basic-check --in "$OUT/hg19.gsf" --remove --out "$OUT/qc.gsf"
gwaslab-agent harmonize liftover --in "$OUT/qc.gsf" --to-build 38 --remove --out "$OUT/qc_hg38.gsf"

echo ""
echo "=== [5] Save the lifted sumstats as bgzipped + tabix-indexed VCF ==="
gwaslab-agent io save --in "$OUT/hg38.gsf" --fmt vcf --bgzip --tabix --out "$OUT/hg38"

echo ""
echo "=== [6] Save HapMap3 variants only (LDSC format) ==="
gwaslab-agent io save --in "$OUT/hg38.gsf" --fmt ldsc --hapmap3 --out "$OUT/hg38_hapmap3"

echo ""
echo "=== [7] Built-in pipeline: basic check, liftover, save GSF ==="
gwaslab-agent run liftover --in "$INPUT" --set from_build=19 --set to_build=38 --out-dir "$OUT/pipeline"

echo ""
echo "Done. Output files written under $OUT/"
