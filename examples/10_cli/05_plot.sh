#!/usr/bin/env bash
# =============================================================================
# 05_plot.sh — Visualization
# =============================================================================
# One plot op per figure; the format comes from the --out extension.
#
#   gwaslab viz plot-manhattan | plot-qq | plot-mqq --in s.gsf --out FIG.png
#   gwaslab viz plot-region --in s.gsf --region CHR:START-END --out FIG.png
#   gwaslab run plot-standard --in RAW --out-dir DIR
#
# `gwaslab describe viz.plot_mqq` lists every parameter.
#
# Usage:
#   bash 05_plot.sh
#
# Requires:
#   pip install gwaslab
# =============================================================================

set -euo pipefail

INPUT="../../test/raw/dirty_sumstats.tsv"
REGIONAL_INPUT="../../test/raw/realistic_sumstats.tsv"
OUT="output/05_plot"
mkdir -p "$OUT"

gwaslab io load --path "$INPUT" --fmt auto --out "$OUT/s.gsf" --quiet
gwaslab qc basic-check --in "$OUT/s.gsf" --out "$OUT/s.gsf" --quiet

echo "=== [1] Manhattan plot ==="
gwaslab viz plot-manhattan --in "$OUT/s.gsf" --out "$OUT/manhattan.png"

echo ""
echo "=== [2] QQ plot ==="
gwaslab viz plot-qq --in "$OUT/s.gsf" --out "$OUT/qq.png"

echo ""
echo "=== [3] Manhattan + QQ combined ==="
gwaslab viz plot-mqq --in "$OUT/s.gsf" --out "$OUT/mqq.png"

echo ""
echo "=== [4] Manhattan with a custom significance level ==="
gwaslab viz plot-manhattan --in "$OUT/s.gsf" --sig-level 1e-5 --out "$OUT/manhattan_sig1e5.png"

echo ""
echo "=== [5] Manhattan with custom y-axis limits (v4 plot keyword via --style-overrides) ==="
gwaslab viz plot-manhattan --in "$OUT/s.gsf" --style-overrides '{"ylim": [0, 50]}' --out "$OUT/manhattan_ylim.png"

echo ""
echo "=== [6] Regional plot (chr1:10.4-11.4 Mb, hg19) ==="
gwaslab io load --path "$REGIONAL_INPUT" --fmt auto --build 19 --out "$OUT/realistic.gsf" --quiet
gwaslab viz plot-region --in "$OUT/realistic.gsf" --region 1:10400000-11400000 --out "$OUT/regional_chr1.png"

echo ""
echo "=== [7] Quiet mode (no log on stderr) ==="
gwaslab viz plot-manhattan --in "$OUT/s.gsf" --quiet --out "$OUT/manhattan_quiet.png"

echo ""
echo "=== [8] Built-in pipeline: basic check, Manhattan-QQ, QQ ==="
gwaslab run plot-standard --in "$INPUT" --out-dir "$OUT/plot_standard"

echo ""
echo "Done. Plots written under $OUT/"
