#!/usr/bin/env bash
# =============================================================================
# 05_plot.sh — Visualization
# =============================================================================
# One plot op per figure; the format comes from the --out extension.
#
#   gwaslab-agent viz plot-manhattan | plot-qq | plot-mqq --in s.gsf --out FIG.png
#   gwaslab-agent viz plot-region --in s.gsf --region CHR:START-END --out FIG.png
#   gwaslab-agent run plot-standard --in RAW --out-dir DIR
#
# The look is the gwaslab theme; --style takes a theme.yaml and --style-overrides
# with dotted style keys (docs/reference/viz.md); `gwaslab-agent describe viz.plot_mqq` lists
# every parameter.
#
# Usage:
#   bash 05_plot.sh
#
# Requires:
#   pip install gwaslab-agent
# =============================================================================

set -euo pipefail

INPUT="../../test/raw/dirty_sumstats.tsv"
REGIONAL_INPUT="../../test/raw/realistic_sumstats.tsv"
OUT="output/05_plot"
mkdir -p "$OUT"

gwaslab-agent io load --path "$INPUT" --fmt auto --out "$OUT/s.gsf" --quiet
gwaslab-agent qc basic-check --in "$OUT/s.gsf" --out "$OUT/s.gsf" --quiet

echo "=== [1] Manhattan plot ==="
gwaslab-agent viz plot-manhattan --in "$OUT/s.gsf" --out "$OUT/manhattan.png"

echo ""
echo "=== [2] QQ plot ==="
gwaslab-agent viz plot-qq --in "$OUT/s.gsf" --out "$OUT/qq.png"

echo ""
echo "=== [3] Manhattan + QQ combined ==="
gwaslab-agent viz plot-mqq --in "$OUT/s.gsf" --out "$OUT/mqq.png"

echo ""
echo "=== [4] Manhattan with a custom significance level ==="
gwaslab-agent viz plot-manhattan --in "$OUT/s.gsf" --sig-level 1e-5 --out "$OUT/manhattan_sig1e5.png"

echo ""
echo "=== [5] Manhattan with custom y-axis limits and double column width (style keys) ==="
gwaslab-agent viz plot-manhattan --in "$OUT/s.gsf" --style-overrides '{"axes.ylim": [0, 50], "figure.width": "double"}' --out "$OUT/manhattan_ylim.pdf"

echo ""
echo "=== [5b] Manhattan-QQ with larger fonts for a slide, leads labelled with SNPID ==="
gwaslab-agent viz plot-mqq --in "$OUT/s.gsf" --anno SNPID --style-overrides '{"font.size": 12, "font.label_size": 14, "labels.fontsize": 11}' --out "$OUT/mqq_slide.png"

echo ""
echo "=== [6] Regional plot (chr1:10.4-11.4 Mb, hg19) ==="
gwaslab-agent io load --path "$REGIONAL_INPUT" --fmt auto --build 19 --out "$OUT/realistic.gsf" --quiet
gwaslab-agent viz plot-region --in "$OUT/realistic.gsf" --region 1:10400000-11400000 --out "$OUT/regional_chr1.png"

echo ""
echo "=== [7] Quiet mode (no log on stderr) ==="
gwaslab-agent viz plot-manhattan --in "$OUT/s.gsf" --quiet --out "$OUT/manhattan_quiet.png"

echo ""
echo "=== [8] Built-in pipeline: basic check, Manhattan-QQ, QQ ==="
gwaslab-agent run plot-standard --in "$INPUT" --out-dir "$OUT/plot_standard"

echo ""
echo "Done. Plots written under $OUT/"
