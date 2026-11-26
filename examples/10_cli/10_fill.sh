#!/usr/bin/env bash
# =============================================================================
# 10_fill.sh — Derive missing statistics (qc fill-data)
# =============================================================================
#   gwaslab-agent qc fill-data --in s.gsf --cols P [MAF ...] --out s.gsf
#
# See docs/Conversion.md for the conversion formulas and their priority.
#
# Usage:
#   bash 10_fill.sh
#
# Requires:
#   pip install gwaslab-agent
# =============================================================================

set -euo pipefail

OUT="output/10_fill"
mkdir -p "$OUT"

# Minimal MLOG10P-only fixture
ML10P_ONLY="$OUT/mlog10p_only.tsv"
cat > "$ML10P_ONLY" <<'EOF'
SNPID	CHR	POS	EA	NEA	MLOG10P
rs1	1	100	A	G	8.0
rs2	1	200	G	A	10.0
rs3	2	300	C	T	5.5
EOF

gwaslab-agent io load --path "$ML10P_ONLY" --fmt gwaslab --out "$OUT/ml.gsf" --quiet

echo "=== [1] MLOG10P -> P, export gwaslab format ==="
gwaslab-agent qc fill-data --in "$OUT/ml.gsf" --cols P --out "$OUT/with_p.gsf"
gwaslab-agent io save --in "$OUT/with_p.gsf" --fmt gwaslab --no-gzip --out "$OUT/with_p"

echo ""
echo "=== [2] MLOG10P -> P, export LDSC format ==="
gwaslab-agent io save --in "$OUT/with_p.gsf" --fmt ldsc --no-gzip --out "$OUT/with_p"

echo ""
echo "=== [3] EAF -> MAF, then a MAF filter ==="
gwaslab-agent io load --path "../../test/raw/realistic_sumstats.tsv" --fmt auto --out "$OUT/r.gsf" --quiet
gwaslab-agent qc fill-data --in "$OUT/r.gsf" --cols MAF --out "$OUT/r.gsf"
gwaslab-agent ops filter-value --in "$OUT/r.gsf" --expr "MAF >= 0.01" --out "$OUT/maf_filtered.gsf"
gwaslab-agent io save --in "$OUT/maf_filtered.gsf" --fmt gwaslab --no-gzip --out "$OUT/maf_filtered"

echo ""
echo "=== [4] MLOG10P -> P_MANTISSA / P_EXPONENT (safe for extreme P) ==="
gwaslab-agent qc fill-data --in "$OUT/ml.gsf" --cols P_MANTISSA P_EXPONENT --out "$OUT/p_decomp.gsf"
gwaslab-agent io save --in "$OUT/p_decomp.gsf" --fmt gwaslab --no-gzip --out "$OUT/p_decomp"

echo ""
echo "=== [5] Overwrite existing values (recompute P from MLOG10P) ==="
gwaslab-agent qc fill-data --in "$OUT/with_p.gsf" --cols P --overwrite --out "$OUT/with_p_overwritten.gsf"

echo ""
echo "Done. Output files written under $OUT/"
