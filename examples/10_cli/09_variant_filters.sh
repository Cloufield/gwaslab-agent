#!/usr/bin/env bash
# =============================================================================
# 09_variant_filters.sh — Variant filters (PLINK-style) and fix_* steps
# =============================================================================
#   gwaslab-agent qc fix-chr / fix-pos                         normalize CHR and POS
#   gwaslab-agent ops search --variant-ids ID...               keep listed variants   (PLINK --extract)
#   gwaslab-agent ops filter-value --expr "SNPID NOT IN (..)"  drop listed variants   (PLINK --exclude)
#   gwaslab-agent ops filter-value --expr "CHR IN (1, 2)"      chromosome subset      (PLINK --chr)
#   gwaslab-agent qc fill-data --cols MAF + filter-value       MAF / MAC filters      (PLINK --maf / --mac)
#   gwaslab-agent ops filter-variants --kind snp|indel|palindromic|hla|hapmap3 [--no-keep]
#   gwaslab-agent ops filter-region --region CHR:START-END | --bed FILE [--no-keep]
#   gwaslab-agent ops filter-flanking --variant-ids ID --window-kb KB
#
# Filters use SQL syntax (`gwaslab-agent describe ops.filter_value`).
#
# Usage:
#   bash 09_variant_filters.sh
#
# Requires:
#   pip install gwaslab-agent
# =============================================================================

set -euo pipefail

INPUT="../../test/raw/realistic_sumstats.tsv"
OUT="output/09_variant_filters"
mkdir -p "$OUT"

# ---------------------------------------------------------------------------
# Helper files (one variant ID per line, as PLINK --extract; UCSC BED)
# ---------------------------------------------------------------------------
KEEP_LIST="${OUT}/keep.snplist"
DROP_LIST="${OUT}/drop.snplist"
BED_KEEP="${OUT}/region_chr1.bed"
tail -n +2 "$INPUT" | cut -f1 | head -n 2 > "$KEEP_LIST"
echo "6:3265891_A_G" > "$DROP_LIST"
# 0-based half-open interval around the first chr1 variant (POS 10949462)
printf '%s\t%d\t%d\n' 1 10949460 10949464 > "$BED_KEEP"

# SQL list from a file: 'a', 'b', ...
sql_list() { sed "s/.*/'&'/" "$1" | paste -sd, - | sed 's/,/, /g'; }

gwaslab-agent io load --path "$INPUT" --fmt auto --build 19 --out "$OUT/s.gsf" --quiet

echo "=== [1] fix CHR and POS, then write ==="
gwaslab-agent qc fix-chr --in "$OUT/s.gsf" --out "$OUT/01_fixed.gsf"
gwaslab-agent qc fix-pos --in "$OUT/01_fixed.gsf" --out "$OUT/01_fixed.gsf"
gwaslab-agent io save --in "$OUT/01_fixed.gsf" --fmt gwaslab --no-gzip --out "$OUT/01_fix_chr_pos"

echo ""
echo "=== [2] Keep the variants in keep.snplist ==="
# shellcheck disable=SC2046
gwaslab-agent ops search --in "$OUT/s.gsf" --variant-ids $(cat "$KEEP_LIST") --out "$OUT/02_extract.gsf"

echo ""
echo "=== [3] Drop the variants in drop.snplist ==="
gwaslab-agent ops filter-value --in "$OUT/s.gsf" --expr "SNPID NOT IN ($(sql_list "$DROP_LIST"))" --out "$OUT/03_exclude.gsf"

echo ""
echo "=== [4] Chromosomes 1 and 2 ==="
gwaslab-agent ops filter-value --in "$OUT/s.gsf" --expr "CHR IN (1, 2)" --out "$OUT/04_chr1_chr2.gsf"

echo ""
echo "=== [5] MAF >= 0.20 (MAF filled from EAF) ==="
gwaslab-agent qc fill-data --in "$OUT/s.gsf" --cols MAF --out "$OUT/05_maf.gsf"
gwaslab-agent ops filter-value --in "$OUT/05_maf.gsf" --expr "MAF >= 0.20" --out "$OUT/05_maf020.gsf"

echo ""
echo "=== [6] MAC >= 50000 (MAC = 2 x N x MAF) ==="
gwaslab-agent ops filter-value --in "$OUT/05_maf.gsf" --expr "2 * N * MAF >= 50000" --out "$OUT/06_mac50k.gsf"

echo ""
echo "=== [7] SNPs only; and the complement (indels) ==="
gwaslab-agent ops filter-variants --in "$OUT/s.gsf" --kind snp --out "$OUT/07_snps_only.gsf"
gwaslab-agent ops filter-variants --in "$OUT/s.gsf" --kind snp --no-keep --out "$OUT/07_no_snps.gsf"

echo ""
echo "=== [8] Keep variants inside a BED file; drop the HLA region ==="
gwaslab-agent ops filter-region --in "$OUT/s.gsf" --bed "$BED_KEEP" --out "$OUT/08_extract_bed.gsf"
gwaslab-agent ops filter-variants --in "$OUT/s.gsf" --kind hla --no-keep --out "$OUT/08_no_hla.gsf"

echo ""
echo "=== [9] Region and flanking windows ==="
gwaslab-agent ops filter-region --in "$OUT/s.gsf" --region 1:10000000-20000000 --out "$OUT/09_region.gsf"
gwaslab-agent ops filter-flanking --in "$OUT/s.gsf" --variant-ids 1:10949462_C_T --window-kb 500 --out "$OUT/09_flanking.gsf"

echo ""
echo "=== [10] Combined: exclude list, MAF, chromosomes (one chain, one GSF) ==="
gwaslab-agent ops filter-value --in "$OUT/05_maf.gsf" \
    --expr "SNPID NOT IN ($(sql_list "$DROP_LIST")) AND MAF >= 0.19 AND CHR IN (1, 2, 3, 6, 7)" \
    --out "$OUT/10_combined.gsf"
gwaslab-agent io save --in "$OUT/10_combined.gsf" --fmt gwaslab --no-gzip --out "$OUT/10_combined"

echo ""
echo "Done. Outputs under ${OUT}/"
