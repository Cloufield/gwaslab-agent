#!/usr/bin/env bash
# =============================================================================
# 02_harmonize.sh — Harmonization
# =============================================================================
# Align sumstats to a reference genome (strand, REF/ALT), optionally infer the strand
# of palindromic variants from a reference VCF and assign rsIDs.
#
#   gwaslab-agent harmonize harmonize --in s.gsf --ref-seq REF.fa [--ref-infer VCF] [--ref-rsid-vcf VCF] --out s.gsf
#   gwaslab-agent run harmonize-standard --in RAW --set ref_seq=REF.fa [--set ref_rsid_vcf=VCF] --out-dir DIR
#
# Usage:
#   bash 02_harmonize.sh
#
# Reference files:
#   REF_SEQ / REF_VCF — gzipped FASTA + VCF built from INPUT by build_ref_from_sumstats.py
#   (NEA=REF at POS, EA=ALT, AF=EAF) so harmonization and rsID assignment match.
#   Export REF_SEQ, REF_VCF and REF_INFER to use your own references.
#   OUT_REF: directory for the generated realistic_ref.* (default: ../../test/output)
#
# Requires:
#   pip install gwaslab-agent; bcftools on PATH (--ref-infer / --ref-rsid-vcf)
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT="../../test/raw/realistic_sumstats.tsv"
OUT="output/02_harmonize"
mkdir -p "$OUT"

OUT_REF="${OUT_REF:-../../test/output}"
mkdir -p "${SCRIPT_DIR}/${OUT_REF}"
REF_PREFIX="${OUT_REF}/realistic_ref"
python3 "${SCRIPT_DIR}/build_ref_from_sumstats.py" --input "${SCRIPT_DIR}/${INPUT}" --prefix "${SCRIPT_DIR}/${REF_PREFIX}"
REF_SEQ="${REF_SEQ:-${SCRIPT_DIR}/${REF_PREFIX}.fasta.gz}"
REF_VCF="${REF_VCF:-${SCRIPT_DIR}/${REF_PREFIX}.vcf.gz}"
REF_INFER="${REF_INFER:-${SCRIPT_DIR}/${REF_PREFIX}.vcf.gz}"

gwaslab-agent io load --path "$INPUT" --fmt auto --build 19 --out "$OUT/raw.gsf" --quiet

echo "=== [1] Harmonize with --ref-seq only (check_ref + flip; no rsID, no strand inference) ==="
gwaslab-agent harmonize harmonize --in "$OUT/raw.gsf" --ref-seq "$REF_SEQ" --out "$OUT/harmonized.gsf"

echo ""
echo "=== [2] Harmonize + assign rsID (--ref-rsid-vcf) ==="
gwaslab-agent harmonize harmonize --in "$OUT/raw.gsf" --ref-seq "$REF_SEQ" --ref-rsid-vcf "$REF_VCF" \
    --out "$OUT/harmonized_with_rsid.gsf"

echo ""
echo "=== [3] Harmonize + strand inference (--ref-infer; the demo VCF, not a population panel) ==="
gwaslab-agent harmonize harmonize --in "$OUT/raw.gsf" --ref-seq "$REF_SEQ" --ref-infer "$REF_INFER" \
    --out "$OUT/harmonized_infer.gsf"

echo ""
echo "=== [4] Strand inference with stricter MAF thresholds ==="
gwaslab-agent harmonize harmonize --in "$OUT/raw.gsf" --ref-seq "$REF_SEQ" --ref-infer "$REF_INFER" \
    --maf-threshold 0.45 --ref-maf-threshold 0.45 --out "$OUT/harmonized_maf.gsf"

echo ""
echo "=== [5] Harmonize with 4 threads ==="
gwaslab-agent harmonize harmonize --in "$OUT/raw.gsf" --ref-seq "$REF_SEQ" --threads 4 \
    --out "$OUT/harmonized_parallel.gsf"

echo ""
echo "=== [6] QC with --remove, then harmonize (bad variants dropped first) ==="
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --remove --out "$OUT/qc.gsf"
gwaslab-agent harmonize harmonize --in "$OUT/qc.gsf" --no-basic-check --ref-seq "$REF_SEQ" --out "$OUT/qc_harmonized.gsf"
gwaslab-agent io save --in "$OUT/qc_harmonized.gsf" --fmt gwaslab --out "$OUT/qc_harmonized"

echo ""
echo "=== [7] Built-in pipeline: basic check, harmonize, Manhattan-QQ plot, save GSF ==="
gwaslab-agent run harmonize-standard --in "$INPUT" --set ref_seq="$REF_SEQ" --set ref_rsid_vcf="$REF_VCF" \
    --out-dir "$OUT/harmonize_standard"

echo ""
echo "Done. Output files written under $OUT/"
