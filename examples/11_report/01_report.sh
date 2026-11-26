#!/usr/bin/env bash
# =============================================================================
# 01_report.sh — GWASLab QC report for the bundled BBJ type 2 diabetes data
# =============================================================================
# Same dataset and reference files as test/api/test_tutorial.py: load, keep chr7,
# harmonize (reference genome, rsID VCF, strand inference), then write the HTML report
# with regional plots coloured by LD from a reference-panel VCF.
#
#   gwaslab-agent io load --path RAW --fmt gwaslab --build 19 --out s.gsf
#   gwaslab-agent ops filter-region --in s.gsf --region 7:1-300000000 --out s.gsf
#   gwaslab-agent harmonize harmonize --in s.gsf --ref-seq FA --ref-rsid-vcf VCF --ref-infer VCF --out s.gsf
#   gwaslab-agent viz report --in s.gsf --out report.html --regional-plot-kwargs '{"ld_vcf": "..."}'
#   gwaslab-agent run report --in RAW --out-dir DIR                (basic check + report, no harmonization)
#
# Usage:
#   bash 01_report.sh
#
# Requires:
#   pip install gwaslab-agent; bcftools on PATH (--ref-rsid-vcf / --ref-infer)
#   test/ref data files used by test/api/test_tutorial.py
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

INPUT="${INPUT:-${SCRIPT_DIR}/../../test/ref/bbj_t2d_hm3_chr7_variants.txt.gz}"
OUTDIR="${OUTDIR:-${SCRIPT_DIR}/output}"
REF_SEQ="${REF_SEQ:-${SCRIPT_DIR}/../../test/ref/chr7.fasta.gz}"
REF_RSID_VCF="${REF_RSID_VCF:-${SCRIPT_DIR}/../../test/ref/b157_2564.vcf.gz}"
REGIONAL_VCF="${REGIONAL_VCF:-${SCRIPT_DIR}/../../test/ref/1kg_eas_hg19.chr7_126253550_128253550.vcf.gz}"
GSF="${OUTDIR}/tutorial_v4.gsf"

mkdir -p "${OUTDIR}"

echo "============================================================"
echo "Load, keep chr7, harmonize"
echo "============================================================"
gwaslab-agent io load --path "${INPUT}" --fmt gwaslab --build 19 --out "${GSF}"
gwaslab-agent ops filter-region --in "${GSF}" --region 7:1-300000000 --out "${GSF}"
gwaslab-agent harmonize harmonize --in "${GSF}" \
    --ref-seq      "${REF_SEQ}" \
    --ref-rsid-vcf "${REF_RSID_VCF}" \
    --ref-infer    "${REGIONAL_VCF}" \
    --ref-alt-freq AF \
    --out "${GSF}"

echo ""
echo "============================================================"
echo "Report (HTML) with leads, Manhattan-QQ and regional plots"
echo "============================================================"
gwaslab-agent viz report --in "${GSF}" \
    --out "${OUTDIR}/tutorial_v4_report.html" \
    --get-lead-kwargs '{"sig_level": 5e-8, "window_kb": 500}' \
    --regional-plot-kwargs "{\"ld_vcf\": \"${REGIONAL_VCF}\"}" \
    --report-title "BBJ T2D chr7"

echo ""
echo "Save the processed sumstats"
gwaslab-agent io save --in "${GSF}" --fmt gwaslab --tab-fmt tsv --out "${OUTDIR}/tutorial_v4_processed"

echo ""
echo "============================================================"
echo "Built-in pipeline: basic check + report (no harmonization)"
echo "============================================================"
gwaslab-agent run report --in "${INPUT}" --set sumstats_fmt=gwaslab --out-dir "${OUTDIR}/report_pipeline"

echo ""
echo "Done."
echo "Report: ${OUTDIR}/tutorial_v4_report.html"
