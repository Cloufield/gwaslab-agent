#!/usr/bin/env bash
# =============================================================================
# 07_pipeline.sh — Pipelines: built-in, custom YAML, and replay of a CLI chain
# =============================================================================
#   A. built-in pipelines        gwaslab-agent list pipelines / describe / run <builtin>
#   B. a custom pipeline file    gwaslab-agent run my_pipeline.yaml --in RAW --set KEY=VALUE --out-dir DIR
#   C. --dry-run and --resume    validate without running; restart from the last checkpoint
#   D. chain -> pipeline         gwaslab-agent io history --in s.gsf --as-pipeline steps.yaml
#                                gwaslab-agent run steps.yaml --in RAW   (the same steps on the original input)
#
# Usage:
#   bash 07_pipeline.sh
#
# Reference files:
#   REF_SEQ / REF_VCF — gzipped FASTA + VCF built from INPUT by build_ref_from_sumstats.py.
#   OUT_REF: directory for the generated realistic_ref.* (default: ../../test/output)
#
# Requires:
#   pip install gwaslab-agent; bcftools on PATH (rsID assignment in B)
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT="../../test/raw/realistic_sumstats.tsv"
OUT="output/07_pipeline"
mkdir -p "$OUT"

OUT_REF="${OUT_REF:-../../test/output}"
mkdir -p "${SCRIPT_DIR}/${OUT_REF}"
REF_PREFIX="${OUT_REF}/realistic_ref"
python3 "${SCRIPT_DIR}/build_ref_from_sumstats.py" --input "${SCRIPT_DIR}/${INPUT}" --prefix "${SCRIPT_DIR}/${REF_PREFIX}"
REF_SEQ="${REF_SEQ:-${SCRIPT_DIR}/${REF_PREFIX}.fasta.gz}"
REF_VCF="${REF_VCF:-${SCRIPT_DIR}/${REF_PREFIX}.vcf.gz}"

# =============================================================================
# A. Built-in pipelines
# =============================================================================
echo "=== A1. List and describe built-in pipelines ==="
gwaslab-agent list pipelines
gwaslab-agent describe harmonize-standard

echo ""
echo "=== A2. qc-standard: basic check, remove bad and duplicated variants, save GSF ==="
gwaslab-agent run qc-standard --in "$INPUT" --out-dir "$OUT/A_qc"

echo ""
echo "=== A3. harmonize-standard: QC, harmonize against REF_SEQ, Manhattan-QQ, save GSF ==="
gwaslab-agent run harmonize-standard --in "$INPUT" --set ref_seq="$REF_SEQ" --out-dir "$OUT/A_harmonize"

echo ""
echo "=== A4. Inputs by name and params with --set (same as A3, explicit) ==="
gwaslab-agent run harmonize-standard --in sumstats="$INPUT" --set sumstats_fmt=auto --set ref_seq="$REF_SEQ" \
    --set threads=2 --out-dir "$OUT/A_harmonize_named"

# =============================================================================
# B. A custom pipeline file: QC -> harmonize + rsID -> liftover -> plots, leads, VCF
# =============================================================================
cat > "$OUT/my_pipeline.yaml" <<'YAML'
pipeline: qc-harmonize-liftover
version: 1
description: QC, harmonize with rsIDs, lift hg19 to hg38, plot, extract leads, write VCF and LDSC files.
params:
  ref_seq:      {type: path, required: true}
  ref_rsid_vcf: {type: path, required: false}
  to_build:     {type: str, default: "38"}
  sig_level:    {type: float, default: 5.0e-8}
inputs:
  sumstats: {kind: sumstats, fmt: auto}
steps:
  - op: qc.set_build
    build: "19"
  - op: qc.basic_check
    remove: true
    checkpoint: true
  - op: harmonize.harmonize
    basic_check: false
    ref_seq: ${ref_seq}
    ref_rsid_vcf: ${ref_rsid_vcf}
    checkpoint: true
  - op: viz.plot_mqq
    sig_level: ${sig_level}
    out: ${out_dir}/mqq_hg19.png
  - op: ops.get_lead
    sig_level: ${sig_level}
    out: ${out_dir}/leads_hg19.tsv
  - op: harmonize.liftover
    to_build: ${to_build}
    checkpoint: true
  - op: io.save
    fmt: vcf
    bgzip: true
    tabix: true
    out: ${out_dir}/lifted
  - op: io.save
    fmt: ldsc
    out: ${out_dir}/lifted
YAML

echo ""
echo "=== B1. Run the custom pipeline ==="
gwaslab-agent run "$OUT/my_pipeline.yaml" --in "$INPUT" --set ref_seq="$REF_SEQ" --set ref_rsid_vcf="$REF_VCF" \
    --out-dir "$OUT/B_custom"

# =============================================================================
# C. --dry-run and --resume
# =============================================================================
echo ""
echo "=== C1. Validate and print the resolved steps; run nothing ==="
gwaslab-agent run "$OUT/my_pipeline.yaml" --in "$INPUT" --set ref_seq="$REF_SEQ" --out-dir "$OUT/C_dry" --dry-run

echo ""
echo "=== C2. Resume: steps already recorded in run.json are skipped ==="
gwaslab-agent run "$OUT/my_pipeline.yaml" --in "$INPUT" --set ref_seq="$REF_SEQ" --set ref_rsid_vcf="$REF_VCF" \
    --out-dir "$OUT/B_custom" --resume

# =============================================================================
# D. An exploratory chain of single-op commands becomes a pipeline
# =============================================================================
echo ""
echo "=== D1. Chain of single ops (each records a step in the GSF) ==="
gwaslab-agent io load --path "$INPUT" --fmt auto --out "$OUT/D_chain.gsf" --quiet
gwaslab-agent qc set-build --in "$OUT/D_chain.gsf" --build 19 --out "$OUT/D_chain.gsf" --quiet
gwaslab-agent qc basic-check --in "$OUT/D_chain.gsf" --remove --out "$OUT/D_chain.gsf" --quiet
gwaslab-agent ops filter-value --in "$OUT/D_chain.gsf" --expr "EAF >= 0.2" --out "$OUT/D_chain.gsf" --quiet
gwaslab-agent harmonize liftover --in "$OUT/D_chain.gsf" --to-build 38 --out "$OUT/D_chain.gsf" --quiet

echo ""
echo "=== D2. Print the step records and write them as a pipeline ==="
gwaslab-agent io history --in "$OUT/D_chain.gsf" --as-pipeline "$OUT/D_steps.yaml"
cat "$OUT/D_steps.yaml"

echo ""
echo "=== D3. Replay the chain from the original input ==="
gwaslab-agent run "$OUT/D_steps.yaml" --in "$INPUT" --out-dir "$OUT/D_replay"

echo ""
echo "All examples complete. Outputs under $OUT/"
