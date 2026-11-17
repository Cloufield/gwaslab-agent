#!/bin/bash
# Sample sumstats for the plotting examples (examples/7_visualization, docs/images/viz).
# BBJ BMI and height, Sakaue et al. 2021 (PMID 34594039), GRCh37, from the GWAS Catalog.
# BBJ T2D used by most examples ships with the repository: test/ref/bbj_t2d_hm3_chr7_variants.txt.gz
set -euo pipefail
cd "$(dirname "$0")"

BASE=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000
curl -L --fail -o bbj_bmi.txt.gz    "$BASE/GCST90018727/GCST90018727_buildGRCh37.tsv.gz"
curl -L --fail -o bbj_height.txt.gz "$BASE/GCST90018739/GCST90018739_buildGRCh37.tsv.gz"
