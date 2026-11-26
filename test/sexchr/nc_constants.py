"""
Hard-coded NCBI RefSeq accessions for sex chromosomes (human).

Values are copied from ``src/gwaslab_agent/data/chromosomes/chromosomes_nc.json``
under ``homo sapiens`` → ``"19"`` / ``"38"`` → ``"X"`` / ``"Y"``.
Update this file if the JSON is revised.
"""

# GRCh38 / hg38
NC_HUMAN_38_X = "NC_000023.11"
NC_HUMAN_38_Y = "NC_000024.10"

# GRCh37 / hg19
NC_HUMAN_19_X = "NC_000023.10"
NC_HUMAN_19_Y = "NC_000024.9"
