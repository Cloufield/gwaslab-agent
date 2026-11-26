"""Code shown in docs/guides/loci/lead-variants.md (included between the snippet markers).

Runs on repository data: BBJ type 2 diabetes sumstats (HapMap3 variants and all chr7
variants, GRCh37) in ``test/ref``.
"""

from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
T2D = str(REPO / "test" / "ref" / "bbj_t2d_hm3_chr7_variants.txt.gz")


def main():
    import gwaslab_agent as gl

    path = T2D
    # --8<-- [start:quick]
    s = gl.load(path, fmt="gwaslab", build="19")
    s.qc()
    # P < 5e-8, loci 500 kb apart
    leads = s.lead_variants()
    # --8<-- [end:quick]
    assert len(leads) == 75, len(leads)

    # --8<-- [start:threshold]
    suggestive = s.get_lead(sig_level=1e-5)
    narrow = s.get_lead(window_kb=250)
    # --8<-- [end:threshold]
    assert len(suggestive) == 179 and len(narrow) == 77

    # --8<-- [start:anno]
    # adds LOCATION and GENE (nearest gene, Ensembl)
    leads = s.get_lead(anno=True)
    # --8<-- [end:anno]
    assert {"LOCATION", "GENE"} <= set(leads.columns)

    # --8<-- [start:save]
    s.get_lead(out="leads.tsv")          # also .tsv.gz or .parquet
    # --8<-- [end:save]
    Path("leads.tsv").unlink()


def steps_log(_directory: Path) -> str:
    """Log of one run, checked against the page's How it works (test/test_docs_guides.py)."""
    import gwaslab_agent as gl

    s = gl.load(REPO / "test" / "raw" / "realistic_sumstats.tsv", fmt="gwaslab", build="19", verbose=False)
    s.basic_check(verbose=False)
    start = len(s.log.log_text)
    s.get_lead(wc_correction=True)
    return s.log.log_text[start:]


if __name__ == "__main__":
    main()
