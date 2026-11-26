"""Every io/reference reader reports a missing input file as InputError (exit 3) naming the path."""

import pandas as pd
import pytest

from gwaslab_agent import io
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.files import require_input_file
from gwaslab_agent.io.formats import bed, bedpe, bigwig_bigbed, chain, fasta, gtf, plink_tables, vcf
from gwaslab_agent.io.sumstats import gsf


READERS = {
    "bed": ("x.bed", lambda p: bed.read_bed(p)),
    "bedpe": ("x.bedpe", lambda p: bedpe.read_bedpe(p)),
    "intervals bed.zst": ("x.bed.zst", lambda p: io.read_intervals(p)),
    "gtf": ("x.gtf", lambda p: gtf.read_gtf(p)),
    "annotation": ("x.gtf.gz", lambda p: io.read_annotation(p)),
    "bigwig": ("x.bw", lambda p: bigwig_bigbed.read_bigwig(p)),
    "bigbed": ("x.bb", lambda p: bigwig_bigbed.read_bigbed(p)),
    "track": ("x.bw", lambda p: io.open_track(p)),
    "fasta": ("x.fa", lambda p: fasta.parse_fasta(p)),
    "sequence": ("x.fa.gz", lambda p: io.open_sequence(p)),
    "vcf genotypes": ("x.vcf.gz", lambda p: io.open_genotypes(p)),
    "vcf arrays": ("x.vcf.gz", lambda p: vcf.read_vcf_arrays(p)),
    "bgen": ("x.bgen", lambda p: io.open_genotypes(p)),
    "bim": ("x.bim", lambda p: plink_tables.read_bim(p)),
    "fam": ("x.fam", lambda p: plink_tables.read_fam(p)),
    "pvar": ("x.pvar", lambda p: plink_tables.read_pvar(p)),
    "psam": ("x.psam", lambda p: plink_tables.read_psam(p)),
    "chain names": ("x.chain", lambda p: chain.read_chain_sequence_names(p)),
    "chain blocks": ("x.chain.gz", lambda p: list(chain.iter_chain_blocks(p))),
    "table tsv": ("x.tsv", lambda p: io.read_table(p)),
    "table bim": ("x.bim", lambda p: io.read_table(p, format="plink_bim")),
    "sample table": ("x.sscore", lambda p: io.read_prs(p)),
    "score": ("x.txt", lambda p: io.read_score(p)),
    "sumstats tsv": ("x.tsv.gz", lambda p: io.read_sumstats(p, format="gwaslab")),
    "sumstats gsf": ("x.gsf", lambda p: gsf.read_gsf(p, log=None)),
}


NEEDS_PYBIGWIG = {"bigwig", "bigbed"}


@pytest.mark.parametrize("name", [
    pytest.param(name, marks=pytest.mark.extra("pyBigWig")) if name in NEEDS_PYBIGWIG else name
    for name in READERS
])
def test_missing_input_raises_input_error_naming_path(tmp_path, name):
    filename, read = READERS[name]
    path = str(tmp_path / filename)
    with pytest.raises(InputError) as caught:
        read(path)
    assert path in str(caught.value)
    assert caught.value.exit_code == 3


def test_missing_sumstats_pattern_is_input_error(tmp_path):
    pattern = str(tmp_path / "chr@.tsv")
    with pytest.raises(InputError, match="No files match pattern") as caught:
        io.read_sumstats(pattern, format="gwaslab")
    assert pattern in str(caught.value)


@pytest.mark.parametrize("read", [plink_tables.read_bim, lambda p: io.read_table(p, format="plink_bim")])
def test_empty_bim_is_input_error(tmp_path, read):
    path = tmp_path / "empty.bim"
    path.write_text("")
    with pytest.raises(InputError, match=f"plink_bim file is empty: {path}"):
        read(str(path))


@pytest.mark.parametrize("read", [plink_tables.read_pvar, plink_tables.read_psam])
def test_header_only_comment_plink2_table_is_input_error(tmp_path, read):
    path = tmp_path / "comments.txt"
    path.write_text("## only a comment\n")
    with pytest.raises(InputError, match=f"No PLINK metadata in {path}"):
        read(str(path))


def test_require_input_file_passes_existing_paths_urls_and_buffers(tmp_path):
    existing = tmp_path / "a.tsv"
    existing.write_text("x\n")
    for source in (existing, str(existing), "https://example.org/a.tsv", pd.DataFrame()):
        assert require_input_file(source, "Table") is None
    with pytest.raises(InputError, match=f"^Table file not found: {tmp_path / 'b.tsv'}$"):
        require_input_file(tmp_path / "b.tsv", "Table")
