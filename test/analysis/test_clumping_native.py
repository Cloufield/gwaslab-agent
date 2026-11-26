"""Run the native public entries and compare complete clump reports with PLINK 2."""

import sys

import numpy as np
import pandas as pd
import pytest

from _support.cli import checkout_cli_env

from gwaslab_agent import Sumstats, SumstatsMulti, io
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.process import run_process

PARAMETERS = {"clump_p1": 0.005, "clump_p2": 0.01, "clump_r2": 0.5, "clump_kb": 1}


@pytest.fixture
def clump_inputs(tmp_path):
    rows = [
        (1, 100, "first", 0.0005), (1, 101, "neighbor", 0.008),
        (1, 1100, "z_tie", 0.001), (1, 1101, "a_tie", 0.001),
        (1, 1150, "member_at_p2", 0.01), (1, 1200, "at_bin", 0.05),
        (1, 1200, "weak", 0.8), (1, 2100, "right_edge", 0.004),
        (1, 4000, "lead_at_p1", 0.005), (2, 10, "other_chr", 0.0001),
    ]
    frame = pd.DataFrame(rows, columns=["CHR", "POS", "SNPID", "P"]).assign(EA="G", NEA="A")
    samples = [f"s{i}" for i in range(64)]
    gt = ["0|0"] * 22 + ["0|1"] * 20 + ["1|1"] * 21 + ["./."]
    header = ["##fileformat=VCFv4.2", "##reference=GRCh37", "##contig=<ID=1,length=10000>",
              "##contig=<ID=2,length=10000>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples])]
    vcf = tmp_path / "panel.vcf"
    lines = ["\t".join([str(chrom), str(pos), snp, "A", "G", ".", "PASS", ".", "GT", *gt])
             for chrom, pos, snp, _ in rows]
    vcf.write_text("\n".join(header + lines) + "\n")
    for chrom in (1, 2):
        subset = [line for line in lines if line.startswith(f"{chrom}\t")]
        (tmp_path / f"panel{chrom}.vcf").write_text("\n".join(header + subset) + "\n")
    return frame, vcf


def _study(frame):
    return Sumstats(frame, fmt="gwaslab", build="19", verbose=False)


def _make_bed(prefix, frame, matrix, *, nonfounders=()):
    n = matrix.shape[1]
    prefix.with_suffix(".bim").write_text("".join(f"{r.CHR} {r.SNPID} 0 {r.POS} {r.EA} {r.NEA}\n"
                                                for r in frame.itertuples()))
    prefix.with_suffix(".fam").write_text("".join(f"0 s{i} {'s0' if i in nonfounders else '0'} 0 0 -9\n"
                                                for i in range(n)))
    counts = np.pad(matrix, ((0, 0), (0, -n % 4)), constant_values=-9)
    codes = np.take([3, 2, 0, 1], np.where(counts < 0, 3, counts)).reshape(len(frame), -1, 4)
    packed = np.sum(codes << np.arange(0, 8, 2), axis=2).astype(np.uint8)
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01" + packed.tobytes())


@pytest.mark.extra("pysam")
def test_native_vcf_shards_traits_multi_and_cli(clump_inputs, tmp_path, monkeypatch):
    from gwaslab_agent.analysis import clumping

    frame, vcf = clump_inputs
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setattr(clumping, "run_process", lambda *a, **kw: pytest.fail("Native clumping spawned PLINK"))
    study = _study(frame)
    output = tmp_path / "leads.tsv"
    leads = study.clump(vcf=vcf, backend="native", out=output, **PARAMETERS, verbose=False)
    assert leads.SNPID.tolist() == ["first", "z_tie", "right_edge", "lead_at_p1", "other_chr"]
    assert leads.SNPID_bim.tolist() == leads.SNPID.tolist()
    assert study.clumps["plink_log"] == ""
    assert io.read_table(output).SNPID.tolist() == leads.SNPID.tolist()
    raw = study.clumps["clumps_raw"].set_index("SNPID")
    assert raw.loc["z_tie", ["TOTAL", "NONSIG", "S0.05", "S0.01", "SP2"]].tolist() == [4, 2, 1, 1, "a_tie,member_at_p2"]
    shards = _study(frame)
    shards.clump(vcf=tmp_path / "panel@.vcf", backend="native", threads=4, memory=1, **PARAMETERS, verbose=False)
    pd.testing.assert_frame_equal(shards.clumps["clumps_raw"], study.clumps["clumps_raw"])
    traits = _study(pd.concat([frame.assign(TRAIT="a"), frame.assign(TRAIT="b")], ignore_index=True))
    traits.clump(vcf=vcf, backend="native", **PARAMETERS, verbose=False)
    assert traits.clumps["clumps_raw"].groupby("TRAIT").size().tolist() == [5, 5]
    other = _study(frame.assign(P=1.0))
    multi = SumstatsMulti([study, other], names=["first", "second"], verbose=False)
    instruments = multi.clump_multi(vcf=vcf, backend="native", **PARAMETERS, verbose=False)
    assert set(instruments.POS) == set(leads.POS)

    summary = tmp_path / "summary.tsv"
    frame.to_csv(summary, sep="\t", index=False)
    cli_out = tmp_path / "cli.tsv"
    result = run_process([sys.executable, "-m", "gwaslab_agent_cli.main", "loci", "clump", "--in", str(summary),
                          "--input-format", "gwaslab", "--input-build", "19", "--vcf", str(vcf),
                          "--backend", "native", "--clump-p1", ".005", "--clump-r2", ".5", "--clump-kb", "1",
                          "--out", str(cli_out), "--quiet"], env=checkout_cli_env(), timeout=120, check=True)
    assert result.ok and io.read_table(cli_out).SNPID.tolist() == leads.SNPID.tolist()


def test_native_bed_founders_and_exact_ld_cutoff(tmp_path):
    # With these 483 founder calls the maximum-likelihood r² is exactly 0.1.
    counts = np.array([[71, 19, 4], [190, 42, 0], [157, 0, 0]])
    first, second = [np.repeat(axis.ravel(), counts.ravel()) for axis in np.indices((3, 3))]
    matrix = np.vstack([np.r_[first, np.zeros(64, dtype=int)], np.r_[second, np.full(64, 2)]])
    frame = pd.DataFrame({"CHR": 1, "POS": [100, 101], "SNPID": ["a", "b"], "P": [1e-12, 1e-10],
                          "EA": "G", "NEA": "A"})
    prefix = tmp_path / "hardcalls"
    _make_bed(prefix, frame, matrix, nonfounders=range(483, 547))
    study = _study(frame)
    assert study.clump(bfile=prefix, backend="native", clump_r2=0.1, verbose=False).SNPID.tolist() == ["a", "b"]
    assert study.clump(bfile=prefix, backend="native", clump_r2=0.09999, verbose=False).SNPID.tolist() == ["a"]


def test_clump_mr_outcome_filter_runs_before_ld(tmp_path):
    ids = ["missing", "zero_se", "negative_se", "infinite_se", "infinite_beta", "001", "002"]
    p = np.geomspace(1e-12, 1e-8, len(ids))
    frame = pd.DataFrame({"CHR": 1, "POS": [100, 110, 120, 130, 140, 150, 600_000], "SNPID": ids,
                          "EA": "G", "NEA": "A", "P": p, "MLOG10P": -np.log10(p), "EAF": 0.3,
                          "N": 10_000})
    prefix = tmp_path / "reference"
    counts = np.tile([0, 0, 1, 2], 24)
    _make_bed(prefix, frame.assign(SNPID=[f"ref{i}" for i in range(len(ids))]), np.tile(counts, (len(ids), 1)))
    exposure = _study(frame.assign(BETA=0.2, SE=0.02))
    outcome = _study(frame.iloc[1:].assign(BETA=[0.1, 0.1, 0.1, np.inf, 0.1, 0.1],
                                           SE=[0.0, -0.03, np.inf, 0.03, 0.03, 0.03]))
    multi = SumstatsMulti([exposure, outcome], names=["Exposure", "Outcome"], verbose=False)
    options = {"bfile": str(prefix), "backend": "native", "clump_r2": 0.1, "verbose": False}

    original = multi.data.copy()
    assert multi.clump_multi(**options).SNPID.tolist() == ["missing", "002"]
    leads = multi.clump_multi(require_outcome=True, scaled=True, **options)
    assert leads.SNPID.tolist() == ["001", "002"]
    outputs = multi.run_two_sample_mr(instruments=leads, methods=["mr_ivw"], out=tmp_path / "mr", verbose=False)
    result = pd.read_csv(outputs["mr"])
    assert result["nsnp"].tolist() == [2]
    np.testing.assert_allclose(result["b"], [0.5])
    pd.testing.assert_frame_equal(multi.data, original)

    gsf, exported = tmp_path / "pair.gsf", tmp_path / "leads.tsv"
    multi.to_gsf(gsf, verbose=False)
    cli = [sys.executable, "-m", "gwaslab_agent_cli.main"]
    result = run_process([*cli, "loci", "clump-multi", "--in", str(gsf), "--bfile", str(prefix),
                          "--backend", "native", "--require-outcome", "--out", str(exported), "--quiet"],
                         env=checkout_cli_env(), timeout=120, check=True)
    assert result.ok
    result = run_process([*cli, "analysis", "run-two-sample-mr", "--in", str(gsf),
                          "--instruments", str(exported), "--out", str(tmp_path / "mr-cli"),
                          "--methods", "mr_ivw", "--quiet"], env=checkout_cli_env(), timeout=120, check=True)
    assert result.ok
    report, = (tmp_path / "mr-cli").glob("*.mr")
    assert pd.read_csv(report)["nsnp"].tolist() == [2]

    multi.data["SE_2"] = np.nan
    empty = multi.clump_multi(require_outcome=True, **options)
    assert empty.empty
    assert list(empty) == list(multi.data)
    assert multi.run_two_sample_mr(instruments=empty, out=tmp_path / "empty", verbose=False) == {}
    multi.data.drop(columns="SE_2", inplace=True)
    with pytest.raises(InputError, match="require_outcome=True needs SE_2"):
        multi.clump_multi(require_outcome=True, **options)


@pytest.mark.tool("plink2")
def test_calculate_prs_uses_explicit_clump_weights(tmp_path):
    frame = pd.DataFrame({"CHR": 1, "POS": [100, 150], "SNPID": ["lead", "member"],
                          "EA": "G", "NEA": "A", "P": [1e-10, 1e-8], "BETA": [0.5, 0.75]})
    counts = np.tile([0, 0, 1, 2], 24)
    reference, target = tmp_path / "ld", tmp_path / "target"
    _make_bed(reference, frame, np.tile(counts, (len(frame), 1)))
    _make_bed(target, frame.assign(SNPID=["001", "002"]), np.tile(counts, (len(frame), 1)))
    study = _study(frame)
    leads = study.clump(bfile=reference, backend="native", verbose=False)
    assert leads.SNPID.tolist() == ["lead"]

    options = {"bfile": str(target), "verbose": False}
    default = study.calculate_prs(**options)
    assert default["DENOM"].eq(4).all()
    np.testing.assert_allclose(default["SCORE1_SUM"], 1.25 * counts)
    original = leads.copy()
    subset = study.calculate_prs(weights=leads, **options)
    assert subset["DENOM"].eq(2).all()
    np.testing.assert_allclose(subset["SCORE1_SUM"], 0.5 * counts)
    pd.testing.assert_frame_equal(leads, original)
    assert study.meta["gwaslab"]["steps"][-1]["replayable"] is False
    with pytest.raises(InputError, match="No variants in the score weights"):
        study.calculate_prs(weights=leads.iloc[:0], **options)

    # PLINK's raw report must map literal reference IDs back to the original GWAS IDs.
    external = study.clump(bfile=str(target), backend="plink2", verbose=False)
    assert external["SNPID"].tolist() == ["lead"]
    assert external["SNPID_bim"].tolist() == ["001"]
    assert study.clumps["clumps_raw"]["SP2"].tolist() == ["002"]
    pd.testing.assert_frame_equal(study.calculate_prs(weights=external, **options), subset)

    weights, source, output = tmp_path / "weights.tsv", tmp_path / "study.gsf", tmp_path / "scores.tsv"
    io.write_table(leads.assign(SNPID="001"), weights)
    study.save(fmt="gsf", out=source, verbose=False)
    result = run_process([sys.executable, "-m", "gwaslab_agent_cli.main", "prs", "calculate-prs", "--in", str(source),
                          "--weights", str(weights), "--id-to-use", "SNPID", "--bfile", str(target),
                          "--out", str(output), "--quiet"], env=checkout_cli_env(), timeout=120, check=True)
    assert result.ok
    exported = io.read_table(output)
    np.testing.assert_allclose(exported["SCORE1_SUM"], subset["SCORE1_SUM"])
    np.testing.assert_array_equal(exported["DENOM"], subset["DENOM"])


def test_native_bed_memory_mapped_workspace(tmp_path, monkeypatch):
    from gwaslab_agent.analysis import clumping_native

    frame = pd.DataFrame({"CHR": 1, "POS": np.arange(1, 2201), "SNPID": [f"v{i}" for i in range(2200)],
                          "P": 1e-9, "EA": "G", "NEA": "A"})
    prefix = tmp_path / "hardcalls"
    _make_bed(prefix, frame, np.tile(np.tile([0, 1, 1, 2], 256), (len(frame), 1)))
    opens = []
    memmap = np.memmap

    def record(path, **kwargs):
        opens.append(path)
        return memmap(path, **kwargs)

    monkeypatch.setattr(clumping_native.np, "memmap", record)
    study = _study(frame)
    assert study.clump(bfile=prefix, backend="native", memory=1, verbose=False).SNPID.tolist() == ["v0"]
    assert [path.name for path in opens] == ["hardcalls"]
    assert not opens[0].parent.exists()


@pytest.mark.extra("pysam")
def test_vcf_gt_phase_changes_ld(clump_inputs):
    frame, vcf = clump_inputs
    header = [line for line in vcf.read_text().splitlines() if line.startswith("#")]
    frame = frame.iloc[:2].assign(P=[1e-9, 1e-8])
    positions = ("1\t100\tfirst", "1\t101\tneighbor")
    calls = (["0|1"] * 64, ["0|1"] * 32 + ["1|0"] * 32)
    rows = ["\t".join([site, "A", "G", ".", "PASS", ".", "GT", *gt])
            for site, gt in zip(positions, calls, strict=True)]
    vcf.write_text("\n".join(header + rows) + "\n")
    study = _study(frame)
    assert study.clump(vcf=vcf, backend="native", clump_r2=0.5, verbose=False).SNPID.tolist() == ["first", "neighbor"]
    vcf.write_text(vcf.read_text().replace("0|1", "0/1").replace("1|0", "0/1"))
    assert study.clump(vcf=vcf, backend="native", clump_r2=0.5, verbose=False).SNPID.tolist() == ["first"]


@pytest.mark.extra("pgenlib")
def test_native_pgen_hardcall_fast_path_preserves_phase(tmp_path, monkeypatch):
    import pgenlib

    from gwaslab_agent.io.formats.plink import _PlinkGenotypeReader

    prefix = tmp_path / "phased"
    with pgenlib.PgenWriter(bytes(prefix.with_suffix(".pgen")), 64, variant_ct=2,
                            hardcall_phase_present=True) as writer:
        writer.append_alleles(np.tile([0, 1], 64).astype(np.int32), all_phased=True)
        writer.append_alleles(np.r_[np.tile([0, 1], 32), np.tile([1, 0], 32)].astype(np.int32), all_phased=True)
    prefix.with_suffix(".pvar").write_text("#CHROM\tPOS\tID\tREF\tALT\n1\t100\ta\tA\tG\n1\t101\tb\tA\tG\n")
    prefix.with_suffix(".psam").write_text("#IID\n" + "".join(f"s{i}\n" for i in range(64)))
    frame = pd.DataFrame({"CHR": 1, "POS": [100, 101], "SNPID": ["a", "b"], "P": [1e-12, 1e-10],
                          "EA": "G", "NEA": "A"})

    def unexpected(*args, **kwargs):
        pytest.fail("Hardcall-only PGEN should skip dosage decoding")

    monkeypatch.setattr(_PlinkGenotypeReader, "haplotype_dosages", unexpected)
    report = _study(frame).clump(pfile=prefix, backend="native", clump_r2=0.5, verbose=False)
    assert report.SNPID.tolist() == ["a", "b"]


@pytest.mark.tool("plink2")
@pytest.mark.extra("pysam", "pgenlib")
@pytest.mark.parametrize("fmt", ["vcf", "bfile", "pfile", "dosage", "phased_dosage"])
@pytest.mark.parametrize("scaled", [False, True])
def test_native_report_matches_plink2(clump_inputs, tmp_path, fmt, scaled):
    import pgenlib

    frame, vcf = clump_inputs
    assoc = pd.concat([frame, frame.loc[[0, 3]].assign(P=0.003)]).iloc[::-1]
    assoc = assoc.assign(MLOG10P=-np.log10(assoc.P))
    pcol = "MLOG10P" if scaled else "P"
    assoc[["SNPID", pcol]].to_csv(tmp_path / "associations.tsv", index=False, sep="\t")
    reference = tmp_path / "oracle"
    ref_format = "bfile" if fmt == "bfile" else "pfile"
    if fmt == "dosage":
        with pgenlib.PgenWriter(bytes(reference.with_suffix(".pgen")), 64, variant_ct=len(frame),
                                dosage_present=True) as writer:
            for i in range(len(frame)):
                row = np.tile(np.array([0.25, 0.625, 1.375, 1.75], np.float32), 16)
                writer.append_dosages(row if i % 3 else np.roll(row, 1))
        frame[["CHR", "POS", "SNPID", "NEA", "EA"]].rename(
            columns={"CHR": "#CHROM", "SNPID": "ID", "NEA": "REF", "EA": "ALT"},
        ).to_csv(reference.with_suffix(".pvar"), index=False, sep="\t")
        reference.with_suffix(".psam").write_text("#IID\n" + "".join(f"s{i}\n" for i in range(64)))
    else:
        conversion = "--make-bed" if fmt == "bfile" else "--make-pgen"
        dosage = []
        if fmt == "phased_dosage":
            lines = vcf.read_text().splitlines()
            extra = ['##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">',
                     '##FORMAT=<ID=HDS,Number=2,Type=Float,Description="Phased dosage">']
            data = []
            for i, line in enumerate(line for line in lines if not line.startswith("#")):
                fields = line.split("\t")
                if i % 4:
                    pairs = [(0, 0.1), (0.1, 0.875), (0.8, 0.95), (0.9, 0.1)]
                    pairs = pairs[i % 3:] + pairs[:i % 3]
                    fields[8] = "GT:DS:HDS"
                    fields[9:] = [f"{gt}:{a + b}:{a},{b}" for gt, (a, b) in zip(fields[9:], pairs * 16)]
                data.append("\t".join(fields))
            vcf.write_text("\n".join([*lines[:1], *extra, *[line for line in lines[1:] if line.startswith("#")], *data]) + "\n")
            dosage = ["dosage=HDS"]
        run_process(["plink2", "--vcf", str(vcf), *dosage, conversion, "--out", str(reference)], check=True)
    pflags = (["--clump-log10", "--clump-log10-p1", str(-np.log10(0.005)), "--clump-log10-p2", "2"]
              if scaled else ["--clump-p1", ".005", "--clump-p2", ".01"])
    expected_file = tmp_path / "expected"
    run_process(["plink2", "--" + ref_format, str(reference), "--clump", str(tmp_path / "associations.tsv"),
                 "--clump-id-field", "SNPID", "--clump-p-field", pcol, "--clump-r2", ".5", "--clump-kb", "1",
                 *pflags, "--out", str(expected_file)], check=True)
    expected = pd.read_table(expected_file.with_suffix(".clumps")).rename(columns={"#CHROM": "CHR", "ID": "SNPID"})
    study = _study(assoc)
    source = {"vcf": vcf} if fmt == "vcf" else {ref_format: reference}
    study.clump(**source, backend="native", scaled=scaled, **PARAMETERS, verbose=False)
    actual = study.clumps["clumps_raw"]
    expected = expected.sort_values(["CHR", "POS"], ignore_index=True)
    pd.testing.assert_frame_equal(actual, expected, check_dtype=False, rtol=5e-6)


@pytest.mark.extra("pysam")
def test_native_rejects_matched_multiallelic_variant(clump_inputs):
    frame, vcf = clump_inputs
    vcf.write_text(vcf.read_text().replace("first\tA\tG\t", "first\tA\tG,C\t"))
    with pytest.raises(InputError, match=r"multiallelic.*first.*plink2"):
        _study(frame).clump(vcf=vcf, backend="native", **PARAMETERS, verbose=False)
