"""Prepare fixed BBJ and 1000 Genomes EAS inputs for the quantization pilot."""

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab_agent.analysis.ld_matrix import _to_finemapping
from gwaslab_agent.analysis.ldsc import _ldsc_args
from gwaslab_agent.extension.ldsc import ldsc_sumstats as ldsc
from gwaslab_agent.ops.filter import chrom_as_number
from gwaslab_agent.ops.hapmap3 import get_hapmap3

PAX4 = "7:127253550_C_T"
PAX4_POS = 127_253_550
PAX4_WINDOW_KB = 500
SSF = {
    "chromosome": "CHR",
    "base_pair_location": "POS",
    "effect_allele": "EA",
    "other_allele": "NEA",
    "effect_allele_frequency": "EAF",
    "beta": "BETA",
    "standard_error": "SE",
    "p_value": "P",
}
STAT_COLUMNS = ["CHR", "POS", "EA", "NEA", "EAF", "BETA", "SE", "P", "N"]


def source_paths(root: Path) -> dict[str, Path]:
    ref = root / "test/ref"
    examples = root / "examples/0_sample_data"
    return {
        "t2d": ref / "bbj_t2d_hm3_chr7_variants.txt.gz",
        "bmi": examples / "bbj_bmi.txt.gz",
        "height": examples / "bbj_height.txt.gz",
        "pax4_vcf": ref / "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz",
    }


def valid_statistics(frame: pd.DataFrame) -> np.ndarray:
    beta, se = (frame[column].to_numpy(dtype=float) for column in ("BETA", "SE"))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        return np.isfinite(beta) & np.isfinite(se) & (se > 0) & np.isfinite(beta / se)


def qc(frame: pd.DataFrame) -> pd.DataFrame:
    frame = frame.assign(CHR=chrom_as_number(frame["CHR"]))
    keep = valid_statistics(frame) & frame["P"].between(0, 1) & (frame["N"] > 0)
    keep &= frame["CHR"].between(1, 22) & (frame["POS"] > 0)
    return frame.loc[keep].dropna(subset=["EA", "NEA"])


def load_t2d(path: Path, log) -> tuple[pd.DataFrame, pd.DataFrame]:
    frame = pd.read_csv(
        path,
        sep="\t",
        usecols=[*STAT_COLUMNS, "SNPID", "rsID"],
        dtype={"CHR": "string"},
        float_precision="round_trip",
    )
    frame = qc(frame)
    locus = frame.loc[
        (frame["CHR"] == 7)
        & frame["POS"].between(
            PAX4_POS - PAX4_WINDOW_KB * 1000,
            PAX4_POS + PAX4_WINDOW_KB * 1000,
        )
    ].reset_index(drop=True)
    return get_hapmap3(frame, build="19", log=log), locus


def load_quantitative(path: Path, n: int, log) -> pd.DataFrame:
    matched = []
    chunks = pd.read_csv(
        path,
        sep="\t",
        usecols=list(SSF),
        chunksize=2_000_000,
        dtype={"chromosome": "string"},
        float_precision="round_trip",
    )
    for chunk in chunks:
        chunk = qc(chunk.rename(columns=SSF).assign(N=n))
        matched.append(get_hapmap3(chunk, build="19", log=log))
    return pd.concat(matched, ignore_index=True)


def prepare_ldsc(studies: dict[str, pd.DataFrame], ref: Path, log):
    prefix = str(ref / "@")
    args = _ldsc_args(log, ref_ld_chr=prefix, w_ld_chr=prefix)
    scores = ldsc._read_ref_ld(args, log)
    weights = ldsc._read_w_ld(args, log)
    assert len(scores.columns) == len(weights.columns) == 2
    m = ldsc._read_M(args, log, 1)
    scores.columns = ["rsID", "LD"]
    weights.columns = ["rsID", "LD_WEIGHT"]
    reference = scores.merge(weights, on="rsID", validate="one_to_one")
    frozen = {}
    for name, data in studies.items():
        data = data.drop_duplicates("rsID")
        data = reference.merge(data, on="rsID", validate="one_to_one")
        data = data.sort_values(["CHR", "POS", "rsID"]).reset_index(drop=True)
        frozen[name] = data[[*STAT_COLUMNS, "rsID", "LD", "LD_WEIGHT"]]

    bmi, height = (frozen[name].set_index("rsID") for name in ("bmi", "height"))
    common = bmi.index.intersection(height.index, sort=False)
    bmi, height = bmi.loc[common], height.loc[common]
    alleles = bmi["EA"] + bmi["NEA"] + height["EA"] + height["NEA"]
    valid = alleles.isin(ldsc.MATCH_ALLELES)
    signs = np.where(alleles[valid].map(ldsc.FLIP_ALLELES), -1, 1)
    pairs = pd.Series(signs, index=common[valid], name="HEIGHT_SIGN")
    return frozen, pairs, m


def prepare_pax4(
    locus: pd.DataFrame, vcf: Path, scratch: Path, plink: str, plink2: str, log
):
    ref = scratch / "eas_pax4"
    subprocess.run(
        [
            plink2,
            "--vcf",
            str(vcf),
            "--set-all-var-ids",
            "@:#_$r_$a",
            "--new-id-max-allele-len",
            "100",
            "missing",
            "--threads",
            "1",
            "--make-bed",
            "--out",
            str(ref),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    _, files, plink_log = _to_finemapping(
        locus,
        study="BBJ_T2D",
        bfile=str(ref),
        loci=[PAX4],
        out=str(scratch),
        window_kb=PAX4_WINDOW_KB,
        plink=plink,
        plink2=plink2,
        log=log,
    )
    entry = files.iloc[0]
    aligned = pd.read_csv(
        entry["LOCUS_SUMSTATS"], sep="\t", float_precision="round_trip"
    )
    ld = pd.read_csv(entry["LD_R_MATRIX"], sep=r"\s+", header=None).to_numpy(
        dtype=float
    )
    ids = pd.read_csv(str(entry["SNPID_LIST"]).removesuffix(".raw"), header=None)[0]
    pd.testing.assert_series_equal(aligned["SNPID"], ids, check_names=False)
    if ld.shape != (len(aligned), len(aligned)):
        raise ValueError("PAX4 LD does not match the frozen variant order")
    source = locus.drop_duplicates("SNPID").set_index("SNPID").loc[aligned["SNPID"]]
    for column in ("BETA", "SE", "EA", "NEA", "N"):
        np.testing.assert_array_equal(aligned[column], source[column])
    aligned["P"] = source["P"].to_numpy(dtype=float)
    # PLINK emits NaN for the LD of variants without genotype variance in the panel.
    keep = np.isfinite(np.diag(ld)) & (np.diag(ld) > 0)
    ld = ld[np.ix_(keep, keep)]
    if not np.isfinite(ld).all() or not np.allclose(ld, ld.T):
        raise ValueError(
            "PAX4 LD is not finite and symmetric after removing invariant variants"
        )
    dropped = aligned.loc[~keep, "SNPID"].tolist()
    log.write(f"PAX4 variants with undefined LD diagonal: {dropped}")
    aligned = aligned.loc[keep, ["SNPID", *STAT_COLUMNS]].reset_index(drop=True)
    return aligned, ld, plink_log, dropped
