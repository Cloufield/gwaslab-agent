"""Deterministic synthetic GWAS, QTL and reference panels for SMR comparisons."""

from dataclasses import dataclass
from pathlib import Path
from struct import pack

import numpy as np
import pandas as pd
from scipy.special import ndtr


@dataclass(frozen=True)
class SmrCase:
    bed: Path
    besd: Path
    qtl: Path
    gwas: Path
    gwas_ma: Path
    calls: np.ndarray


def write_besd(prefix, variants, probes, effects, *, kind=3):
    """Encode synthetic ESI/EPI and dense or sparse BESD effects."""
    esi = variants.assign(DISTANCE=0)[["CHR", "SNPID", "DISTANCE", "POS", "EA", "NEA", "EAF"]]
    epi = probes.assign(DISTANCE=0, STRAND="+")[["PROBE_CHR", "PROBE_ID", "DISTANCE", "PROBE_POS", "GENE", "STRAND"]]
    esi.to_csv(prefix.with_suffix(".esi"), sep="\t", header=False, index=False, na_rep="NA")
    epi.to_csv(prefix.with_suffix(".epi"), sep="\t", header=False, index=False, na_rep="NA")
    header = pack("<I", kind)
    if kind in (3, 5):
        header += pack("<15i", -9, len(variants), len(probes), *([-9] * 12))
    if kind in (0, 5):
        values = np.full((len(probes), 2, len(variants)), -9, dtype="<f4")
        for index, (row_ids, beta, se) in enumerate(effects):
            values[index, 0, row_ids], values[index, 1, row_ids] = beta, se
        payload = values.tobytes()
    else:
        offsets = [0]
        row_ids, values = [], []
        for rows, beta, se in effects:
            offsets.extend((offsets[-1] + len(rows), offsets[-1] + 2 * len(rows)))
            row_ids.extend((rows, rows))
            values.extend((beta, se))
        payload = (pack("<Q", offsets[-1]) + np.asarray(offsets, dtype="<u8").tobytes()
                   + np.concatenate(row_ids).astype("<u4").tobytes()
                   + np.concatenate(values).astype("<f4").tobytes())
    prefix.with_suffix(".besd").write_bytes(header + payload)


def _write_bed(prefix, calls, variants):
    n_variants, n_ref = calls.shape
    code = np.array([3, 2, 0], dtype=np.uint8)[np.maximum(calls, 0)]
    code[calls < 0] = 1
    code = np.pad(code, ((0, 0), (0, -n_ref % 4)))
    packed = np.bitwise_or.reduce(code.reshape(n_variants, -1, 4) << np.array([0, 2, 4, 6], dtype=np.uint8), axis=2)
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01" + packed.tobytes())
    variants.assign(DISTANCE=0, EA="A", NEA="G")[["CHR", "SNPID", "DISTANCE", "POS", "EA", "NEA"]].to_csv(
        prefix.with_suffix(".bim"), sep="\t", header=False, index=False)
    prefix.with_suffix(".fam").write_text("".join(f"0 s{i} 0 0 0 -9\n" for i in range(n_ref)))


def make_smr_case(directory, *, samples=512, blocks=1, repeats=1, kind=3):
    """Each block includes valid, heterogeneous, underpowered and weak probes."""
    directory.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(9325)
    all_variants, all_calls, all_gwas, all_probes, all_qtl, effects = [], [], [], [], [], []
    for block in range(blocks):
        lead = rng.binomial(2, 0.43, samples)
        correlated = [np.where(rng.random(samples) < proportion, lead, rng.binomial(2, 0.43, samples))
                      for proportion in (0.58, 0.75, 0.65)]
        calls = np.vstack([lead, correlated[0], 2 - correlated[1], rng.binomial(2, 0.43, samples),
                           correlated[0], correlated[2], rng.binomial(2, 0.43, samples), np.zeros(samples)])
        calls = calls.astype(np.int8)
        calls[2, :11] = -9
        all_calls.append(calls)
        eaf = np.ma.masked_less(calls, 0).mean(axis=1).data / 2
        allele = np.array(["A", "A", "G", "A", "A", "A", "A", "A"])
        variants = pd.DataFrame({"CHR": 1 + block // 32, "SNPID": [f"rs{1000 + 8 * block + i}" for i in range(8)],
                                 "POS": 100_000 + 5_000_000 * (block % 32) + np.arange(8) * 1_000,
                                 "EA": allele, "NEA": np.where(allele == "A", "G", "A"),
                                 "EAF": np.where(allele == "A", eaf, 1 - eaf)})
        all_variants.append(variants)
        dose_aligned = np.array([0.28, 0.16, 0.13, 0.075, 0.14, 0.11, 0.12, 0.21])
        # GWAS effects are coded to G on variants 0 and 5, which tests GWAS allele swaps.
        flips = np.array([True, False, False, False, False, True, False, False])
        gwas = variants.assign(EA=np.where(flips, variants.NEA, variants.EA),
                               NEA=np.where(flips, variants.EA, variants.NEA),
                               EAF=np.where(flips, 1 - variants.EAF, variants.EAF),
                               BETA=np.where(flips, -dose_aligned, dose_aligned), SE=0.021)
        all_gwas.append(gwas)
        group = [
            ("shared", np.arange(7), [0.56, 0.31, 0.28, 0.18, 0.27, 0.24, 0.23]),
            ("heterogeneous", np.arange(7), [0.49, -0.32, 0.31, 0.15, 0.25, -0.22, 0.21]),
            ("few", np.array([0, 1]), [0.42, 0.22]),
            ("weak", np.arange(4), [0.04, 0.035, -0.03, 0.02]),
        ]
        for repeat in range(repeats):
            for name, indices, beta in group:
                probe = {"PROBE_ID": f"{name}_{block}_{repeat}", "PROBE_CHR": variants.CHR.iat[0],
                         "PROBE_POS": variants.POS.iat[0], "GENE": f"gene{block}"}
                beta = np.array(beta, dtype=np.float32)
                se = np.full(len(beta), 0.022, dtype=np.float32)
                all_probes.append(probe)
                effects.append((indices + 8 * block, beta, se))
                all_qtl.append(variants.iloc[indices].assign(**probe, BETA=beta.astype(float), SE=se.astype(float)))
    reference = directory / "reference"
    calls = np.vstack(all_calls)
    variants = pd.concat(all_variants, ignore_index=True)
    _write_bed(reference, calls, variants)
    besd = directory / "molecular"
    write_besd(besd, variants, pd.DataFrame(all_probes), effects, kind=kind)
    qtl = directory / "qtl.tsv"
    pd.concat(all_qtl).to_csv(qtl, sep="\t", index=False)
    gwas = directory / "gwas.tsv"
    data = pd.concat(all_gwas, ignore_index=True)
    data.to_csv(gwas, sep="\t", index=False)
    ma = directory / "gwas.ma"
    data.assign(p=2 * ndtr(-np.abs(data.BETA / data.SE)), N=20_000).rename(
        columns={"SNPID": "SNP", "EA": "A1", "NEA": "A2", "EAF": "freq", "BETA": "b", "SE": "se"}
    )[["SNP", "A1", "A2", "freq", "b", "se", "p", "N"]].to_csv(ma, sep="\t", index=False)
    return SmrCase(reference, besd, qtl, gwas, ma, calls)


def official_smr_args(executable, case, out):
    """Use the same per-variant frequency QC and default method as the native op."""
    return [str(executable), "--bfile", str(case.bed), "--gwas-summary", str(case.gwas_ma),
            "--beqtl-summary", str(case.besd), "--out", str(out), "--thread-num", "1", "--heidi-mtd", "1",
            "--diff-freq", "0.2", "--diff-freq-prop", "1", "--cis-wind", "2000", "--peqtl-smr", "5e-8",
            "--peqtl-heidi", "0.0015654", "--ld-lower-limit", "0.05", "--ld-upper-limit", "0.9",
            "--heidi-min-m", "3", "--heidi-max-m", "20", "--max_num_ld", "500"]


def compare_smr_results(native, official):
    """Compare native results with official SMR output.

    The SMR test itself (effect, SE, P) must agree at the precision of the official output.
    HEIDI is not required to match digit for digit: GWASLab computes the HEIDI tail exactly
    (Imhof) where SMR uses an approximation, and its LD pruning keeps the stronger QTL
    variant of a high-LD pair (development/cleanroom/smr/SPEC.md §11-12), so the selected
    variants can differ. HEIDI availability must agree; counts, decisions and P-value
    differences are reported for the caller to assert.
    """
    native = native.set_index("PROBE_ID").sort_index()
    official = official.set_index("probeID").sort_index()
    np.testing.assert_array_equal(native.index, official.index)
    np.testing.assert_array_equal(native.SNPID, official.topSNP)
    np.testing.assert_array_equal(native.HEIDI_STATUS, np.where(official.p_HEIDI.isna(), "insufficient_snps", "ok"))
    for actual, expected in [("BETA_SMR", "b_SMR"), ("SE_SMR", "se_SMR"), ("P_SMR", "p_SMR")]:
        np.testing.assert_allclose(native[actual], official[expected], rtol=5e-6, atol=0)
    p_native, p_official = native.P_HEIDI.to_numpy(), official.p_HEIDI.to_numpy()
    both = np.isfinite(p_native) & np.isfinite(p_official)
    n_native = native.N_HEIDI.to_numpy(dtype=float, na_value=np.nan)
    n_official = official.nsnp_HEIDI.to_numpy(dtype=float)
    positive = both & (p_native > 0) & (p_official > 0)
    log_difference = np.abs(np.log10(p_native[positive]) - np.log10(p_official[positive]))
    return {
        "probes_tested": len(native),
        "probes_with_heidi": int(np.isfinite(p_native).sum()),
        "heidi_same_snp_count": int((n_native[both] == n_official[both]).sum()),
        "heidi_same_decision_at_0.01": int(((p_native[both] < 0.01) == (p_official[both] < 0.01)).sum()),
        "heidi_same_decision_at_0.05": int(((p_native[both] < 0.05) == (p_official[both] < 0.05)).sum()),
        "max_abs_p_heidi_difference": float(np.max(np.abs(p_native[both] - p_official[both]), initial=0)),
        "max_log10_p_heidi_difference": float(log_difference.max(initial=0)),
    }
