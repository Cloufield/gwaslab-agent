"""Batch cis-SMR and HEIDI from aligned GWAS, molecular QTL and signed LD."""

from contextlib import nullcontext
from dataclasses import dataclass
from numbers import Integral

import numpy as np
import pandas as pd
from scipy.special import ndtr

from gwaslab_agent.algorithm.core.smr_statistics import heidi_candidates, heidi_p, heidi_prune, smr_wald, strongest_heidi
from gwaslab_agent.analysis.ld_sources import _variant_keys
from gwaslab_agent.analysis.ld_validation import validate_correlation
from gwaslab_agent.analysis.smr_ld import open_smr_ld
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.io.formats.besd import open_besd
from gwaslab_agent.io.registry import resolve_format
from gwaslab_agent.io.table import read_table
from gwaslab_agent.schema.build import resolve_build
from gwaslab_agent.schema.chromosomes import contig_number

_VARIANT = ["CHR", "POS", "EA", "NEA"]
_PROBE = ["PROBE_ID", "PROBE_CHR", "PROBE_POS", "GENE"]
_EFFECT = ["BETA", "SE", "EAF"]
_QTL_LONG = [*_PROBE[:3], *_VARIANT, "SNPID", "BETA", "SE"]
_EMPTY_INDICES = np.empty(0, dtype=np.int64)
_RESULT_TYPES = {
    "PROBE_ID": "string", "PROBE_CHR": "Int64", "PROBE_POS": "Int64", "GENE": "string",
    "SNPID": "string", "CHR": "Int64", "POS": "Int64", "EA": "string", "NEA": "string",
    "EAF_QTL": "float64", "EAF_GWAS": "float64", "EAF_LD": "float64",
    "BETA_QTL": "float64", "SE_QTL": "float64", "P_QTL": "float64",
    "BETA_GWAS": "float64", "SE_GWAS": "float64", "P_GWAS": "float64",
    "BETA_SMR": "float64", "SE_SMR": "float64", "P_SMR": "float64",
    "P_HEIDI": "float64", "N_HEIDI": "Int64", "HEIDI_STATUS": "string",
}


@dataclass(frozen=True)
class SmrOptions:
    """Thresholds for the SMR instrument and the HEIDI candidate set."""

    heidi: bool
    cis_window_kb: int
    p_qtl_smr: float
    p_qtl_heidi: float
    ld_lower_r2: float
    ld_upper_r2: float
    heidi_min_snps: int
    heidi_max_snps: int
    max_ld_snps: int
    diff_freq: float
    batch_size: int

    def validate(self):
        for name in ("cis_window_kb", "heidi_min_snps", "heidi_max_snps", "max_ld_snps", "batch_size"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, Integral):
                raise UsageError(f"SMR {name} must be an integer")
        if not (0 < self.p_qtl_smr < 1 and 0 < self.p_qtl_heidi < 1 and 0 < self.diff_freq <= 1):
            raise UsageError("SMR P-value and frequency thresholds are outside their valid range")
        if not 0 <= self.ld_lower_r2 < self.ld_upper_r2 <= 1:
            raise UsageError("Require 0 <= ld_lower_r2 < ld_upper_r2 <= 1")
        if not 2 <= self.heidi_min_snps <= self.heidi_max_snps <= self.max_ld_snps:
            raise UsageError("Require 2 <= heidi_min_snps <= heidi_max_snps <= max_ld_snps")
        if self.cis_window_kb <= 0 or self.batch_size <= 0:
            raise UsageError("SMR cis_window_kb and batch_size must be positive")


def _need(table, columns, source):
    if missing := set(columns) - set(table):
        raise InputError(f"{source} is missing columns: {', '.join(sorted(missing))}")


def _chromosomes(series, species, build):
    labels = series.astype("string")
    labels = labels.str.replace(r"^([0-9]+)\.0+$", r"\1", regex=True)
    lookup = {label: contig_number(label, species, build) for label in labels.dropna().unique()}
    return labels.map(lookup).astype("Int64")


def _positions(series):
    pos = pd.to_numeric(series, errors="coerce").astype(float)
    valid = pos.between(1, 2**53 - 1) & pos.eq(np.floor(pos))
    return pos.where(valid).astype("Int64")


def _variants(table, species, build):
    columns = [*_VARIANT, *[col for col in ["SNPID", *_EFFECT] if col in table]]
    variants = table.loc[:, columns].copy()
    variants["CHR"] = _chromosomes(variants["CHR"], species, build)
    variants["POS"] = _positions(variants["POS"])
    for column in ("EA", "NEA"):
        variants[column] = variants[column].astype("string").str.strip().str.upper()
    valid = (variants["CHR"].notna() & variants["POS"].notna() & variants["EA"].ne(variants["NEA"])
             & variants["EA"].str.fullmatch("[ACGT]+") & variants["NEA"].str.fullmatch("[ACGT]+"))
    return variants.loc[valid.fillna(False)]


def _effects(table):
    effects = table.reindex(columns=_EFFECT).apply(pd.to_numeric, errors="coerce").astype(float)
    effects["EAF"] = effects["EAF"].where(effects["EAF"].between(0, 1))
    return effects


def _valid_effects(beta, se):
    return np.isfinite(beta) & np.isfinite(se) & (se > 0)


class _VariantIndex:
    def __init__(self, variants, label):
        keys = _variant_keys(variants, "EA", "NEA")
        unique = ~keys.duplicated(keep=False)
        self.ambiguous = keys[~unique].unique()
        self.positions = pd.Series(variants.index.to_numpy(dtype=np.int64)[unique], index=keys[unique])
        self.label = label

    def lookup(self, keys):
        if len(self.ambiguous) and (ambiguous := keys.intersection(self.ambiguous)).size:
            raise InputError(f"Ambiguous {self.label} variants at {ambiguous[0]}")
        return self.positions.reindex(keys, fill_value=-1).to_numpy(dtype=np.int64)


class _StudyMatch:
    def __init__(self, gwas, reference, species, build):
        _need(gwas, [*_VARIANT, "BETA", "SE"], "GWAS")
        variants = _variants(gwas.reset_index(drop=True), species, build)
        self.gwas_effects = _effects(variants)
        valid = _valid_effects(self.gwas_effects["BETA"], self.gwas_effects["SE"])
        self.gwas_index = _VariantIndex(variants.loc[valid], "GWAS")
        self.gwas_ea = variants["EA"]
        self.reference = reference
        if reference is not None:
            ref = reference.variants.rename(columns={"EA": "STUDY_EA", "NEA": "STUDY_NEA",
                                                      "COUNTED_ALLELE": "EA", "OTHER_ALLELE": "NEA"})
            variants = _variants(ref.reset_index(drop=True), species, build)
            self.ref_index = _VariantIndex(variants, "LD reference")
            self.ref_ea = variants["EA"]

    def align(self, variants):
        ids = variants["SNPID"].astype("string").str.strip()
        variants = variants.loc[ids.notna() & ~ids.isin(["", "NA", "-9", "."])]
        keys = _variant_keys(variants, "EA", "NEA")
        gwas_rows = self.gwas_index.lookup(keys)
        ref_rows = self.ref_index.lookup(keys) if self.reference is not None else np.full(len(keys), -1)
        keep = (gwas_rows >= 0) & ((ref_rows >= 0) if self.reference is not None else True)
        variants = variants.iloc[keep].copy()
        variants["SNPID"] = ids.loc[variants.index]
        ea = variants["EA"].to_numpy(dtype=str)
        gwas_rows = gwas_rows[keep]
        direction = np.where(ea == self.gwas_ea.loc[gwas_rows].to_numpy(dtype=str), 1, -1)
        beta, se, eaf = self.gwas_effects.loc[gwas_rows].to_numpy().T
        variants["BETA_GWAS"] = direction * beta
        variants["SE_GWAS"] = se
        variants["EAF_GWAS"] = np.where(direction > 0, eaf, 1 - eaf)
        variants["GWAS_ROW"] = gwas_rows
        variants["REF_ROW"] = ref_rows[keep]
        variants["REF_SIGN"] = (np.where(ea == self.ref_ea.loc[ref_rows[keep]].to_numpy(dtype=str), 1, -1)
                                if self.reference is not None else 1)
        return variants


def _probes(table, species, build):
    probes = table.reindex(columns=_PROBE).copy()
    probes["PROBE_ID"] = probes["PROBE_ID"].astype("string").str.strip()
    probes["PROBE_CHR"] = _chromosomes(probes["PROBE_CHR"], species, build)
    probes["PROBE_POS"] = _positions(probes["PROBE_POS"])
    probes["GENE"] = probes["GENE"].replace({"NA": None, "-9": None, "": None, ".": None}).astype("string")
    if probes[_PROBE[:3]].isna().any().any() or probes["PROBE_ID"].eq("").any():
        raise InputError("QTL probes need a nonempty ID, recognized chromosome and positive position")
    return probes


def _variant_arrays(table):
    return {col: (table[col].to_numpy(dtype=np.int64) if col in ("CHR", "POS") else table[col].to_numpy())
            for col in table}


def _in_cis(variants, indices, probe, window):
    return ((variants["CHR"][indices] == probe.PROBE_CHR)
            & (np.abs(variants["POS"][indices] - probe.PROBE_POS) <= window))


def _long_probes(path, match, species, build, window):
    fmt = resolve_format(path, "table")
    if fmt not in ("tsv", "csv", "parquet"):
        raise InputError("QTL long table must be TSV, CSV or Parquet")
    columns = {*_QTL_LONG, "GENE", "EAF"}
    args = {} if fmt == "parquet" else {"usecols": columns.__contains__,
                                         "dtype": dict.fromkeys(["PROBE_ID", "SNPID", "EA", "NEA", "GENE"], "string")}
    try:
        table = read_table(path, format=fmt, **args)
    except (OSError, ValueError) as exc:
        raise InputError(f"Could not read QTL long table {path}: {exc}") from exc
    _need(table, _QTL_LONG, "QTL long table")
    probe_meta = _probes(table, species, build)
    probe_rows = probe_meta.drop_duplicates()
    if probe_rows["PROBE_ID"].duplicated().any():
        raise InputError("QTL long table contains conflicting metadata for the same PROBE_ID")
    variants = _variants(table, species, build)
    aligned = match.align(variants)
    aligned[_EFFECT] = _effects(aligned)
    groups = aligned.groupby(probe_meta["PROBE_ID"], sort=False).indices
    variants = _variant_arrays(aligned)
    for probe in probe_rows.itertuples(index=False):
        indices = groups.get(probe.PROBE_ID, _EMPTY_INDICES)
        indices = indices[_in_cis(variants, indices, probe, window)]
        yield probe, variants, indices, variants["BETA"][indices], variants["SE"][indices]


def _besd_probes(dataset, match, species, build, window):
    probes = _probes(dataset.probes, species, build)
    variants = _variants(dataset.variants, species, build)
    aligned = match.align(variants)
    aligned["EAF"] = _effects(aligned)["EAF"]
    to_aligned = np.full(len(dataset.variants), -1, dtype=np.int64)
    to_aligned[aligned.index] = np.arange(len(aligned))
    by_chromosome = {}
    for chromosome, group in aligned.groupby("CHR", sort=False):
        ordered = group["POS"].sort_values(kind="stable")
        by_chromosome[chromosome] = ordered.to_numpy(dtype=np.int64), ordered.index.to_numpy(dtype=np.int64)
    variants = _variant_arrays(aligned)
    for index, probe in enumerate(probes.itertuples(index=False)):
        if probe.PROBE_CHR not in by_chromosome:
            yield probe, variants, _EMPTY_INDICES, _EMPTY_INDICES, _EMPTY_INDICES
            continue
        bp, rows = by_chromosome[probe.PROBE_CHR]
        lo = bp.searchsorted(probe.PROBE_POS - window, side="left")
        hi = bp.searchsorted(probe.PROBE_POS + window, side="right")
        positions, beta, se = dataset.read_probe(index, dense_indices=np.sort(rows[lo:hi]))
        indices = to_aligned[positions]
        matched = np.flatnonzero(indices >= 0)
        selected = matched[_in_cis(variants, indices[matched], probe, window)]
        yield probe, variants, indices[selected], beta[selected].astype(float), se[selected].astype(float)


def _frequency_qc(variants, indices, reference, threshold):
    qtl, gwas = (variants[col][indices] for col in ("EAF", "EAF_GWAS"))
    valid = ~(np.abs(qtl - gwas) > threshold)
    eaf = np.full(len(indices), np.nan)
    if reference is not None:
        eaf, polymorphic = reference.frequencies(variants["REF_ROW"][indices])
        eaf = np.where((eaf < 0) | (eaf > 1), np.nan, eaf)
        eaf = np.where(variants["REF_SIGN"][indices] > 0, eaf, 1 - eaf)
        valid &= polymorphic & ~(np.abs(eaf - qtl) > threshold) & ~(np.abs(eaf - gwas) > threshold)
    return valid, eaf


def _heidi_instruments(z, reference, rows, options):
    candidates = heidi_candidates(z, options.p_qtl_heidi, options.max_ld_snps)
    if len(candidates) < options.heidi_min_snps:
        return candidates[:0], None
    lead = np.argmax(np.abs(z[candidates]))
    if options.ld_upper_r2 < 1 or options.ld_lower_r2 > 0:
        r = reference.lead_ld(rows[candidates[lead]], rows[candidates])
        if (not np.isfinite(r).all() or np.any(np.abs(r) > 1 + 1e-5)
                or abs(r[lead] - 1) > 1e-5):
            raise InputError("Invalid signed LD for the anchor")
        r2 = r**2
        keep = (options.ld_lower_r2 <= r2) & (r2 <= options.ld_upper_r2)
        keep[lead] = True
        candidates = candidates[keep]
    if len(candidates) < options.heidi_min_snps:
        return candidates[:0], None
    # Strongest QTL first, so that pruning, which keeps the lower index of a tied pair,
    # keeps the stronger instrument.
    candidates = candidates[np.argsort(-np.abs(z[candidates]), kind="stable")]
    ld = validate_correlation(reference.square_ld(rows[candidates]), len(candidates))
    kept = heidi_prune(ld, options.ld_upper_r2) if options.ld_upper_r2 < 1 else np.arange(len(candidates))
    if len(kept) < options.heidi_min_snps:
        return candidates[:0], None
    indices = strongest_heidi(kept, z[candidates], options.heidi_max_snps)
    return candidates[indices], ld[np.ix_(indices, indices)]


def _test_heidi(variants, rows, beta, se, z, reference, options):
    try:
        indices, ld = _heidi_instruments(z, reference, variants["REF_ROW"][rows], options)
    except InputError:
        return np.nan, None, "invalid_ld"
    if ld is None:
        return np.nan, None, "insufficient_snps"
    selected = rows[indices]
    direction = variants["REF_SIGN"][selected]
    ld = ld * direction[:, None] * direction
    result = heidi_p(beta[indices], se[indices], variants["BETA_GWAS"][selected], variants["SE_GWAS"][selected],
                     ld, int(np.argmax(np.abs(z[indices]))))
    return (result, len(indices), "ok") if np.isfinite(result) else (np.nan, None, "numerical_failure")


def _test_probe(probe, variants, indices, beta, se, reference, options):
    if not len(indices):
        return None
    if np.unique(variants["GWAS_ROW"][indices]).size != len(indices):
        raise InputError(f"QTL has duplicate variant matches for probe {probe.PROBE_ID}")
    valid = _valid_effects(beta, se)
    indices, beta, se = indices[valid], beta[valid], se[valid]
    z = beta / se
    if not len(z) or 2 * ndtr(-np.abs(z).max()) > options.p_qtl_smr:
        return None
    keep, eaf_ld = _frequency_qc(variants, indices, reference, options.diff_freq)
    if not keep.any():
        return None
    indices, beta, se, z = indices[keep], beta[keep], se[keep], z[keep]
    lead = np.argmax(np.abs(z))
    p_lead = 2 * ndtr(-abs(z[lead]))
    if p_lead > options.p_qtl_smr:
        return None
    row = indices[lead]
    by, sy = variants["BETA_GWAS"][row], variants["SE_GWAS"][row]
    effect, se_smr, p = smr_wald(beta[lead], se[lead], by, sy)
    if not (np.isfinite(effect) and np.isfinite(se_smr) and se_smr > 0 and np.isfinite(p)):
        return None
    p_heidi, n_heidi, status = (_test_heidi(variants, indices, beta, se, z, reference, options) if options.heidi
                                else (np.nan, None, "disabled"))
    return {
        **probe._asdict(), **{col: variants[col][row] for col in ("SNPID", *_VARIANT, "EAF_GWAS")},
        "EAF_QTL": variants["EAF"][row], "EAF_LD": eaf_ld[keep][lead],
        "BETA_QTL": beta[lead], "SE_QTL": se[lead], "P_QTL": p_lead,
        "BETA_GWAS": by, "SE_GWAS": sy, "P_GWAS": 2 * ndtr(-abs(by / sy)),
        "BETA_SMR": effect, "SE_SMR": se_smr, "P_SMR": p,
        "P_HEIDI": p_heidi, "N_HEIDI": n_heidi, "HEIDI_STATUS": status,
    }


def run_smr(sumstats, *, qtl, besd, qtl_build, bfile, pfile, ld, options, species, build, log):
    """Run all probes from one QTL dataset against a GWAS."""
    if (qtl is None) == (besd is None):
        raise UsageError("Specify exactly one of qtl or besd")
    sources = sum(source is not None for source in (bfile, pfile, ld))
    if sources > 1 or (options.heidi and not sources):
        raise UsageError("Supply exactly one of bfile, pfile or ld for HEIDI")
    options.validate()
    qtl_assembly = resolve_build(qtl_build, species)
    gwas_assembly = resolve_build(build, species)
    if qtl_assembly is None:
        raise InputError(f"Unrecognized qtl_build for {species}: {qtl_build!r}")
    if gwas_assembly and gwas_assembly != qtl_assembly:
        raise InputError(f"QTL build {qtl_assembly.assembly} disagrees with GWAS build {gwas_assembly.assembly}")
    build = qtl_assembly.code
    window = options.cis_window_kb * 1_000
    rows = []
    count = 0
    with open_smr_ld(bfile=bfile, pfile=pfile, ld=ld, species=species, build=build,
                     batch_size=options.batch_size, log=log) as reference:
        match = _StudyMatch(sumstats, reference, species, build)
        with (open_besd(besd) if besd is not None else nullcontext()) as dataset:
            probes = (_besd_probes(dataset, match, species, build, window) if dataset is not None
                      else _long_probes(qtl, match, species, build, window))
            for probe, variants, indices, beta, se in probes:
                count += 1
                result = _test_probe(probe, variants, indices, beta, se, reference, options)
                if result is not None:
                    rows.append(result)
    result = pd.DataFrame.from_records(rows, columns=list(_RESULT_TYPES)).astype(_RESULT_TYPES)
    tested = result["HEIDI_STATUS"].eq("ok").sum()
    log.write(f" -SMR: {len(result):,} of {count:,} probes tested, {tested:,} with HEIDI results.")
    return result
