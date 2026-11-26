"""Golden STATUS snapshots: the v4 7-digit codes each writer produces on the test data.

Phase 1 of the STATUS migration (ARCHITECTURE §8 step 18). Each case loads a table, runs
STATUS writers in pipeline order and records ``to_legacy(STATUS)`` after every step, keyed by
``_ROW`` (the input row number; rows that a step removes are empty from then on). Since the
switch-over (phase 6) the writers write v5 field codes; the snapshots of the v4 writers stay
the reference: the 7-digit view of every step must match them.

Regenerate after a deliberate change to a writer (and add a row to docs_build/LOG.md)::

    python test/golden/status_cases.py

The chr7 case reads a frozen input (``status_v4/chr7_input.tsv.gz``: up to 20 rows per STATUS
trajectory of the full BBJ T2D chr7 subset). Rebuild it, then the snapshots, with::

    python test/golden/status_cases.py --chr7-input

Lookup tables for ``assign_rsid`` and ``infer_strand`` are built here in Python from the
reference VCFs, so no bcftools is needed; the chain for ``liftover`` is a small synthetic one
(chr7 shifted by +1000, with a 10 kb gap at 127.00-127.01 Mb that does not map).
"""
from __future__ import annotations

import gzip
import os
import sys
import tempfile
import warnings
from pathlib import Path
from typing import Callable

import pandas as pd

HERE = Path(__file__).resolve().parent
TEST = HERE.parent
sys.path.insert(0, str(TEST.parent / "src"))

from gwaslab_agent.schema import status  # noqa: E402
from gwaslab_agent.sumstats.sumstats import Sumstats  # noqa: E402

SNAPSHOT_DIR = HERE / "status_v4"
REF = TEST / "ref"
RAW = TEST / "raw"
CHR7_FASTA = REF / "chr7.fasta.gz"
RSID_VCF = REF / "b157_2564.vcf.gz"
AF_VCF = REF / "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz"
CHR7_LEN = 159_138_663
GAP = (127_000_000, 127_010_000)


def _load(df: pd.DataFrame, other=()) -> Sumstats:
    df = df.copy()
    df["_ROW"] = range(len(df))
    return Sumstats(sumstats=df, fmt="gwaslab", other=["_ROW", *other], verbose=False)


def _legacy(s: Sumstats) -> pd.Series:
    data = s.data.set_index("_ROW")
    return status.to_legacy(data["STATUS"]).set_axis(data.index)


def _run(s: Sumstats, steps: list[tuple[str, Callable[[Sumstats], object]]]) -> pd.DataFrame:
    """Run the steps in order; one Int64 column of 7-digit codes per step, indexed by _ROW."""
    out = pd.DataFrame(index=pd.RangeIndex(len(s.data), name="_ROW"))
    out["input"] = _legacy(s)
    for name, step in steps:
        step(s)
        out[name] = _legacy(s).reindex(out.index)
    return out


# --- cases -------------------------------------------------------------------------------


def case_dirty() -> pd.DataFrame:
    """QC writers on a table with bad CHR, POS, alleles, values and duplicates."""
    s = _load(pd.read_csv(RAW / "dirty_sumstats.tsv", sep="\t"), other=["NOTE"])
    return _run(s, [
        ("fix_id", lambda s: s.fix_id(fixchrpos=True, fixid=True, verbose=False)),
        ("fix_chr", lambda s: s.fix_chr(remove=False, verbose=False)),
        ("fix_pos", lambda s: s.fix_pos(remove=False, verbose=False)),
        ("fix_allele", lambda s: s.fix_allele(remove=False, verbose=False)),
        ("normalize_allele", lambda s: s.normalize_allele(verbose=False)),
        ("check_sanity", lambda s: s.check_sanity(verbose=False)),
        ("remove_dup", lambda s: s.remove_dup(verbose=False)),
        ("set_build", lambda s: s.set_build(build="19", verbose=False)),
    ])


def case_fixid() -> pd.DataFrame:
    """fix_id: CHR, POS and alleles parsed from SNPIDs with prefixes, indels and CNV labels."""
    s = _load(pd.read_csv(RAW / "fixid.tsv", sep="\t", usecols=["SNPID"], dtype=str))
    return _run(s, [
        ("fix_id", lambda s: s.fix_id(fixchrpos=True, fixeanea=True, fixprefix=True, verbose=False)),
        ("fix_chr", lambda s: s.fix_chr(remove=False, verbose=False)),
        ("fix_pos", lambda s: s.fix_pos(remove=False, verbose=False)),
        ("fix_allele", lambda s: s.fix_allele(remove=False, verbose=False)),
    ])


def _ids_table() -> pd.DataFrame:
    """Every SNPID (CHR:POS:NEA:EA, other, missing) with every rsID (rs, other, missing, CHR:POS:NEA:EA)."""
    snpids = {"full": "1:{}:A:G", "other": "var{}", "missing": None}
    rsids = {"rs": "rs{}", "other": "foo{}", "missing": None, "chrpos": "1:{}:A:G"}
    rows = []
    for i, ((_, sid), (_, rid)) in enumerate([(a, b) for a in snpids.items() for b in rsids.items()]):
        pos = 1000 + i
        rows.append({"SNPID": sid and sid.format(pos), "rsID": rid and rid.format(pos),
                     "CHR": "1", "POS": pos, "EA": "G", "NEA": "A"})
    rows.append({"SNPID": None, "rsID": "rs9", "CHR": None, "POS": 2000, "EA": "G", "NEA": "A"})
    return pd.DataFrame(rows).astype({"SNPID": "string", "rsID": "string", "CHR": "string", "POS": "Int64"})


def case_ids() -> pd.DataFrame:
    """fix_id digit 3 (rsID and SNPID states) with both ID columns, then SNPIDs built from CHR:POS."""
    s = _load(_ids_table())
    return _run(s, [
        ("fix_id", lambda s: s.fix_id(verbose=False)),
        ("fix_chr", lambda s: s.fix_chr(remove=False, verbose=False)),
        ("fix_pos", lambda s: s.fix_pos(remove=False, verbose=False)),
        ("fix_allele", lambda s: s.fix_allele(remove=False, verbose=False)),
        ("fix_id_fill", lambda s: s.fix_id(fixid=True, verbose=False)),
        ("fix_id_overwrite", lambda s: s.fix_id(fixid=True, forcefixid=True, overwrite=True, verbose=False)),
    ])


CHR7_INPUT = SNAPSHOT_DIR / "chr7_input.tsv.gz"
CHR7_ROWS_PER_TRAJECTORY = 20


def _chr7_table() -> pd.DataFrame:
    """The frozen chr7 input: up to 20 rows per distinct STATUS trajectory of the full subset."""
    return pd.read_csv(CHR7_INPUT, sep="\t", dtype={"CHR": str})


def _chr7_full_table() -> pd.DataFrame:
    """BBJ T2D chr7: every variant in the 1KG window, every 40th elsewhere, b157 positions."""
    df = pd.read_csv(REF / "bbj_t2d_hm3_chr7_variants.txt.gz", sep="\t", dtype={"CHR": str})
    c7 = df[df["CHR"] == "7"]
    window = c7[(c7["POS"] > 126_253_550) & (c7["POS"] < 128_253_550)]
    b157 = _vcf_records(RSID_VCF, "NC_000007.13")["POS"]
    sub = pd.concat([window, c7.iloc[::40], c7[c7["POS"].isin(b157)]])
    sub = sub.drop_duplicates("SNPID").sort_values("POS", kind="stable")
    return sub.drop(columns=["STATUS", "rsID"]).reset_index(drop=True)


def _vcf_records(path: Path, chrom: str, info: str | None = None) -> pd.DataFrame:
    rows = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c, pos, vid, ref, alt, _, _, inf = line.split("\t", 8)[:8]
            if c != chrom:
                continue
            row = {"CHR": "7", "POS": int(pos), "REF": ref, "ALT": alt, "ID": vid}
            if info:
                tags = dict(t.split("=", 1) for t in inf.split(";") if "=" in t)
                row[info] = tags.get(info, ".")
            rows.append(row)
    return pd.DataFrame(rows)


def _chain(path: Path) -> None:
    size1 = GAP[0]
    size2 = CHR7_LEN - GAP[1]
    q_end = 1000 + size1 + size2
    path.write_text(
        f"chain 1000 chr7 {CHR7_LEN} + 0 {CHR7_LEN} chr7 {q_end + 1000} + 1000 {q_end} 1\n"
        f"{size1}\t{GAP[1] - GAP[0]}\t0\n{size2}\n\n"
    )


def case_chr7(table: pd.DataFrame | None = None) -> pd.DataFrame:
    """Harmonisation writers on real data: QC, build, REF check, rsID, strand, flip, liftover."""
    from gwaslab_agent.harmonize.assign_rsid import _assign_rsid
    from gwaslab_agent.harmonize.infer_af import _infer_strand_with_annotation

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        rsid_lookup, af_lookup, chain = tmp / "rsid.tsv", tmp / "af.tsv", tmp / "7.chain"
        _vcf_records(RSID_VCF, "NC_000007.13").rename(columns={"ID": "rsID"}).to_csv(
            rsid_lookup, sep="\t", index=False)
        _vcf_records(AF_VCF, "7", info="AF").to_csv(af_lookup, sep="\t", index=False)
        _chain(chain)

        def rsid(s):
            s.data = _assign_rsid(s.data, path=str(rsid_lookup), lookup_path=None, overwrite="empty",
                                  mapper=s.mapper, log=s.log)

        def strand(s):
            s.data = _infer_strand_with_annotation(s.data, path=str(af_lookup), assign_cols=("AF",),
                                                   maf_threshold=0.40, mapper=s.mapper, log=s.log)

        s = _load(_chr7_table() if table is None else table)
        s.log.verbose = False
        return _run(s, [
            ("basic_check", lambda s: s.basic_check(remove=False, verbose=False)),
            ("infer_build", lambda s: s.infer_build(verbose=False)),
            ("check_ref", lambda s: s.check_ref(ref_path=str(CHR7_FASTA), verbose=False)),
            ("assign_rsid", rsid),
            ("infer_strand", strand),
            ("flip_allele_stats", lambda s: s.flip_allele_stats(verbose=False)),
            ("liftover", lambda s: s.liftover(to_build="38", chain_path=str(chain), remove=False,
                                              verbose=False)),
        ])


CASES: dict[str, Callable[[], pd.DataFrame]] = {
    "dirty": case_dirty,
    "fixid": case_fixid,
    "ids": case_ids,
    "chr7": case_chr7,
}


def snapshot_path(name: str) -> Path:
    return SNAPSHOT_DIR / f"{name}.tsv.gz"


def read_snapshot(name: str) -> pd.DataFrame:
    df = pd.read_csv(snapshot_path(name), sep="\t", index_col="_ROW")
    return df.astype("Int64")


def write_chr7_input(per_trajectory: int = CHR7_ROWS_PER_TRAJECTORY) -> None:
    """Rebuild ``chr7_input.tsv.gz``: run the full subset, keep the first rows of each trajectory.

    Rows with the same STATUS after every step test the same writer branches, so a few of each
    keep the coverage of the ~9,600-row subset at a fraction of the run time.
    """
    full = _chr7_full_table()
    codes = case_chr7(full)
    trajectory = codes.fillna(-1).astype("int64").apply(tuple, axis=1)
    keep = trajectory.groupby(trajectory, sort=False).head(per_trajectory).index.sort_values()
    sub = full.loc[keep].reset_index(drop=True)
    sub.to_csv(CHR7_INPUT, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    print(f"chr7 input: {len(sub)} of {len(full)} rows, {trajectory.nunique()} trajectories -> {CHR7_INPUT}")


def write_snapshots(names=None) -> None:
    SNAPSHOT_DIR.mkdir(exist_ok=True)
    for name in names or CASES:
        df = CASES[name]()
        df.to_csv(snapshot_path(name), sep="\t", compression={"method": "gzip", "mtime": 0})
        print(f"{name}: {len(df)} rows x {len(df.columns)} steps -> {snapshot_path(name)}")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    os.chdir(TEST.parent)
    args = sys.argv[1:]
    if "--chr7-input" in args:
        args.remove("--chr7-input")
        write_chr7_input()
    write_snapshots(args or None)
