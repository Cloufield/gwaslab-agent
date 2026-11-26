"""§7.1 gate benchmark: polars accelerators vs the frozen pandas implementations.

Each (case, implementation, rows) runs in a fresh process so peak memory is not hidden by
memory the other implementation left behind. Time is end-to-end (both conversions
included), best of ``--repeat``; peak memory is the footprint increase during the first
call (``_harness.PeakSampler``), reported as a multiple of the input frame size
(``memory_usage(deep=True)``; for ``load`` the size of the loaded frame).

The pandas side is the frozen copy kept for the output-equality tests
(``test/qc/_fix_sumstats_pandas_ref.py``);
rejected rows compare a candidate kept in this file with the live pandas code.

Run::

    python benchmarks/bench_polars_accelerators.py fix_chr 1000000 10000000
    python benchmarks/bench_polars_accelerators.py all 1000000
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT / "src"), str(ROOT / "test" / "qc"), str(ROOT / "test" / "io")]


def _quick_convert_polars(sumstats):
    """Rejected polars candidate for ``schema.dtypes.quick_convert_datatype`` (kept for the record).

    Same rule as the pandas function: columns whose dtype is not in ``ValidDtypes`` are cast
    to the preferred dtype; a failing cast leaves the column as it was.
    """
    import polars as pl

    from gwaslab_agent.common.frames import to_pandas, to_polars
    from gwaslab_agent.schema.dtypes import _get_preferred_dtype, is_valid_dtype

    pl_types = {"Int64": pl.Int64, "int64": pl.Int64, "float64": pl.Float64, "float32": pl.Float32,
                "category": pl.Categorical, "string[pyarrow]": pl.String, "string": pl.String}
    todo = {c: _get_preferred_dtype(c) for c in sumstats.columns
            if _get_preferred_dtype(c) is not None and not is_valid_dtype(c, sumstats[c].dtype)}
    if not todo:
        return sumstats
    frame = to_polars(sumstats[list(todo)])
    casts = []
    for col, target in todo.items():
        try:
            casts.append(frame[col].cast(pl_types[target], strict=True))
        except Exception:  # noqa: BLE001 - mirrors the pandas try/except
            continue
    back = to_pandas(pl.DataFrame(casts), arrow_strings=True, nullable_int=True)
    out = sumstats.copy(deep=False)
    for col in back.columns:
        out[col] = back[col].array
    return out


def _cases():
    """name -> (setup(n) -> input, new(input), ref(input))."""
    import pandas as pd

    import gwaslab_agent  # noqa: F401  (copy-on-write, as in real use)
    from _synthetic import make_sumstats
    from gwaslab_agent.common.log import Log

    def fs_new():
        from types import SimpleNamespace

        from gwaslab_agent.qc.fix_allele import fix_allele, normalize_allele
        from gwaslab_agent.qc.fix_chr_pos import fix_chr
        from gwaslab_agent.qc.fix_sumstats import fix_id, remove_dup
        from gwaslab_agent.qc.sort import sort_coordinate
        return SimpleNamespace(fix_allele=fix_allele, normalize_allele=normalize_allele, fix_chr=fix_chr,
                               fix_id=fix_id, remove_dup=remove_dup, sort_coordinate=sort_coordinate)

    def fs_ref():
        import _fix_sumstats_pandas_ref
        return _fix_sumstats_pandas_ref

    def qc(fn, df_fn, **kw):
        return (df_fn,
                lambda df: getattr(fs_new(), fn)(df, log=Log(), verbose=False, **kw),
                lambda df: getattr(fs_ref(), fn)(df, log=Log(), verbose=False, **kw))

    def rejected(fn, df_fn, **kw):
        """A rejected candidate (benchmarks/_rejected.py) against the live pandas function."""
        def cand(df):
            import _rejected
            return getattr(_rejected, fn + "_polars")(df, log=Log(), verbose=False, **kw)
        return (df_fn, cand, lambda df: getattr(fs_new(), fn)(df, log=Log(), verbose=False, **kw))

    def dirty(n):
        return make_sumstats(n, dirty=True)

    def clean(n):
        return make_sumstats(n, dirty=False)

    def after_fix_allele(n):
        return fs_ref().fix_allele(fs_ref().fix_chr(make_sumstats(n, dirty=True), log=Log(), verbose=False),
                                   log=Log(), verbose=False)

    def tsv(n, gz=False):
        path = Path(tempfile.gettempdir()) / f"gwaslab_bench_{n}.tsv{'.gz' if gz else ''}"
        if not path.exists():
            make_sumstats(n, dirty=False).drop(columns=["STATUS"]).to_csv(path, sep="\t", index=False)
        return str(path)

    def load_new(path):  # rejected candidate (benchmarks/_rejected.py)
        import _rejected
        return _rejected.preformat_polars(path, fmt="gwaslab", log=Log(), verbose=False)

    def load_ref(path):  # load stayed pandas: the live module is the reference
        from gwaslab_agent.io.sumstats.load import _preformat
        return _preformat(path, fmt="gwaslab", log=Log(), verbose=False)

    def raw_loaded(n):
        """A frame as read from text before the dtype pass (CHR/STATUS text, alleles text)."""
        df = make_sumstats(n, dirty=False)
        return df.assign(SNPID=df["SNPID"].astype(object), rsID=df["rsID"].astype(object),
                         CHR=df["CHR"].astype(str).astype("string"),
                         N=df["N"].astype("float64"))

    def dtypes_new(df):
        from gwaslab_agent.schema.dtypes import check_datatype
        out = _quick_convert_polars(df)
        check_datatype(out, log=Log(), verbose=False)
        return out

    def dtypes_ref(df):  # schema/dtypes stayed pandas: the live module is the reference
        from gwaslab_agent.schema.dtypes import check_datatype, quick_convert_datatype
        out = quick_convert_datatype(df, log=Log(), verbose=False)
        check_datatype(out, log=Log(), verbose=False)
        return out

    return {
        "fix_id": qc("fix_id", dirty),
        "fix_id_all": qc("fix_id", dirty, fixchrpos=True, fixeanea=True, fixsep=True, fixprefix=True,
                         fixid=True),
        "fix_chr": qc("fix_chr", dirty, remove=True),
        "fix_chr_clean": qc("fix_chr", clean),
        "fix_allele": qc("fix_allele", dirty),
        "normalize_allele": rejected("normalize_allele", after_fix_allele),
        "remove_dup": rejected("remove_dup", dirty),
        "sort_coordinate": qc("sort_coordinate", clean),
        "load": (tsv, load_new, load_ref),
        "load_gz": (lambda n: tsv(n, gz=True), load_new, load_ref),
        "dtypes": (raw_loaded, dtypes_new, dtypes_ref),
    }


def _child(case: str, impl: str, n: int, repeat: int) -> None:
    import gc

    from _harness import measure

    cases = _cases()
    setup, new, ref = cases[case]
    fn = new if impl == "polars" else ref
    fn(setup(2_000))  # warm-up: imports and thread pools are not part of the timing
    data = setup(n)
    gc.collect()
    # a shallow copy per call (free under copy-on-write): functions that write into their
    # argument (quick_convert_datatype) must not see the previous run's result
    seconds, peak, result = measure(lambda: fn(data if isinstance(data, str) else data.copy(deep=False)),
                                    repeat=repeat)
    frame = result if case.startswith("load") else data
    size = int(frame.memory_usage(deep=True).sum())
    print(json.dumps({"case": case, "impl": impl, "rows": n, "seconds": seconds, "peak": peak,
                      "input_bytes": size, "out_rows": len(result)}))


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("case")
    p.add_argument("rows", nargs="+", type=int)
    p.add_argument("--repeat", type=int, default=0, help="default: 3 below 5M rows, else 1")
    p.add_argument("--child", nargs=2, metavar=("IMPL", "ROWS"))
    a = p.parse_args()
    if a.child:
        _child(a.case, a.child[0], int(a.child[1]), a.repeat or 1)
        return
    names = list(_cases()) if a.case == "all" else a.case.split(",")
    env = dict(os.environ)
    for name in names:
        for n in a.rows:
            res = {}
            for impl in ("pandas", "polars"):
                repeat = a.repeat or (3 if n < 5_000_000 else 1)
                out = subprocess.run([sys.executable, __file__, name, str(n), "--repeat", str(repeat),
                                      "--child", impl, str(n)], capture_output=True, text=True, env=env)
                if out.returncode != 0:
                    print(out.stderr[-3000:], file=sys.stderr)
                    raise SystemExit(f"{name} {impl} {n} failed")
                res[impl] = json.loads(out.stdout.strip().splitlines()[-1])
            pd_, pl_ = res["pandas"], res["polars"]
            size = pd_["input_bytes"] if not name.startswith("load") else pl_["input_bytes"]
            print(f"{name:<17} {n:>11,} rows  input {size / 1e6:8.1f} MB | "
                  f"pandas {pd_['seconds']:7.3f}s peak {pd_['peak'] / 1e6:8.1f} MB ({pd_['peak'] / size:4.2f}x) | "
                  f"polars {pl_['seconds']:7.3f}s peak {pl_['peak'] / 1e6:8.1f} MB ({pl_['peak'] / size:4.2f}x) | "
                  f"speedup {pd_['seconds'] / pl_['seconds']:5.2f}x  rows {pd_['out_rows']}/{pl_['out_rows']}",
                  flush=True)


if __name__ == "__main__":
    main()
