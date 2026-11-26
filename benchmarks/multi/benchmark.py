"""Time the multi-study merge and meta kernels, or the TSV-to-TSV workflow.

From a GWASLab checkout, with the package installed or src on PYTHONPATH:

    python benchmarks/multi/benchmark.py merge --rows 1000000
    python benchmarks/multi/benchmark.py meta --rows 10000000 --random-effects
    python benchmarks/multi/benchmark.py tsv --inputs cohort1.tsv cohort2.tsv cohort3.tsv

To compare a working tree against saved versions of ops/merge.py and ops/meta.py, pass
--baseline-dir with the directory holding those two files. Use a fresh process for each run.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import resource
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path
from time import perf_counter

_START = perf_counter()


@contextmanager
def phase(results, name):
    start = perf_counter()
    yield
    results[f"{name}_seconds"] = round(perf_counter() - start, 4)
    divisor = 2**20 if sys.platform == "darwin" else 2**10
    results[f"{name}_peak_rss_mib"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / divisor, 2)


def load_baseline(directory):
    for op in ("merge", "meta"):
        name = f"gwaslab_agent.ops.{op}"
        spec = importlib.util.spec_from_file_location(name, directory / f"{op}.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)


def studies(rows, cohorts):
    import numpy as np
    import pandas as pd
    import pyarrow.compute as pc

    from gwaslab_agent.schema.status import new_status

    rng = np.random.default_rng(20261125)
    index = np.arange(rows, dtype=np.int64)
    chrom = pd.array(1 + index * 22 // rows, dtype="Int64")
    pos = pd.array(1 + index % ((rows + 21) // 22), dtype="Int64")
    ids = pd.array(pc.cast(index, "string"), dtype="string[pyarrow]")
    status = new_status(rows).array
    alleles = rng.integers(0, 2, rows, dtype=np.int8)
    for i in range(cohorts):
        flip = rng.random(rows) < 0.03 if i else np.zeros(rows, dtype=bool)
        ea = pd.Categorical.from_codes(alleles ^ flip, ["A", "G"])
        nea = pd.Categorical.from_codes(1 - (alleles ^ flip), ["A", "G"])
        frame = pd.DataFrame(
            {"SNPID": ids, "CHR": chrom, "POS": pos, "EA": ea, "NEA": nea,
             "STATUS": status, "BETA": rng.normal(0, 0.06, rows), "SE": rng.uniform(0.01, 0.08, rows),
             "N": pd.array(rng.integers(20_000, 50_000, rows), dtype="Int64"), "EAF": rng.uniform(0.02, 0.98, rows)},
            copy=False,
        )
        yield frame


def run(args):
    from gwaslab_agent.common.log import Log

    if args.baseline_dir:
        load_baseline(args.baseline_dir)
    from gwaslab_agent.ops.merge import merge_studies
    from gwaslab_agent.ops.meta import meta_analyze_multi

    stats = ("BETA", "SE", "N", "EAF")
    result = {"workflow": args.workflow, "baseline": bool(args.baseline_dir)}
    log = Log(verbose=False)
    if args.workflow == "tsv":
        import gwaslab_agent as gl

        with phase(result, "total"):
            with phase(result, "load"):
                inputs = [gl.Sumstats(str(path), fmt="gwaslab", build="19", verbose=False) for path in args.inputs]
            with phase(result, "merge"):
                multi = gl.SumstatsMulti(inputs, verbose=False)
            with phase(result, "meta"):
                output = multi.run_meta_analysis(random_effects=args.random_effects, verbose=False).data
            with phase(result, "export"), tempfile.TemporaryDirectory() as directory:
                columns = ["SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "N", "EAF",
                           "DIRECTION", "Q_HET", "I2_HET", "P_HET", "DOF"]
                if args.random_effects:
                    from gwaslab_agent.ops.meta import RANDOM_EFFECTS_COLUMNS

                    columns.extend(RANDOM_EFFECTS_COLUMNS)
                output[columns].to_csv(Path(directory) / "meta.tsv", sep="\t", index=False, float_format="%.17g")
        result.update(rows=len(output), cohorts=len(inputs))
        result["total_seconds"] = round(perf_counter() - _START, 4)
    else:
        with phase(result, "input"):
            inputs = list(studies(args.rows, args.cohorts))
            if args.workflow == "meta":
                wide = inputs[0].loc[:, ["SNPID", "CHR", "POS", "EA", "NEA"]].assign(**{
                    f"{name}_{i}": frame[name] for i, frame in enumerate(inputs, 1) for name in stats
                })
                del inputs
                size = wide.memory_usage(index=False, deep=True).sum()
            else:
                size = sum(frame.memory_usage(index=False, deep=True).sum() for frame in inputs)
        with phase(result, args.workflow):
            if args.workflow == "meta":
                output = meta_analyze_multi(wide, nstudy=args.cohorts, random_effects=args.random_effects, log=log)
            else:
                output = merge_studies(inputs, log=log)
        result.update(rows=len(output), cohorts=args.cohorts, input_mib=round(size / 2**20, 2))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workflow", choices=("merge", "meta", "tsv"))
    parser.add_argument("--rows", type=int, default=1_000_000)
    parser.add_argument("--cohorts", type=int, default=2)
    parser.add_argument("--inputs", type=Path, nargs="+")
    parser.add_argument("--baseline-dir", type=Path)
    parser.add_argument("--random-effects", action="store_true")
    args = parser.parse_args()
    if args.workflow == "tsv" and len(args.inputs or []) < 2:
        parser.error("tsv requires at least two input files")
    if args.cohorts < 2 or args.rows < 1:
        parser.error("use at least two cohorts and one row")
    print(json.dumps(run(args)))


if __name__ == "__main__":
    main()
