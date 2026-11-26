from argparse import ArgumentParser
from pathlib import Path

import gwaslab_agent as gl


def main():
    here = Path(__file__).resolve().parent
    repo = here.parents[1]
    parser = ArgumentParser(description="Run basic QC on sumstats.")
    parser.add_argument(
        "--out-dir", type=Path,
        default=here / "output/quality-control",
    )
    out = parser.parse_args().out_dir
    out.mkdir(parents=True, exist_ok=True)

    path = repo / "test/raw/dirty_sumstats.tsv"
    study = gl.load(path, fmt="auto", build="19")
    rows_in = len(study.data)
    study.basic_check(remove=True, remove_dup=True)
    print(f"Variants: {rows_in} → {len(study.data)}")

    status = study.lookup_status()
    print(status.to_string())
    status.to_csv(out / "status.tsv", sep="\t", index=False)
    study.save(fmt="gsf", out=out / "qc.gsf")
    study.save(fmt="gwaslab", out=out / "qc", write_log=False)


if __name__ == "__main__":
    main()
