from argparse import ArgumentParser
from pathlib import Path

import gwaslab_agent as gl


def main():
    here = Path(__file__).resolve().parent
    repo = here.parents[1]
    parser = ArgumentParser(description="Harmonize and lift chr7.")
    parser.add_argument(
        "--out-dir", type=Path,
        default=here / "output/harmonization-liftover",
    )
    out = parser.parse_args().out_dir
    out.mkdir(parents=True, exist_ok=True)

    path = repo / "test/ref/bbj_t2d_hm3_chr7_variants.txt.gz"
    fasta = repo / "test/ref/chr7.fasta.gz"
    study = gl.load(
        path, fmt="gwaslab", build="19", chrom_pat="^7$"
    )
    study.basic_check(remove=True, remove_dup=True)
    study.filter_region(region="7:126753550-127753550")
    study.harmonize(basic_check=False, ref_seq=fasta)

    status = study.lookup_status()
    print(status.to_string())
    status_path = out / "harmonized-status.tsv"
    status.to_csv(status_path, sep="\t", index=False)
    study.save(fmt="gsf", out=out / "harmonized-hg19.gsf")
    before = study.view_sumstats(
        expr="POS == 126753700", out=out / "hg19-variant.tsv"
    )

    study.liftover(to_build="38")
    study.save(fmt="gsf", out=out / "lifted-hg38.gsf")
    after = study.view_sumstats(
        expr="POS == 127113646", out=out / "hg38-variant.tsv"
    )
    columns = ["CHR", "POS", "EA", "NEA"]
    for build, rows in (("GRCh37", before), ("GRCh38", after)):
        print(build)
        print(rows[columns].to_string(index=False))


if __name__ == "__main__":
    main()
