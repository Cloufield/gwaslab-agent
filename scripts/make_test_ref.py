"""Derive PLINK text fixtures from the VCF slice of the miniature reference set (§5.7).

    python scripts/make_test_ref.py

Writes ``test/fixtures/plink/1kg_eas_hg19.chr7_head2000.{bim,fam,pvar,psam}``: the first
2,000 variants and all samples of ``test/ref/1kg_eas_hg19.chr7_126253550_128253550.vcf.gz``,
no genotypes (no ``.bed``/``.pgen``). Not beside the VCF: clumping converts the VCF to PLINK
files there, and ``.gitignore`` drops them. Deterministic; pure Python, needs no plink.
"""

from __future__ import annotations

import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VCF = ROOT / "test" / "ref" / "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz"
OUT = ROOT / "test" / "fixtures" / "plink" / "1kg_eas_hg19.chr7_head2000"
N_VARIANTS = 2000


def main() -> None:
    stem = str(OUT)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    samples: list[str] = []
    bim, pvar = [], ["#CHROM\tPOS\tID\tREF\tALT\n"]
    with gzip.open(VCF, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t", 9)
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            if len(bim) == N_VARIANTS:
                break
            chrom, pos, vid, ref, alt = fields[:5]
            bim.append(f"{chrom}\t{vid}\t0\t{pos}\t{alt}\t{ref}\n")  # A1 = ALT, A2 = REF, as plink writes
            pvar.append(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\n")
    Path(f"{stem}.bim").write_text("".join(bim))
    Path(f"{stem}.pvar").write_text("".join(pvar))
    Path(f"{stem}.fam").write_text("".join(f"{s}\t{s}\t0\t0\t0\t-9\n" for s in samples))
    Path(f"{stem}.psam").write_text("#FID\tIID\tSEX\n" + "".join(f"{s}\t{s}\tNA\n" for s in samples))
    print(f"{len(bim)} variants, {len(samples)} samples -> {Path(stem).name}.{{bim,fam,pvar,psam}}")


if __name__ == "__main__":
    main()
