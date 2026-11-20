"""Code shown in docs/guides/analysis/prs.md (included between the snippet markers).

BMI in BioBank Japan (Sakaue et al. 2021, GWAS Catalog GCST90018727; run
examples/0_sample_data/download_sample_data.sh) with the PRS-CS 1000 Genomes EAS LD
reference. The reference (4.3 GB download, 4.1 GB unpacked) is read from $PRSCS_REF, or
~/.gwaslab/prscs/ld/ldblk_1kg_eas, and downloaded there when missing. The target .bim
here is every SNP of the reference; use your own target genotypes instead. Writes files
into the current directory. About 4 minutes for chromosome 22 (about 40 s per run);
``--genome`` adds the genome-wide run.
"""

import os
import sys
import tarfile
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BMI = REPO / "examples" / "0_sample_data" / "bbj_bmi.txt.gz"
EAS_URL = "https://www.dropbox.com/s/7ek4lwwf2b7f749/ldblk_1kg_eas.tar.gz?dl=1"


def eas_reference() -> str:
    """The PRS-CS 1KG EAS LD reference directory, downloaded when missing."""
    ref = Path(os.environ.get("PRSCS_REF", Path.home() / ".gwaslab/prscs/ld/ldblk_1kg_eas"))
    if not (ref / "snpinfo_1kg_hm3").exists():
        ref.parent.mkdir(parents=True, exist_ok=True)
        archive = ref.parent / "ldblk_1kg_eas.tar.gz"
        urllib.request.urlretrieve(EAS_URL, archive)
        with tarfile.open(archive) as tar:
            tar.extractall(ref.parent, filter="data")
        archive.unlink()
    return str(ref)


def target_bim(ref: str, path: str = "target") -> str:
    """A .bim with every reference SNP (stands in for the target genotypes)."""
    import pandas as pd
    info = pd.read_csv(f"{ref}/snpinfo_1kg_hm3", sep=r"\s+")
    info.assign(CM=0)[["CHR", "SNP", "CM", "BP", "A1", "A2"]].to_csv(
        f"{path}.bim", sep="\t", header=False, index=False)
    return path


def main():
    import pandas as pd

    import gwaslab as gl

    ref_dir = eas_reference()
    bim_prefix = target_bim(ref_dir)

    # --8<-- [start:quick]
    s = gl.load(BMI, fmt="ssf", build="19")
    s.basic_check(remove=True, remove_dup=True)
    files = s.run_prscs(
        ref_dir=ref_dir,          # ldblk_1kg_eas folder
        bim_prefix=bim_prefix,    # target genotypes: target.bim
        n_gwas=160000,
        chromosomes=[22],
        out="bmi")
    eff = pd.read_csv(files["chr22"], sep="\t", header=None,
                      names=["CHR", "SNP", "BP", "A1", "A2", "BETA"])
    # --8<-- [end:quick]
    assert len(eff) > 10000 and eff["BETA"].abs().max() > 0

    # --8<-- [start:phi]
    for phi in [1e-6, 1e-4, 1e-2, 1]:
        s.run_prscs(ref_dir=ref_dir, bim_prefix=bim_prefix,
                    n_gwas=160000, chromosomes=[22], phi=phi,
                    seed=1, out="bmi")
    # bmi_pst_eff_a1_b0.5_phi1e-06_chr22.txt ... phi1e+00_chr22.txt
    # --8<-- [end:phi]
    assert Path("bmi_pst_eff_a1_b0.5_phi1e-02_chr22.txt").exists()
    if "--genome" in sys.argv:
        genome_wide(s, ref_dir, bim_prefix)


def genome_wide(s, ref_dir, bim_prefix):
    """All 22 chromosomes, 8 at a time (``python prs.py --genome``)."""
    # --8<-- [start:genome]
    files = s.run_prscs(ref_dir=ref_dir, bim_prefix=bim_prefix,
                        n_gwas=160000, threads=8, out="bmi")
    # {"chr1": Path("bmi_pst_eff_a1_b0.5_phiauto_chr1.txt"), ...}
    # --8<-- [end:genome]
    return files


if __name__ == "__main__":
    main()
