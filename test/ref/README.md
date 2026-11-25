# Miniature reference set

Small committed references so harmonize, liftover, LD and LDSC tests run on a machine without
downloads (ARCHITECTURE.md §5.7 "Markers and tiers"). Everything is GRCh37 (hg19) and centred
on chr7. Full-size references are fetched by `gl.download_ref`, which checks checksums; tests
that need them carry `@pytest.mark.reference(...)` and skip when the file is absent.

`SHA256SUMS` lists every file here; `test/contract/test_ref_set.py` fails when a file
changes, appears or disappears without an update to that list and to the table below.

| File | Content | Used for |
|---|---|---|
| `chr7.fasta.gz` | hg19 chr7 (159,138,663 bp) plus 50-bp `chr1`–`chr6` stubs | `check_ref`, allele fixing, STATUS goldens |
| `1kg_eas_hg19.chr7_126253550_128253550.vcf.gz` (+ `.tbi`) | 1000 Genomes EAS, chr7:126,253,550–128,253,550, 54,234 variants, 504 phased samples, `AF` in INFO | `infer_af`, `check_af`, palindromic/indel inference, LD, clumping, proxies, lookup tables |
| `1kg_eas_hg19.chr18_57600000_58100000.vcf.gz` (+ `.tbi`) | 1000 Genomes EAS, GRCh37 chromosome 18 slice | Regional LD for the two-study plotting example |
| `b157_2564.vcf.gz` (+ `.tbi`) | dbSNP b157 subset, RefSeq contig names (`NC_0000xx`), 4,176 records (mostly chrX) | `assign_rsid`, `rsid_to_chrpos`, contig-name mapping |
| `bbj_t2d_hm3_chr7_variants.txt.gz` | BBJ type 2 diabetes summary statistics, genome-wide HapMap3 variants plus denser chr7 coverage, 1.1 M rows | realistic input for LDSC, proxies, tutorials, guides |
| `1kg_dbsnp151_hg19_auto_hm3_chr7_variants.txt.gz` | HapMap3 SNPID ↔ rsID table (dbSNP 151), genome-wide despite the name | `assign_rsid` from a table, tutorial |
| `eas_ldscores/` | EAS LD scores per chromosome 1–22 (`N.l2.ldscore.gz`, `.M`, `.M_5_50`) | `estimate_h2_by_ldsc`, `estimate_rg_by_ldsc` |
| `ldsc_logs/` | LDSC h2 and rg logs from simulated traits | `read_ldsc`, `plot_rg` |

The BBJ subset keeps its original variant IDs and row selection. Its `EA`, `NEA`
and `EAF` match the published values joined on `SNPID` (`VariantID` in the release).
The published `BETA` and `DIRECTION` were verified row by row. [NBDC BBJ release](https://humandbs-production.ddbj.nig.ac.jp/en/dataset/NHA000078)

PLINK text files of the VCF slice (first 2,000 variants, all samples, no genotypes) are in
`test/fixtures/plink/`, derived by `python scripts/make_test_ref.py`; they are not kept here
because clumping converts the VCF to PLINK files beside it (ignored by `.gitignore`).
After a deliberate change here, run `python test/contract/test_ref_set.py --write`.
